!Adaptive 15th order Gauss-Radau integrator, after Everhart (1985) and the
!IAS15 scheme of Rein & Spiegel (2015).
!
!Over each step the acceleration of every body is written as a 7th degree
!polynomial in time, fitted at 8 carefully spaced times. With this many terms
!the error of a step falls below double precision rounding, so the step can be
!picked for full precision with no tolerance to tune. Copes with close
!encounters, eccentric orbits and passing stars
module integrator_radau
    use constants
    use body_system
    use forces
    implicit none
    private
    public :: radau_state, radau_init, radau_advance

    type radau_state
        real(dp) :: t = 0, tcomp = 0, dt = 0, eta = 0
        !Polynomial coefficients b, their predicted values e, indexed (term, xyz, body)
        real(dp), allocatable :: b(:,:,:), g(:,:,:), e(:,:,:)
        real(dp), allocatable :: r(:,:), v(:,:), cr(:,:), cv(:,:), a0(:,:), acc(:,:), rs(:,:), vs(:,:)
        integer(i8) :: steps = 0, rejected = 0, evals = 0
        logical :: first = .true.
    end type radau_state

    !Gauss-Radau spacings within a step
    real(dp), parameter :: h(0:7) = [0._dp, 0.0562625605369221464656521910318_dp, 0.180240691736892364987579942780_dp, &
        0.352624717113169637373907769648_dp, 0.547153626330555383001448554766_dp, 0.734210177215410531523210605558_dp, &
        0.885320946839095768090359771030_dp, 0.977520613561287501891174488626_dp]
    !A step may shrink or grow by at most this factor
    real(dp), parameter :: max_change = 4

contains

    !eta sets the step size: smaller is more careful. Its default gives steps
    !where truncation error is below rounding error
    subroutine radau_init(s, sys, eta, first_step)
        type(radau_state), intent(inout) :: s
        type(nbody_system), intent(in) :: sys
        real(dp), intent(in) :: eta, first_step
        integer :: n
        n = sys%n
        s%eta = eta
        s%dt = first_step
        allocate(s%b(7,3,n), s%g(7,3,n), s%e(7,3,n))
        allocate(s%r(3,n), s%v(3,n), s%cr(3,n), s%cv(3,n), s%a0(3,n), s%acc(3,n), s%rs(3,n), s%vs(3,n))
        s%vs = 0
        s%b = 0
        s%e = 0
        s%g = 0
        s%cr = 0
        s%cv = 0
        s%r = sys%r
        s%v = sys%v
    end subroutine radau_init

    subroutine radau_advance(s, sys, t_out)
        type(radau_state), intent(inout) :: s
        type(nbody_system), intent(inout) :: sys
        real(dp), intent(in) :: t_out
        real(dp) :: left, dt_free, saved(7,3,sys%n)
        do
            left = (t_out - s%t) + s%tcomp
            if (left <= 0) exit
            if (s%dt >= left) then
                !Shorten the last step to land exactly on t_out, then go back to
                !the step the error control had wanted, with its polynomial
                !carried forward to the new starting time
                dt_free = s%dt
                saved = s%b
                call rescale(s, left/dt_free)
                s%dt = left
                call step(s, sys)
                if (abs((s%t - t_out) - s%tcomp) <= 4*spacing(t_out)) then
                    call shift_start(saved, left/dt_free, s%b)
                    s%e = s%b
                    s%dt = dt_free
                    s%t = t_out
                    s%tcomp = 0
                    exit
                end if
            else
                call step(s, sys)
            end if
        end do
        sys%r = s%r
        sys%v = s%v
    end subroutine radau_advance

    !Take one accepted step of length s%dt (or shorter, if that proves too
    !long), then set s%dt and the predicted b for the step after it
    subroutine step(s, sys)
        type(radau_state), intent(inout) :: s
        type(nbody_system), intent(in) :: sys
        real(dp) :: c(7,7), dt, x, dtnew, amax, err, errold, tmp, old, tau2, gdiff, bold(7), q
        real(dp) :: y2, y3, y4, ak, jk, sk
        integer :: i, j, k, m, it, n
        n = sys%n
        call g_to_b_matrix(c)
        call accel_all(sys, s%r, s%v, s%a0)
        s%evals = s%evals + n
        do
            dt = s%dt
            call b_to_g(c, s%b, s%g, n)
            errold = huge(1._dp)
            do it = 1,12
                err = 0
                amax = 0
                do k = 1,7
                    x = h(k)*dt
                    do i = 1,n
                        do j = 1,3
                            associate (b => s%b(:,j,i), hk => h(k))
                                s%rs(j,i) = s%r(j,i) + (x*(s%v(j,i) + x*(s%a0(j,i)/2 + hk*(b(1)/6 + hk*(b(2)/12 &
                                    + hk*(b(3)/20 + hk*(b(4)/30 + hk*(b(5)/42 + hk*(b(6)/56 + hk*b(7)/72)))))))) - s%cr(j,i))
                            end associate
                        end do
                    end do
                    if (sys%relativity) then
                        do i = 1,n
                            do j = 1,3
                                associate (b => s%b(:,j,i), hk => h(k))
                                    s%vs(j,i) = s%v(j,i) + (x*(s%a0(j,i) + hk*(b(1)/2 + hk*(b(2)/3 + hk*(b(3)/4 &
                                        + hk*(b(4)/5 + hk*(b(5)/6 + hk*(b(6)/7 + hk*b(7)/8))))))) - s%cv(j,i))
                                end associate
                            end do
                        end do
                    end if
                    call accel_all(sys, s%rs, s%vs, s%acc)
                    s%evals = s%evals + n
                    !Update g(k) by divided differences, and b to match
                    do i = 1,n
                        do j = 1,3
                            gdiff = (s%acc(j,i) - s%a0(j,i))/h(k)
                            do m = 1,k-1
                                gdiff = (gdiff - s%g(m,j,i))/(h(k) - h(m))
                            end do
                            old = s%g(k,j,i)
                            s%g(k,j,i) = gdiff
                            tmp = gdiff - old
                            s%b(1:k,j,i) = s%b(1:k,j,i) + tmp*c(1:k,k)
                            if (k == 7) then
                                err = max(err, abs(tmp))
                                amax = max(amax, abs(s%acc(j,i)))
                            end if
                        end do
                    end do
                end do
                err = err/amax
                !Stop once the highest term has settled, or stopped improving
                if (err < 1e-16_dp .or. (it > 2 .and. err >= errold)) exit
                errold = err
            end do

            !Timescale of each body from its acceleration and the first two
            !derivatives of that at the end of the step (Pham, Rein & Spiegel 2024)
            tau2 = huge(1._dp)
            do i = 1,n
                y2 = 0
                y3 = 0
                y4 = 0
                do j = 1,3
                    ak = s%a0(j,i)
                    jk = 0
                    sk = 0
                    do m = 1,7
                        ak = ak + s%b(m,j,i)
                        jk = jk + m*s%b(m,j,i)
                        sk = sk + m*(m-1)*s%b(m,j,i)
                    end do
                    y2 = y2 + ak**2
                    y3 = y3 + (jk/dt)**2
                    y4 = y4 + (sk/dt**2)**2
                end do
                if (y2 > 0 .and. y3 + y4 > 0) tau2 = min(tau2, 2*y2/(y3 + sqrt(y4*y2)))
            end do
            dtnew = min(s%eta*sqrt(tau2), max_change*dt)
            if (dtnew < dt/max_change) then
                !Far too long: redo it. The fitted polynomial still describes
                !the start of the step, so shrink it to the new length
                call rescale(s, dtnew/dt)
                s%dt = dtnew
                s%rejected = s%rejected + 1
                cycle
            end if
            exit
        end do

        do i = 1,n
            do j = 1,3
                associate (b => s%b(:,j,i))
                    call kahan_add(s%r(j,i), s%cr(j,i), dt*s%v(j,i) + dt**2*(s%a0(j,i)/2 + b(1)/6 + b(2)/12 &
                        + b(3)/20 + b(4)/30 + b(5)/42 + b(6)/56 + b(7)/72) - dt*s%cv(j,i))
                    call kahan_add(s%v(j,i), s%cv(j,i), dt*(s%a0(j,i) + b(1)/2 + b(2)/3 + b(3)/4 + b(4)/5 &
                        + b(5)/6 + b(6)/7 + b(7)/8))
                end associate
            end do
        end do
        call kahan_add(s%t, s%tcomp, dt)
        s%steps = s%steps + 1

        !Predict the next step's b by carrying the polynomial past the end of
        !this one, corrected by how wrong the same prediction was last time
        q = dtnew/dt
        do i = 1,n
            do j = 1,3
                bold = 0
                if (.not. s%first) bold = s%b(:,j,i) - s%e(:,j,i)
                s%e(:,j,i) = shifted(s%b(:,j,i), q)
                s%b(:,j,i) = s%e(:,j,i) + bold
            end do
        end do
        s%first = .false.
        s%dt = dtnew
    end subroutine step

    !Re-express the polynomials for a step ratio times as long, same start
    subroutine rescale(s, ratio)
        type(radau_state), intent(inout) :: s
        real(dp), intent(in) :: ratio
        integer :: m
        do m = 1,7
            s%b(m,:,:) = s%b(m,:,:)*ratio**m
            s%e(m,:,:) = s%e(m,:,:)*ratio**m
        end do
    end subroutine rescale

    !Coefficients of the same polynomials measured from a time x (in steps) later
    pure subroutine shift_start(b, x, bnew)
        real(dp), intent(in) :: b(:,:,:), x
        real(dp), intent(out) :: bnew(:,:,:)
        integer :: m, k
        real(dp) :: binom
        bnew = 0
        do m = 1,7
            binom = 1
            do k = m,7
                bnew(m,:,:) = bnew(m,:,:) + binom*x**(k-m)*b(k,:,:)
                binom = binom*(k+1)/(k+1-m)
            end do
        end do
    end subroutine shift_start

    !Coefficients of the same polynomial measured from the end of the step, in
    !units of the next step (q times as long)
    pure function shifted(b, q) result(e)
        real(dp), intent(in) :: b(7), q
        real(dp) :: e(7)
        e(1) = q*(b(1) + 2*b(2) + 3*b(3) + 4*b(4) + 5*b(5) + 6*b(6) + 7*b(7))
        e(2) = q**2*(b(2) + 3*b(3) + 6*b(4) + 10*b(5) + 15*b(6) + 21*b(7))
        e(3) = q**3*(b(3) + 4*b(4) + 10*b(5) + 20*b(6) + 35*b(7))
        e(4) = q**4*(b(4) + 5*b(5) + 15*b(6) + 35*b(7))
        e(5) = q**5*(b(5) + 6*b(6) + 21*b(7))
        e(6) = q**6*(b(6) + 7*b(7))
        e(7) = q**7*b(7)
    end function shifted

    !The polynomial is a0 + b1 h + b2 h^2 + ..., or equally the Newton form
    !a0 + g1 h + g2 h(h-h1) + g3 h(h-h1)(h-h2) + .... Column k of c holds the
    !power series of the k-th Newton term, so b = c g
    pure subroutine g_to_b_matrix(c)
        real(dp), intent(out) :: c(7,7)
        integer :: k, m
        c = 0
        c(1,1) = 1
        do k = 2,7
            c(1,k) = -h(k-1)*c(1,k-1)
            do m = 2,k
                c(m,k) = c(m-1,k-1) - h(k-1)*c(m,k-1)
            end do
        end do
    end subroutine g_to_b_matrix

    pure subroutine b_to_g(c, b, g, n)
        integer, intent(in) :: n
        real(dp), intent(in) :: c(7,7), b(7,3,n)
        real(dp), intent(out) :: g(7,3,n)
        integer :: i, j, m
        do i = 1,n
            do j = 1,3
                g(:,j,i) = b(:,j,i)
                do m = 7,2,-1
                    g(1:m-1,j,i) = g(1:m-1,j,i) - c(1:m-1,m)*g(m,j,i)
                end do
            end do
        end do
    end subroutine b_to_g

end module integrator_radau
