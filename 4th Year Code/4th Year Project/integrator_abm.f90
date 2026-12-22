!The 4th order Adams-Bashforth-Moulton predictor-corrector of the dissertation,
!with an adaptive timestep that is either shared by every body or separate for
!each one (block timesteps)
module integrator_abm
    use constants
    use body_system
    use forces
    implicit none
    private
    public :: abm_state, abm_init, abm_advance

    type abm_state
        logical :: individual = .false.
        real(dp) :: tol = 0
        !Seconds per tick. Times are whole numbers of ticks and steps are powers
        !of two ticks, so different step levels meet at exactly the same times
        real(dp) :: tick = 0
        !Histories, indexed (xyz, point, body): points -6..0 are past steps,
        !1 is the prediction and 2 the correction for the step being taken
        real(dp), allocatable :: v(:,:,:), a(:,:,:)
        real(dp), allocatable :: r(:,:), rp(:,:), rc(:,:), vp(:,:), acc(:,:)
        !Rounding errors carried forward by compensated summation
        real(dp), allocatable :: cr(:,:), cv(:,:), crnew(:,:), cvnew(:,:)
        real(dp), allocatable :: err(:)
        integer(i8), allocatable :: hstep(:), tcur(:)
        !Accepted steps since the timestep last changed
        integer, allocatable :: accepted(:)
        logical, allocatable :: active(:), reject(:), done(:)
        integer(i8) :: steps = 0, rejected = 0, evals = 0
    end type abm_state

    integer(i8), parameter :: ticks_per_first_step = 256_i8
    integer(i8), parameter :: max_step = 2_i8**40
    real(dp), parameter :: small = 1e-10_dp

contains

    !Start the history off with four tiny second-order (velocity Verlet) steps
    subroutine abm_init(s, sys, tol, individual, first_step)
        type(abm_state), intent(inout) :: s
        type(nbody_system), intent(in) :: sys
        real(dp), intent(in) :: tol, first_step
        logical, intent(in) :: individual
        integer :: n, k
        real(dp), allocatable :: anew(:,:)
        n = sys%n
        s%individual = individual
        s%tol = tol
        s%tick = first_step/ticks_per_first_step
        allocate(s%v(3,-6:2,n), s%a(3,-6:2,n), s%r(3,n), s%rp(3,n), s%rc(3,n), s%vp(3,n), s%acc(3,n))
        allocate(s%cr(3,n), s%cv(3,n), s%crnew(3,n), s%cvnew(3,n), s%err(n), s%hstep(n), s%tcur(n))
        allocate(s%accepted(n), s%active(n), s%reject(n), s%done(n), anew(3,n))
        s%v = 0
        s%a = 0
        s%cr = 0
        s%cv = 0
        s%r = sys%r
        s%v(:,0,:) = sys%v
        call accel_all(sys, s%r, sys%v, anew)
        s%a(:,0,:) = anew
        do k = 1,4
            s%r = s%r + s%v(:,0,:)*first_step + 0.5_dp*s%a(:,0,:)*first_step**2
            call accel_all(sys, s%r, s%v(:,0,:) + s%a(:,0,:)*first_step, anew)
            s%v(:,1,:) = s%v(:,0,:) + 0.5_dp*(s%a(:,0,:) + anew)*first_step
            s%a(:,1,:) = anew
            s%v(:,-6:0,:) = s%v(:,-5:1,:)
            s%a(:,-6:0,:) = s%a(:,-5:1,:)
        end do
        s%hstep = ticks_per_first_step
        s%tcur = 4*ticks_per_first_step
        !Five equally spaced points (-4..0): one more than after a step change
        s%accepted = 1
    end subroutine abm_init

    !Integrate until every body has reached t_out, and return positions and
    !velocities at exactly t_out by interpolating within each body's last step.
    !The integrator's own state carries on from wherever its steps finished
    subroutine abm_advance(s, sys, t_out)
        type(abm_state), intent(inout) :: s
        type(nbody_system), intent(inout) :: sys
        real(dp), intent(in) :: t_out
        integer :: i, n
        integer(i8) :: tblock
        real(dp) :: h, e, dr(3), dv(3)
        n = sys%n
        s%done = .false.
        do i = 1,n
            if (s%tcur(i)*s%tick >= t_out) call output_body(i)
        end do
        do while (.not. all(s%done))
            !Advance only the bodies due at the earliest due time
            tblock = minval(s%tcur + s%hstep)
            s%active = ((s%tcur + s%hstep) == tblock)

            !Predict every body to that time from its own history
            do i = 1,n
                h = s%hstep(i)*s%tick
                e = real(tblock - s%tcur(i), dp)/real(s%hstep(i), dp)
                s%rp(:,i) = s%r(:,i) + h*adams_integral(e, s%v(:,-3:0,i))
                if (s%active(i) .or. sys%relativity) s%vp(:,i) = s%v(:,0,i) + h*adams_integral(e, s%a(:,-3:0,i))
            end do
            call evaluate(s%rp)

            !Correct the active bodies
            s%rc = s%rp
            do i = 1,n
                if (.not. s%active(i)) cycle
                s%v(:,1,i) = s%vp(:,i)
                s%a(:,1,i) = s%acc(:,i)
                h = s%hstep(i)*s%tick
                dr = (h/24)*(s%v(:,-2,i) - 5*s%v(:,-1,i) + 19*s%v(:,0,i) + 9*s%v(:,1,i))
                dv = (h/24)*(s%a(:,-2,i) - 5*s%a(:,-1,i) + 19*s%a(:,0,i) + 9*s%a(:,1,i))
                s%rc(:,i) = s%r(:,i)
                s%crnew(:,i) = s%cr(:,i)
                call kahan_add(s%rc(:,i), s%crnew(:,i), dr)
                s%v(:,2,i) = s%v(:,0,i)
                s%cvnew(:,i) = s%cv(:,i)
                call kahan_add(s%v(:,2,i), s%cvnew(:,i), dv)
                s%vp(:,i) = s%v(:,2,i)
            end do
            call evaluate(s%rc)

            !Error of each active body from predictor minus corrector, using
            !vector lengths so that a coordinate passing zero does no harm
            s%err = 0
            do i = 1,n
                if (.not. s%active(i)) cycle
                s%a(:,2,i) = s%acc(:,i)
                s%err(i) = (19._dp/270)*max(reldiff(s%rc(:,i), s%rp(:,i)), &
                                            reldiff(s%v(:,2,i), s%v(:,1,i)), &
                                            reldiff(s%a(:,2,i), s%a(:,1,i)))
            end do

            !Too big an error: halve the step of the bodies at fault and redo.
            !Halving needs 5 history points and only 4 exist right after a change
            if (s%individual) then
                s%reject = s%active .and. s%err > s%tol .and. s%accepted >= 1 .and. s%hstep > 1
            else
                s%reject = any(s%err > s%tol) .and. s%accepted(1) >= 1 .and. s%hstep(1) > 1
            end if
            if (any(s%reject)) then
                do i = 1,n
                    if (.not. s%reject(i)) cycle
                    call halve_history(s%v(:,:,i))
                    call halve_history(s%a(:,:,i))
                    s%hstep(i) = s%hstep(i)/2
                    s%accepted(i) = 0
                end do
                s%rejected = s%rejected + 1
                cycle
            end if

            !Accept: move each active body's history back one place
            do i = 1,n
                if (.not. s%active(i)) cycle
                s%v(:,-6:-1,i) = s%v(:,-5:0,i)
                s%a(:,-6:-1,i) = s%a(:,-5:0,i)
                s%r(:,i) = s%rc(:,i)
                s%v(:,0,i) = s%v(:,2,i)
                s%a(:,0,i) = s%a(:,2,i)
                s%cr(:,i) = s%crnew(:,i)
                s%cv(:,i) = s%cvnew(:,i)
                s%tcur(i) = tblock
                s%accepted(i) = s%accepted(i) + 1
                if (.not. s%done(i) .and. tblock*s%tick >= t_out) call output_body(i)
            end do
            s%steps = s%steps + 1

            !Double steps whose error is needlessly small. A body on its own step
            !may only move up when its time is a multiple of the longer step
            if (s%individual) then
                do i = 1,n
                    if (s%active(i) .and. s%err(i) < 0.01_dp*s%tol .and. s%accepted(i) >= 7 &
                        .and. mod(s%tcur(i), 2*s%hstep(i)) == 0 .and. s%hstep(i) < max_step) call double_step(i)
                end do
            else if (all(s%err < 0.01_dp*s%tol) .and. s%accepted(1) >= 7 .and. s%hstep(1) < max_step) then
                do i = 1,n
                    call double_step(i)
                end do
            end if
        end do

    contains

        subroutine evaluate(pos)
            real(dp), intent(in) :: pos(3,n)
            if (all(s%active)) then
                call accel_all(sys, pos, s%vp, s%acc)
            else
                call accel_active(sys, pos, s%vp, s%active, s%acc)
            end if
            s%evals = s%evals + count(s%active)
        end subroutine evaluate

        subroutine output_body(j)
            integer, intent(in) :: j
            real(dp) :: x, hh
            hh = s%hstep(j)*s%tick
            x = (t_out - s%tcur(j)*s%tick)/hh
            sys%r(:,j) = s%r(:,j) + hh*adams_integral(x, s%v(:,-3:0,j))
            sys%v(:,j) = s%v(:,0,j) + hh*adams_integral(x, s%a(:,-3:0,j))
            s%done(j) = .true.
        end subroutine output_body

        subroutine double_step(j)
            integer, intent(in) :: j
            s%v(:,-1,j) = s%v(:,-2,j)
            s%v(:,-2,j) = s%v(:,-4,j)
            s%v(:,-3,j) = s%v(:,-6,j)
            s%a(:,-1,j) = s%a(:,-2,j)
            s%a(:,-2,j) = s%a(:,-4,j)
            s%a(:,-3,j) = s%a(:,-6,j)
            s%hstep(j) = 2*s%hstep(j)
            s%accepted(j) = 0
        end subroutine double_step

    end subroutine abm_advance

    pure function reldiff(x, y) result(d)
        real(dp), intent(in) :: x(3), y(3)
        real(dp) :: d
        d = sqrt(sum((x - y)**2))/(sqrt(sum(x**2)) + small)
    end function reldiff

    !Integral from step 0 to step x (in units of the step) of the cubic through
    !the last four points. x = 1 is the Adams-Bashforth predictor, 0 < x < 1
    !predicts part of a step and x < 0 interpolates back into the last one
    pure function adams_integral(x, f) result(res)
        real(dp), intent(in) :: x, f(3,-3:0)
        real(dp) :: res(3), c1, c2, c3
        c1 = x**2/2
        c2 = x**3/6 + x**2/4
        c3 = x**4/24 + x**3/6 + x**2/6
        res = x*f(:,0) + c1*(f(:,0) - f(:,-1)) + c2*(f(:,0) - 2*f(:,-1) + f(:,-2)) &
            + c3*(f(:,0) - 3*f(:,-1) + 3*f(:,-2) - f(:,-3))
    end function adams_integral

    !Halve the spacing of a history by interpolation (dissertation eqns 13, 14)
    pure subroutine halve_history(f)
        real(dp), intent(inout) :: f(3,-6:2)
        real(dp) :: f1(3), f3(3)
        f1 = (-5*f(:,-4) + 28*f(:,-3) - 70*f(:,-2) + 140*f(:,-1) + 35*f(:,0))/128
        f3 = (3*f(:,-4) - 20*f(:,-3) + 90*f(:,-2) + 60*f(:,-1) - 5*f(:,0))/128
        f(:,-2) = f(:,-1)
        f(:,-1) = f1
        f(:,-3) = f3
    end subroutine halve_history

end module integrator_abm
