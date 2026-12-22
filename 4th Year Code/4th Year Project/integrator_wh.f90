!Symplectic Wisdom-Holman integrators for planetary systems.
!
!Each planet's motion is split into its orbit about everything inside it, which
!Kepler's equation solves exactly, and the much smaller pulls between planets,
!applied as kicks. Being symplectic, the energy error oscillates instead of
!growing, and since only the planets' small pulls are approximated the step can
!be a fair fraction of the shortest orbit.
!
!  order 2: Wisdom & Holman (1991), one kick per step
!  order 8: ABA(8,6,4) of Blanes et al. (2013), seven kicks per step, with
!           errors of order (m dt^8, m^2 dt^6, m^3 dt^4), m = planet/star mass
!
!Relativity follows Saha & Tremaine (1994). With h = v^2/2 - mu/r the Kepler
!energy, the first post-Newtonian terms are (3 h^2/2 - v^4/2 - (mu/r)^2)/c^2:
!the first only rescales time along the Kepler orbit, and the other two are
!simple shifts of position and velocity, so the scheme stays symplectic
!
!Needs one dominant mass, orbits that do not cross, and a fixed step
module integrator_wh
    use constants
    use body_system
    implicit none
    private
    public :: wh_state, wh_init, wh_advance

    type wh_state
        integer :: n = 0
        integer :: stages = 0
        real(dp) :: dt = 0
        !Drift and kick coefficients
        real(dp) :: a(8) = 0, b(7) = 0
        !order(k) is the body in place k, innermost first. All arrays below are
        !in that order. q, u: Jacobi positions and velocities (body 1 holds the
        !centre of mass), each with its compensated summation remainder
        integer, allocatable :: order(:)
        real(dp), allocatable :: q(:,:), u(:,:), cq(:,:), cu(:,:)
        real(dp), allocatable :: gm(:), mtot(:), frac(:), hill2(:)
        integer(i8) :: steps = 0, evals = 0
        real(dp) :: t = 0
        logical :: encounter = .false., relativity = .false.
    end type wh_state

contains

    subroutine wh_init(s, sys, order, dt)
        type(wh_state), intent(inout) :: s
        type(nbody_system), intent(in) :: sys
        integer, intent(in) :: order
        real(dp), intent(in) :: dt
        real(dp) :: key(sys%n), el(6), acom(3), vcom(3)
        integer :: n, k, i, j, tmp
        n = sys%n
        s%n = n
        s%dt = dt
        if (order == 2) then
            s%stages = 1
            s%a(1:2) = 0.5_dp
            s%b(1) = 1
        else
            s%stages = 7
            s%a(1:4) = [0.0711334264982231177779387300061549964174_dp, 0.241153427956640098736487795326289649618_dp, &
                        0.521411761772814789212136078067994229991_dp, -0.333698616227678005726562603400438876027_dp]
            s%a(5:8) = s%a(4:1:-1)
            s%b(1:4) = [0.183083687472197221961703757166430291072_dp, 0.310782859898574869507522291054262796375_dp, &
                        -0.0265646185119588006972121379164987592663_dp, 0.0653961422823734184559721793911134363710_dp]
            s%b(5:7) = s%b(3:1:-1)
        end if
        allocate(s%order(n), s%q(3,n), s%u(3,n), s%cq(3,n), s%cu(3,n), s%gm(n), s%mtot(n), s%frac(n), s%hill2(n))

        !Sort by semi-major axis, central body first, unbound bodies last
        do i = 1,n
            s%order(i) = i
            if (i == sys%central) then
                key(i) = 0
            else
                call orbital_elements(sys, i, el(1), el(2), el(3), el(4), el(5), el(6))
                key(i) = merge(el(1), huge(1._dp), el(1) > 0)
            end if
        end do
        do i = 2,n
            do j = i,2,-1
                if (key(s%order(j)) >= key(s%order(j-1))) exit
                tmp = s%order(j)
                s%order(j) = s%order(j-1)
                s%order(j-1) = tmp
            end do
        end do

        !Jacobi coordinates: each body relative to the centre of mass of those inside it
        s%cq = 0
        s%cu = 0
        acom = 0
        vcom = 0
        do k = 1,n
            i = s%order(k)
            s%gm(k) = sys%gm(i)
            s%mtot(k) = s%gm(k)
            if (k > 1) s%mtot(k) = s%mtot(k-1) + s%gm(k)
            s%frac(k) = s%gm(k)/s%mtot(k)
            s%q(:,k) = sys%r(:,i) - acom
            s%u(:,k) = sys%v(:,i) - vcom
            acom = acom + s%frac(k)*s%q(:,k)
            vcom = vcom + s%frac(k)*s%u(:,k)
            !(3 Hill radii)^2, inside which the splitting is not to be trusted
            s%hill2(k) = 0
            if (k > 1 .and. key(i) < huge(1._dp)) s%hill2(k) = 9*(key(i)*(s%gm(k)/(3*s%gm(1)))**(1._dp/3))**2
        end do
        s%q(:,1) = acom
        s%u(:,1) = vcom
        s%relativity = sys%relativity
        if (s%relativity) then
            !The splitting needs canonical momenta, which differ slightly from
            !velocities: v = p (1 - (p^2/2 + 3 mu/r)/c^2)
            do k = 2,n
                vcom = s%u(:,k)
                do j = 1,10
                    s%u(:,k) = vcom/(1 - pn_factor(s%mtot(k), s%q(:,k), s%u(:,k)))
                end do
            end do
        end if
    end subroutine wh_init

    pure function pn_factor(mu, q, p) result(f)
        real(dp), intent(in) :: mu, q(3), p(3)
        real(dp) :: f
        f = (0.5_dp*sum(p**2) + 3*mu/norm2(q))/clight**2
    end function pn_factor

    !Take the whole number of steps that reaches t_out (the caller chooses dt to
    !divide the output interval). Drifts that meet between steps are joined
    subroutine wh_advance(s, sys, t_out)
        type(wh_state), intent(inout) :: s
        type(nbody_system), intent(inout) :: sys
        real(dp), intent(in) :: t_out
        integer(i8) :: istep, nsteps
        integer :: j, k, i
        real(dp) :: r(3,s%n), v(3,s%n), u(3,s%n), vcom(3)
        nsteps = nint((t_out - s%t)/s%dt, i8)
        if (nsteps > 0) call drift(s, s%a(1)*s%dt)
        do istep = 1,nsteps
            do j = 1,s%stages
                if (s%relativity) call shift_positions(s, 0.5_dp*s%b(j)*s%dt)
                call kick(s, s%b(j)*s%dt)
                if (s%relativity) call shift_positions(s, 0.5_dp*s%b(j)*s%dt)
                if (j < s%stages) call drift(s, s%a(j+1)*s%dt)
            end do
            if (istep < nsteps) then
                call drift(s, (s%a(1) + s%a(s%stages+1))*s%dt)
            else
                call drift(s, s%a(s%stages+1)*s%dt)
            end if
        end do
        s%steps = s%steps + nsteps
        s%evals = s%evals + nsteps*s%stages*s%n
        s%t = t_out

        call to_inertial(s, s%q, r)
        u = s%u
        if (s%relativity) then
            do k = 2,s%n
                u(:,k) = u(:,k)*(1 - pn_factor(s%mtot(k), s%q(:,k), s%u(:,k)))
            end do
        end if
        vcom = u(:,1)
        do k = s%n,2,-1
            vcom = vcom - s%frac(k)*u(:,k)
            v(:,k) = vcom + u(:,k)
        end do
        v(:,1) = vcom
        do k = 1,s%n
            i = s%order(k)
            sys%r(:,i) = r(:,k)
            sys%v(:,i) = v(:,k)
        end do
    end subroutine wh_advance

    pure subroutine to_inertial(s, q, r)
        type(wh_state), intent(in) :: s
        real(dp), intent(in) :: q(3,s%n)
        real(dp), intent(out) :: r(3,s%n)
        real(dp) :: com(3)
        integer :: k
        com = q(:,1)
        do k = s%n,2,-1
            com = com - s%frac(k)*q(:,k)
            r(:,k) = com + q(:,k)
        end do
        r(:,1) = com
    end subroutine to_inertial

    !Kepler motion of every planet, and uniform motion of the centre of mass
    subroutine drift(s, dt)
        type(wh_state), intent(inout) :: s
        real(dp), intent(in) :: dt
        real(dp) :: dtk
        integer :: k
        call kahan_add(s%q(:,1), s%cq(:,1), dt*s%u(:,1))
        do k = 2,s%n
            dtk = dt
            if (s%relativity) dtk = dt*(1 + 3*(0.5_dp*sum(s%u(:,k)**2) - s%mtot(k)/norm2(s%q(:,k)))/clight**2)
            call kepler_step(s%mtot(k), dtk, s%q(:,k), s%u(:,k), s%cq(:,k), s%cu(:,k))
        end do
    end subroutine drift

    !The v^4 part of the relativistic correction
    subroutine shift_positions(s, dt)
        type(wh_state), intent(inout) :: s
        real(dp), intent(in) :: dt
        integer :: k
        do k = 2,s%n
            call kahan_add(s%q(:,k), s%cq(:,k), (-2*dt*sum(s%u(:,k)**2)/clight**2)*s%u(:,k))
        end do
    end subroutine shift_positions

    !Pulls between planets. The star's pull nearly cancels against the Kepler
    !orbit already followed, so that difference is worked out directly rather
    !than by subtracting two large numbers
    subroutine kick(s, dt)
        type(wh_state), intent(inout) :: s
        real(dp), intent(in) :: dt
        real(dp) :: r(3,s%n), acc(3,s%n), dstar(3,s%n), d(3), inner(3), off(3), da(3)
        real(dp) :: r2, w, q2, x, y, near2
        integer :: k, j
        call to_inertial(s, s%q, r)
        acc = 0
        !Planet-planet pairs
        do k = 2,s%n-1
            do j = k+1,s%n
                if (s%gm(k) <= 0 .and. s%gm(j) <= 0) cycle
                d(1) = r(1,j) - r(1,k)
                d(2) = r(2,j) - r(2,k)
                d(3) = r(3,j) - r(3,k)
                r2 = d(1)*d(1) + d(2)*d(2) + d(3)*d(3)
                near2 = max(s%hill2(k), s%hill2(j))
                if (r2 < near2) s%encounter = .true.
                w = 1/(r2*sqrt(r2))
                acc(:,k) = acc(:,k) + (s%gm(j)*w)*d
                acc(:,j) = acc(:,j) - (s%gm(k)*w)*d
            end do
        end do
        !Star-planet pairs. off is the star's offset from the centre of mass of
        !the bodies inside planet k, so planet k is at q + off from the star
        off = 0
        do k = 2,s%n
            q2 = sum(s%q(:,k)**2)
            w = 1/(q2*sqrt(q2))
            d = s%q(:,k) + off
            x = dot_product(off, 2*s%q(:,k) + off)/q2
            y = (1 + x)*sqrt(1 + x)
            !-GM0 d/|d|^3 plus the Kepler pull GMtot q/|q|^3
            dstar(:,k) = -(s%gm(1)*w)*(off - (x*(3 + x*(3 + x))/(y*(1 + y)))*d) &
                         + ((s%mtot(k) - s%gm(1))*w)*s%q(:,k)
            w = w/y
            acc(:,1) = acc(:,1) + (s%gm(k)*w)*d
            off = off + s%frac(k)*s%q(:,k)
        end do
        !Turn into Jacobi accelerations. inner is the acceleration of the centre
        !of mass of the bodies inside planet k
        inner = acc(:,1)
        do k = 2,s%n
            da = acc(:,k) + dstar(:,k) - inner
            q2 = sum(s%q(:,k)**2)
            if (s%relativity) then
                call kahan_add(s%u(:,k), s%cu(:,k), dt*(da - (2*(s%mtot(k)/(clight*q2))**2)*s%q(:,k)))
            else
                call kahan_add(s%u(:,k), s%cu(:,k), dt*da)
            end if
            !Planet k's full acceleration, including the star's direct pull
            inner = inner + s%frac(k)*(da - (s%mtot(k)/(q2*sqrt(q2)))*s%q(:,k))
        end do
    end subroutine kick

    !Move along a Kepler orbit for a time dt using universal variables, which
    !work for ellipses, parabolas and hyperbolas alike
    subroutine kepler_step(mu, dt, r, v, cr, cv)
        real(dp), intent(in) :: mu, dt
        real(dp), intent(inout) :: r(3), v(3), cr(3), cv(3)
        real(dp) :: r0, eta, beta, zeta, x, xold, xolder, g1, g2, g3, rnew, f, dx, r1(3), rinv, lo, hi, period
        integer :: it
        logical :: ok
        r0 = sqrt(r(1)*r(1) + r(2)*r(2) + r(3)*r(3))
        rinv = 1/r0
        eta = r(1)*v(1) + r(2)*v(2) + r(3)*v(3)
        beta = 2*mu*rinv - (v(1)*v(1) + v(2)*v(2) + v(3)*v(3))
        zeta = mu - beta*r0
        !Start from a second order guess and use Newton's method
        x = dt*rinv
        x = x*(1 - 0.5_dp*eta*x*rinv)
        xold = huge(x)
        xolder = huge(x)
        ok = .false.
        do it = 1,20
            call stumpff_g(beta, x, g1, g2, g3)
            rnew = r0 + eta*g1 + zeta*g2
            f = r0*x + eta*g2 + zeta*g3 - dt
            if (.not. rnew > 0) exit
            dx = f/rnew
            xolder = xold
            xold = x
            x = x - dx
            !Converged once a step changes nothing, or it flips between two values
            if (x == xold .or. x == xolder .or. abs(dx) < 1e-16_dp*abs(x)) then
                ok = .true.
                exit
            end if
        end do
        if (.not. ok) then
            !Newton can overshoot on very eccentric orbits: fall back on bisection,
            !since elapsed time always increases with x
            lo = 0
            if (beta > 0) then
                period = twopi*mu/(beta*sqrt(beta))
                hi = (abs(dt)/period + 1)*twopi/sqrt(beta)
            else
                hi = abs(dt)*rinv
                do
                    call stumpff_g(beta, sign(hi, dt), g1, g2, g3)
                    if (abs(r0*sign(hi, dt) + eta*g2 + zeta*g3) > abs(dt)) exit
                    hi = 2*hi
                end do
            end if
            do it = 1,200
                x = sign(0.5_dp*(lo + hi), dt)
                if (abs(x) <= lo .or. abs(x) >= hi) exit
                call stumpff_g(beta, x, g1, g2, g3)
                f = r0*x + eta*g2 + zeta*g3
                if (abs(f) > abs(dt)) then
                    hi = abs(x)
                else
                    lo = abs(x)
                end if
            end do
        end if
        call stumpff_g(beta, x, g1, g2, g3)
        rnew = 1/(r0 + eta*g1 + zeta*g2)
        !Gauss's f and g functions, written as changes to r and v so that
        !compensated summation can keep the digits lost in the addition
        r1 = r
        call kahan_add(r, cr, (-mu*g2*rinv)*r1 + (dt - mu*g3)*v)
        call kahan_add(v, cv, (-mu*g1*rinv*rnew)*r1 + (-mu*g2*rnew)*v)
    end subroutine kepler_step

    !G_k = x^k c_k(beta x^2), with c_k the Stumpff functions. The argument is
    !quartered until the series converges fast, then built back up
    pure subroutine stumpff_g(beta, x, g1, g2, g3)
        real(dp), intent(in) :: beta, x
        real(dp), intent(out) :: g1, g2, g3
        real(dp) :: z, c0, c1, c2, c3
        integer :: k, nq
        z = beta*x*x
        nq = 0
        do while (abs(z) > 0.1_dp)
            z = 0.25_dp*z
            nq = nq + 1
        end do
        c3 = (1 - z/42*(1 - z/72*(1 - z/110*(1 - z/156*(1 - z/210)))))
        c3 = (1 - z/20*c3)/6
        c2 = (1 - z/30*(1 - z/56*(1 - z/90*(1 - z/132*(1 - z/182)))))
        c2 = (1 - z/12*c2)/2
        c1 = 1 - z*c3
        c0 = 1 - z*c2
        do k = 1,nq
            c3 = 0.25_dp*(c2 + c0*c3)
            c2 = 0.5_dp*c1*c1
            c1 = c0*c1
            c0 = 2*c0*c0 - 1
        end do
        g1 = x*c1
        g2 = x*x*c2
        g3 = x*x*x*c3
    end subroutine stumpff_g

end module integrator_wh
