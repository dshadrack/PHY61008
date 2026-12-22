!The set of bodies being simulated: storage, input/output, conserved quantities
!and orbital elements. Nothing here depends on which integrator is used
module body_system
    use constants
    implicit none

    type nbody_system
        integer :: n = 0
        !Heaviest body: orbits and relativity are measured relative to it
        integer :: central = 1
        !Softening length squared (m^2) and whether to include relativity
        real(dp) :: eps2 = 0
        logical :: relativity = .false.
        !G*M (m^3/s^2), positions (m) and velocities (m/s), indexed (xyz, body)
        real(dp), allocatable :: gm(:), r(:,:), v(:,:)
        character(len=16), allocatable :: name(:)
        !Bodies with mass (these pull on others) and without (test particles)
        integer :: nmassive = 0, ntest = 0
        integer, allocatable :: massive(:), test(:)
    end type nbody_system

contains

    subroutine allocate_system(sys, n)
        type(nbody_system), intent(inout) :: sys
        integer, intent(in) :: n
        if (allocated(sys%gm)) deallocate(sys%gm, sys%r, sys%v, sys%name)
        allocate(sys%gm(n), sys%r(3,n), sys%v(3,n), sys%name(n))
        sys%n = n
        sys%gm = 0
        sys%r = 0
        sys%v = 0
        sys%name = ''
    end subroutine allocate_system

    !Work out the central body and mass lists, and move to the centre of mass frame
    subroutine prepare_system(sys)
        type(nbody_system), intent(inout) :: sys
        integer :: i
        real(dp) :: com(3), cov(3), mtot
        sys%central = maxloc(sys%gm, 1)
        sys%nmassive = count(sys%gm > 0)
        sys%ntest = sys%n - sys%nmassive
        if (sys%nmassive == 0) call fail('every body has zero mass')
        if (allocated(sys%massive)) deallocate(sys%massive, sys%test)
        allocate(sys%massive(sys%nmassive), sys%test(sys%ntest))
        sys%massive = pack([(i, i=1,sys%n)], sys%gm > 0)
        sys%test = pack([(i, i=1,sys%n)], .not. sys%gm > 0)
        mtot = sum(sys%gm)
        com = matmul(sys%r, sys%gm)/mtot
        cov = matmul(sys%v, sys%gm)/mtot
        do i = 1,sys%n
            sys%r(:,i) = sys%r(:,i) - com
            sys%v(:,i) = sys%v(:,i) - cov
        end do
    end subroutine prepare_system

    !The original starting conditions: planets on circular orbits at the speeds
    !used in the dissertation, each at a random angle
    subroutine random_solar_system(sys)
        type(nbody_system), intent(inout) :: sys
        real(dp), parameter :: mass(7) = [1.99e30_dp, 5.97e24_dp, 1.898e27_dp, 6.4171e23_dp, &
                                          5.683e26_dp, 8.681e25_dp, 1.024e26_dp]
        real(dp), parameter :: dist(7) = [0._dp, 1._dp, 5.2_dp, 1.52_dp, 9.583_dp, 19.201_dp, 30.07_dp]
        real(dp), parameter :: speed(7) = [0._dp, 29780._dp, 13060._dp, 24070._dp, 9680._dp, 6800._dp, 5430._dp]
        character(len=16), parameter :: names(7) = [character(len=16) :: 'Sun', 'Earth', 'Jupiter', 'Mars', &
                                                    'Saturn', 'Uranus', 'Neptune']
        real(dp) :: theta(7)
        call allocate_system(sys, 7)
        call random_number(theta)
        theta = theta*twopi
        sys%name = names
        sys%gm = G*mass
        sys%r(1,:) = -dist*AU*sin(theta)
        sys%r(2,:) = dist*AU*cos(theta)
        sys%v(1,:) = -speed*cos(theta)
        sys%v(2,:) = -speed*sin(theta)
    end subroutine random_solar_system

    !Read bodies from a text file. Blank lines and lines starting with # are
    !skipped. The first real line says how the bodies are given:
    !  cartesian : name  mass  x y z  vx vy vz     (solar masses, AU, AU/day)
    !  elements  : name  mass  a e inc node peri M (solar masses, AU, degrees),
    !              relative to the first body, whose own elements are ignored
    subroutine read_system(sys, filename)
        type(nbody_system), intent(inout) :: sys
        character(len=*), intent(in) :: filename
        character(len=400) :: line
        character(len=16) :: layout
        integer :: u, ios, n, pass, lineno
        real(dp) :: x(7)
        character(len=16) :: name
        open(newunit=u, file=filename, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            write(*,*) 'Error: cannot open bodies file ', trim(filename)
            stop 1
        end if
        !First pass counts the bodies, second pass stores them
        do pass = 1,2
            rewind(u)
            layout = ''
            n = 0
            lineno = 0
            do
                read(u,'(A)',iostat=ios) line
                if (ios /= 0) exit
                lineno = lineno + 1
                line = adjustl(line)
                if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
                if (layout == '') then
                    read(line,*) layout
                    if (layout /= 'cartesian' .and. layout /= 'elements') then
                        write(*,*) 'Error: ', trim(filename), ' must start with "cartesian" or "elements"'
                        stop 1
                    end if
                    cycle
                end if
                n = n + 1
                if (pass == 1) cycle
                read(line,*,iostat=ios) name, x
                if (ios /= 0) then
                    write(*,*) 'Error: bad body on line', lineno, ' of ', trim(filename)
                    stop 1
                end if
                sys%name(n) = name
                sys%gm(n) = x(1)*GMsun
                if (layout == 'cartesian') then
                    sys%r(:,n) = x(2:4)*AU
                    sys%v(:,n) = x(5:7)*AU/day
                else if (n > 1) then
                    call elements_to_state(sys%gm(1) + sys%gm(n), x(2)*AU, x(3), x(4)*degree, x(5)*degree, &
                                           x(6)*degree, x(7)*degree, sys%r(:,n), sys%v(:,n))
                end if
            end do
            if (pass == 1) then
                if (n < 2) call fail('the bodies file needs at least two bodies')
                call allocate_system(sys, n)
            end if
        end do
        close(u)
    end subroutine read_system

    !Write the current state in the same layout read_system reads, at full
    !precision, so that a run can be carried on from where it stopped
    subroutine write_system(sys, filename, t)
        type(nbody_system), intent(in) :: sys
        character(len=*), intent(in) :: filename
        real(dp), intent(in) :: t
        integer :: u, i
        open(newunit=u, file=filename, status='replace', action='write')
        write(u,'(A,ES24.16,A)') '# State after', t/year, ' years'
        write(u,'(A)') 'cartesian'
        write(u,'(A)') '# name  mass(Msun)  x y z (AU)  vx vy vz (AU/day)'
        do i = 1,sys%n
            write(u,'(A,7ES25.16)') "'"//trim(sys%name(i))//"'", sys%gm(i)/GMsun, sys%r(:,i)/AU, sys%v(:,i)*day/AU
        end do
        close(u)
    end subroutine write_system

    !Turn each planet through a random angle about the z axis (used to make a set
    !of different runs from one file). Bodies not bound to the central one, such
    !as a passing star, are left alone
    subroutine randomise_phases(sys)
        type(nbody_system), intent(inout) :: sys
        integer :: i, c
        real(dp) :: ang, dr(3), dv(3), u
        c = maxloc(sys%gm, 1)
        do i = 1,sys%n
            call random_number(u)
            if (i == c) cycle
            dr = sys%r(:,i) - sys%r(:,c)
            dv = sys%v(:,i) - sys%v(:,c)
            if (0.5_dp*sum(dv**2) - (sys%gm(c)+sys%gm(i))/norm2(dr) >= 0) cycle
            ang = twopi*u
            sys%r(:,i) = sys%r(:,c) + rotz(dr, ang)
            sys%v(:,i) = sys%v(:,c) + rotz(dv, ang)
        end do
    contains
        pure function rotz(x, th) result(y)
            real(dp), intent(in) :: x(3), th
            real(dp) :: y(3)
            y = [x(1)*cos(th) - x(2)*sin(th), x(1)*sin(th) + x(2)*cos(th), x(3)]
        end function rotz
    end subroutine randomise_phases

    !Total energy (J)
    function total_energy(sys) result(e)
        type(nbody_system), intent(in) :: sys
        real(dp) :: e, r2, comp, muc, x, v2
        integer :: a, b, i, j, c
        e = 0
        comp = 0
        c = sys%central
        muc = sys%gm(c)
        do a = 1,sys%nmassive
            i = sys%massive(a)
            call kahan_add(e, comp, 0.5_dp*sys%gm(i)*sum(sys%v(:,i)**2))
            do b = a+1,sys%nmassive
                j = sys%massive(b)
                r2 = sum((sys%r(:,i) - sys%r(:,j))**2)
                call kahan_add(e, comp, -sys%gm(i)*sys%gm(j)/sqrt(r2 + sys%eps2))
            end do
            if (sys%relativity .and. i /= c) then
                !First post-Newtonian energy of the orbit about the central body
                x = muc/norm2(sys%r(:,i) - sys%r(:,c))
                v2 = sum((sys%v(:,i) - sys%v(:,c))**2)
                call kahan_add(e, comp, sys%gm(i)/clight**2*(0.375_dp*v2**2 + 0.5_dp*x*(3*v2 + x)))
            end if
        end do
        e = e/G
    end function total_energy

    !Total angular momentum vector (kg m^2/s)
    function angular_momentum(sys) result(l)
        type(nbody_system), intent(in) :: sys
        real(dp) :: l(3), comp(3), dl(3), dr(3), dv(3)
        integer :: i, k, c
        c = sys%central
        l = 0
        comp = 0
        do i = 1,sys%n
            dl = sys%gm(i)*cross(sys%r(:,i), sys%v(:,i))
            if (sys%relativity .and. i /= c) then
                dr = sys%r(:,i) - sys%r(:,c)
                dv = sys%v(:,i) - sys%v(:,c)
                dl = dl + (sys%gm(i)/clight**2*(0.5_dp*sum(dv**2) + 3*sys%gm(c)/norm2(dr)))*cross(dr, dv)
            end if
            do k = 1,3
                call kahan_add(l(k), comp(k), dl(k))
            end do
        end do
        l = l/G
    end function angular_momentum

    pure function cross(x, y) result(z)
        real(dp), intent(in) :: x(3), y(3)
        real(dp) :: z(3)
        z = [x(2)*y(3) - x(3)*y(2), x(3)*y(1) - x(1)*y(3), x(1)*y(2) - x(2)*y(1)]
    end function cross

    !Compensated (Kahan) summation: total = total + x, with comp carrying the
    !digits that would otherwise be rounded away. Must not be compiled with
    !-ffast-math, which would optimise the correction out
    elemental subroutine kahan_add(total, comp, x)
        real(dp), intent(inout) :: total, comp
        real(dp), intent(in) :: x
        real(dp) :: y, t
        y = x - comp
        t = total + y
        comp = (t - total) - y
        total = t
    end subroutine kahan_add

    !Position and velocity from orbital elements (angles in radians)
    subroutine elements_to_state(mu, a, e, inc, node, peri, manom, r, v)
        real(dp), intent(in) :: mu, a, e, inc, node, peri, manom
        real(dp), intent(out) :: r(3), v(3)
        real(dp) :: ea, d, xp, yp, vxp, vyp, m, p(3), q(3), rr
        integer :: it
        if (e < 0 .or. e >= 1 .or. a <= 0) call fail('elements need a > 0 and 0 <= e < 1; use cartesian for unbound bodies')
        m = modulo(manom + pi, twopi) - pi
        ea = m + sign(0.85_dp*e, m)
        do it = 1,60
            d = (ea - e*sin(ea) - m)/(1 - e*cos(ea))
            ea = ea - d
            if (abs(d) < 1e-15_dp) exit
        end do
        rr = a*(1 - e*cos(ea))
        xp = a*(cos(ea) - e)
        yp = a*sqrt(1 - e**2)*sin(ea)
        vxp = -sqrt(mu*a)/rr*sin(ea)
        vyp = sqrt(mu*a*(1 - e**2))/rr*cos(ea)
        p = [cos(node)*cos(peri) - sin(node)*sin(peri)*cos(inc), &
             sin(node)*cos(peri) + cos(node)*sin(peri)*cos(inc), sin(peri)*sin(inc)]
        q = [-cos(node)*sin(peri) - sin(node)*cos(peri)*cos(inc), &
             -sin(node)*sin(peri) + cos(node)*cos(peri)*cos(inc), cos(peri)*sin(inc)]
        r = xp*p + yp*q
        v = vxp*p + vyp*q
    end subroutine elements_to_state

    !Orbital elements of body i about the central body: semi-major axis (m,
    !negative if unbound), eccentricity, and inclination, node, argument of
    !perihelion and mean anomaly (radians, mean anomaly zero if unbound)
    subroutine orbital_elements(sys, i, a, e, inc, node, peri, manom)
        type(nbody_system), intent(in) :: sys
        integer, intent(in) :: i
        real(dp), intent(out) :: a, e, inc, node, peri, manom
        real(dp) :: r(3), v(3), h(3), ev(3), mu, rr, nx, ny, nn, ea, u, f
        r = sys%r(:,i) - sys%r(:,sys%central)
        v = sys%v(:,i) - sys%v(:,sys%central)
        mu = sys%gm(i) + sys%gm(sys%central)
        rr = norm2(r)
        h = cross(r, v)
        ev = cross(v, h)/mu - r/rr
        e = norm2(ev)
        a = 1/(2/rr - sum(v**2)/mu)
        inc = atan2(sqrt(h(1)**2 + h(2)**2), h(3))
        nx = -h(2)
        ny = h(1)
        nn = sqrt(nx**2 + ny**2)
        node = 0
        if (nn > 1e-12_dp*norm2(h)) then
            node = atan2(ny, nx)
        end if
        !Angle from the node to the body, and from perihelion to the body
        u = atan2(dot_product(cross([cos(node), sin(node), 0._dp], r), h)/norm2(h), r(1)*cos(node) + r(2)*sin(node))
        f = atan2(dot_product(cross(ev, r), h)/norm2(h), dot_product(ev, r))
        peri = modulo(u - f, twopi)
        node = modulo(node, twopi)
        manom = 0
        if (a > 0) then
            ea = 2*atan(sqrt((1 - e)/(1 + e))*tan(f/2))
            manom = modulo(ea - e*sin(ea), twopi)
        end if
    end subroutine orbital_elements

end module body_system
