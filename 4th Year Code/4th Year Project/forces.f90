!Gravitational accelerations by direct summation
module forces
    use constants
    use body_system
    implicit none

    !Up to this many massive bodies the forces are always worked out on one
    !thread: starting more costs longer than the work they would share
    integer, parameter :: parallel_threshold = 128

contains

    !Threads worth using for one force calculation
    function threads_for(sys) result(threads)
        !$ use omp_lib
        type(nbody_system), intent(in) :: sys
        integer :: threads
        threads = 1
        if (sys%nmassive <= parallel_threshold) return
        !$ if (.not. omp_in_parallel()) threads = omp_get_max_threads()
    end function threads_for

    !Accelerations acc of every body when they are at positions r with velocities
    !v (velocities matter only for relativity)
    subroutine accel_all(sys, r, v, acc)
        type(nbody_system), intent(in) :: sys
        real(dp), intent(in) :: r(3,sys%n), v(3,sys%n)
        real(dp), intent(out) :: acc(3,sys%n)
        integer :: a, b, i, j
        real(dp) :: dx, dy, dz, r2, w
        !accel_large works out each pair twice, so two threads would gain nothing
        if (threads_for(sys) > 2) then
            call accel_large(sys, r, acc)
        else
            acc = 0
            do a = 1,sys%nmassive
                i = sys%massive(a)
                !Each massive pair is met once: the pulls are equal and opposite
                do b = a+1,sys%nmassive
                    j = sys%massive(b)
                    dx = r(1,j) - r(1,i)
                    dy = r(2,j) - r(2,i)
                    dz = r(3,j) - r(3,i)
                    r2 = dx*dx + dy*dy + dz*dz + sys%eps2
                    w = 1/(r2*sqrt(r2))
                    acc(1,i) = acc(1,i) + sys%gm(j)*w*dx
                    acc(2,i) = acc(2,i) + sys%gm(j)*w*dy
                    acc(3,i) = acc(3,i) + sys%gm(j)*w*dz
                    acc(1,j) = acc(1,j) - sys%gm(i)*w*dx
                    acc(2,j) = acc(2,j) - sys%gm(i)*w*dy
                    acc(3,j) = acc(3,j) - sys%gm(i)*w*dz
                end do
                !Test particles feel massive bodies but pull on nothing
                do b = 1,sys%ntest
                    j = sys%test(b)
                    dx = r(1,i) - r(1,j)
                    dy = r(2,i) - r(2,j)
                    dz = r(3,i) - r(3,j)
                    r2 = dx*dx + dy*dy + dz*dz + sys%eps2
                    w = sys%gm(i)/(r2*sqrt(r2))
                    acc(1,j) = acc(1,j) + w*dx
                    acc(2,j) = acc(2,j) + w*dy
                    acc(3,j) = acc(3,j) + w*dz
                end do
            end do
        end if
        if (sys%relativity) call add_relativity(sys, r, v, acc)
    end subroutine accel_all

    !Same as accel_all for many bodies. Every body sums over all the massive
    !ones, so the outer loop splits between threads with no shared writes
    subroutine accel_large(sys, r, acc)
        type(nbody_system), intent(in) :: sys
        real(dp), intent(in) :: r(3,sys%n)
        real(dp), intent(out) :: acc(3,sys%n)
        real(dp) :: x(sys%nmassive), y(sys%nmassive), z(sys%nmassive), m(sys%nmassive)
        real(dp) :: ax, ay, az, dx, dy, dz, r2, w
        integer :: i, b, ns
        ns = sys%nmassive
        x = r(1,sys%massive)
        y = r(2,sys%massive)
        z = r(3,sys%massive)
        m = sys%gm(sys%massive)
        !$omp parallel do default(shared) private(i,b,ax,ay,az,dx,dy,dz,r2,w) schedule(static)
        do i = 1,sys%n
            ax = 0
            ay = 0
            az = 0
            !$omp simd private(dx,dy,dz,r2,w) reduction(+:ax,ay,az)
            do b = 1,ns
                dx = x(b) - r(1,i)
                dy = y(b) - r(2,i)
                dz = z(b) - r(3,i)
                r2 = dx*dx + dy*dy + dz*dz
                !r2 is zero only for a body and itself, which must add nothing
                w = merge(0._dp, m(b), r2 <= 0)
                r2 = merge(1._dp, r2 + sys%eps2, r2 <= 0)
                w = w/(r2*sqrt(r2))
                ax = ax + w*dx
                ay = ay + w*dy
                az = az + w*dz
            end do
            acc(1,i) = ax
            acc(2,i) = ay
            acc(3,i) = az
        end do
        !$omp end parallel do
    end subroutine accel_large

    !Acceleration of the bodies marked active only
    subroutine accel_active(sys, r, v, active, acc)
        type(nbody_system), intent(in) :: sys
        real(dp), intent(in) :: r(3,sys%n), v(3,sys%n)
        logical, intent(in) :: active(sys%n)
        real(dp), intent(inout) :: acc(3,sys%n)
        integer :: i
        !Not an OpenMP if clause, which would cost several times the work itself
        !when there are only a few bodies
        if (threads_for(sys) > 1) then
            !$omp parallel do private(i) schedule(dynamic,16)
            do i = 1,sys%n
                if (active(i)) acc(:,i) = accel_one(sys, r, v, i)
            end do
            !$omp end parallel do
        else
            do i = 1,sys%n
                if (active(i)) acc(:,i) = accel_one(sys, r, v, i)
            end do
        end if
    end subroutine accel_active

    pure function accel_one(sys, r, v, i) result(acc)
        type(nbody_system), intent(in) :: sys
        real(dp), intent(in) :: r(3,sys%n), v(3,sys%n)
        integer, intent(in) :: i
        real(dp) :: acc(3), d(3), r2
        integer :: b, j, c
        acc = 0
        do b = 1,sys%nmassive
            j = sys%massive(b)
            if (j == i) cycle
            d = r(:,j) - r(:,i)
            r2 = d(1)*d(1) + d(2)*d(2) + d(3)*d(3) + sys%eps2
            acc = acc + (sys%gm(j)/(r2*sqrt(r2)))*d
        end do
        if (sys%relativity) then
            c = sys%central
            if (i /= c) then
                acc = acc + relativity_term(sys%gm(c), r(:,i) - r(:,c), v(:,i) - v(:,c))
            else
                do b = 1,sys%nmassive
                    j = sys%massive(b)
                    if (j /= c) acc = acc - (sys%gm(j)/sys%gm(c)) &
                        *relativity_term(sys%gm(c), r(:,j) - r(:,c), v(:,j) - v(:,c))
                end do
            end if
        end if
    end function accel_one

    !First post-Newtonian correction to the pull of a central body, for relative
    !position d and velocity w. (The simpler 1/r^2 potential often used instead
    !also gives the right perihelion advance, but the wrong orbital speed: tested
    !against the JPL ephemeris it made positions worse, not better.)
    pure function relativity_term(mu, d, w) result(acc)
        real(dp), intent(in) :: mu, d(3), w(3)
        real(dp) :: acc(3), rr
        rr = sqrt(d(1)*d(1) + d(2)*d(2) + d(3)*d(3))
        acc = (mu/(clight**2*rr**3))*((4*mu/rr - dot_product(w, w))*d + (4*dot_product(d, w))*w)
    end function relativity_term

    subroutine add_relativity(sys, r, v, acc)
        type(nbody_system), intent(in) :: sys
        real(dp), intent(in) :: r(3,sys%n), v(3,sys%n)
        real(dp), intent(inout) :: acc(3,sys%n)
        real(dp) :: da(3)
        integer :: i, c
        c = sys%central
        do i = 1,sys%n
            if (i == c) cycle
            da = relativity_term(sys%gm(c), r(:,i) - r(:,c), v(:,i) - v(:,c))
            acc(:,i) = acc(:,i) + da
            acc(:,c) = acc(:,c) - (sys%gm(i)/sys%gm(c))*da
        end do
    end subroutine add_relativity

end module forces
