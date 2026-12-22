!Runs one simulation from start to finish with the chosen integrator, and
!compares the outcomes of two runs
module simulation
    use constants
    use body_system
    use integrator_abm
    use integrator_wh
    use integrator_radau
    implicit none

    type run_settings
        !abm, abm_block, wh, wh8 or radau
        character(len=16) :: method = 'radau'
        real(dp) :: years = 100
        !Error tolerance per step (abm, abm_block)
        real(dp) :: tolerance = 0
        !Steps per orbit of the fastest planet (wh, wh8), or 0 for the default
        real(dp) :: steps_per_orbit = 0
        !Step size factor for radau
        real(dp) :: eta = 0
        !Number of times to record, evenly spaced
        integer :: outputs = 1000
        !Start of the output file names; blank writes no files
        character(len=200) :: prefix = ''
        logical :: progress = .true.
    end type run_settings

    type run_result
        !Largest and final relative errors in energy and angular momentum
        real(dp) :: de_max = 0, de_final = 0, dl_max = 0, dl_final = 0
        integer(i8) :: steps = 0, rejected = 0, evals = 0
        real(dp) :: wall = 0
        logical :: encounter = .false.
        !Extremes of each body's orbit over the outputs
        real(dp), allocatable :: amin(:), amax(:), emin(:), emax(:)
    end type run_result

contains

    !Fill in any setting left at zero with the default for the method
    subroutine set_defaults(set)
        type(run_settings), intent(inout) :: set
        select case (set%method)
        case ('abm')
            if (set%tolerance <= 0) set%tolerance = 5e-12_dp
        case ('abm_block')
            !Bodies not due are only predicted, so a tighter tolerance is needed
            !for the same accuracy as one shared step
            if (set%tolerance <= 0) set%tolerance = 5e-14_dp
        case ('wh')
            if (set%steps_per_orbit <= 0) set%steps_per_orbit = 20
        case ('wh8')
            if (set%steps_per_orbit <= 0) set%steps_per_orbit = 12
        case ('radau')
            if (set%eta <= 0) set%eta = 0.3_dp
        case default
            write(*,*) 'Error: unknown method "', trim(set%method), '". Use abm, abm_block, wh, wh8 or radau'
            stop 1
        end select
    end subroutine set_defaults

    !Same settings but more accurate, for judging the error by comparison
    function tightened(set) result(tight)
        type(run_settings), intent(in) :: set
        type(run_settings) :: tight
        tight = set
        tight%tolerance = set%tolerance/100
        tight%steps_per_orbit = set%steps_per_orbit*2
        tight%eta = set%eta*0.7_dp
    end function tightened

    subroutine run_simulation(sys, set, res)
        type(nbody_system), intent(inout) :: sys
        type(run_settings), intent(in) :: set
        type(run_result), intent(out) :: res
        type(abm_state) :: abm
        type(wh_state) :: wh
        type(radau_state) :: rad
        real(dp) :: e0, l0(3), t, dt_out, pmin, el(6), dt
        integer :: k, i, uo, ud, nout
        integer(i8) :: c0, c1, rate
        logical :: files

        nout = max(set%outputs, 1)
        dt_out = set%years*year/nout
        files = len_trim(set%prefix) > 0
        allocate(res%amin(sys%n), res%amax(sys%n), res%emin(sys%n), res%emax(sys%n))
        res%amin = huge(1._dp)
        res%amax = -huge(1._dp)
        res%emin = huge(1._dp)
        res%emax = 0
        e0 = total_energy(sys)
        l0 = angular_momentum(sys)

        !Shortest orbital period
        pmin = huge(1._dp)
        do i = 1,sys%n
            if (i == sys%central) cycle
            call orbital_elements(sys, i, el(1), el(2), el(3), el(4), el(5), el(6))
            if (el(1) > 0) pmin = min(pmin, twopi*sqrt(el(1)**3/(sys%gm(i) + sys%gm(sys%central))))
        end do

        call system_clock(c0, rate)
        select case (set%method)
        case ('abm', 'abm_block')
            call abm_init(abm, sys, set%tolerance, set%method == 'abm_block', 1._dp)
        case ('wh', 'wh8')
            if (sys%eps2 > 0) call fail('softening cannot be used with wh or wh8')
            if (pmin >= huge(1._dp)) call fail('wh and wh8 need at least one bound orbit')
            !A whole number of steps per output
            dt = dt_out/ceiling(dt_out/(pmin/set%steps_per_orbit), i8)
            call wh_init(wh, sys, merge(2, 8, set%method == 'wh'), dt)
        case ('radau')
            call radau_init(rad, sys, set%eta, min(1e-3_dp*pmin, dt_out))
        end select

        if (files) then
            open(newunit=uo, file=trim(set%prefix)//'_orbits.csv', status='replace', action='write')
            write(uo,'(A)') 'time_yr,body,x_au,y_au,z_au,a_au,e,inc_deg,node_deg,peri_deg,M_deg'
            open(newunit=ud, file=trim(set%prefix)//'_conserved.csv', status='replace', action='write')
            write(ud,'(A)') 'time_yr,energy_error,angular_momentum_error'
        end if
        call record(0._dp)
        do k = 1,nout
            t = k*dt_out
            select case (set%method)
            case ('abm', 'abm_block')
                call abm_advance(abm, sys, t)
            case ('wh', 'wh8')
                call wh_advance(wh, sys, t)
            case ('radau')
                call radau_advance(rad, sys, t)
            end select
            call record(t)
            if (set%progress) then
                if ((10_i8*k)/nout > (10_i8*(k-1))/nout) write(*,'(I5,A)') (100_i8*k)/nout, '% done'
            end if
        end do
        if (files) then
            close(uo)
            close(ud)
        end if
        call system_clock(c1)
        res%wall = real(c1 - c0, dp)/rate
        res%steps = abm%steps + wh%steps + rad%steps
        res%rejected = abm%rejected + rad%rejected
        res%evals = abm%evals + wh%evals + rad%evals
        res%encounter = wh%encounter

    contains

        subroutine record(time)
            real(dp), intent(in) :: time
            real(dp) :: de, dl, o(6)
            integer :: j
            de = (total_energy(sys) - e0)/e0
            dl = norm2(angular_momentum(sys) - l0)/max(norm2(l0), tiny(1._dp))
            res%de_final = de
            res%dl_final = dl
            res%de_max = max(res%de_max, abs(de))
            res%dl_max = max(res%dl_max, dl)
            if (files) write(ud,'(ES23.15,2(",",ES11.3))') time/year, de, dl
            do j = 1,sys%n
                if (j == sys%central) cycle
                call orbital_elements(sys, j, o(1), o(2), o(3), o(4), o(5), o(6))
                res%amin(j) = min(res%amin(j), o(1))
                res%amax(j) = max(res%amax(j), o(1))
                res%emin(j) = min(res%emin(j), o(2))
                res%emax(j) = max(res%emax(j), o(2))
                if (files) write(uo,'(ES23.15,",",A,9(",",ES17.9))') time/year, trim(sys%name(j)), &
                    (sys%r(:,j) - sys%r(:,sys%central))/AU, o(1)/AU, o(2), o(3:6)/degree
            end do
        end subroutine record
    end subroutine run_simulation

    !Angle (degrees) and distance (AU) between where two runs put body i
    subroutine position_difference(a, b, i, angle, dist)
        type(nbody_system), intent(in) :: a, b
        integer, intent(in) :: i
        real(dp), intent(out) :: angle, dist
        real(dp) :: ra(3), rb(3)
        ra = a%r(:,i) - a%r(:,a%central)
        rb = b%r(:,i) - b%r(:,b%central)
        dist = norm2(ra - rb)/AU
        angle = atan2(norm2(cross(ra, rb)), dot_product(ra, rb))/degree
    end subroutine position_difference

end module simulation
