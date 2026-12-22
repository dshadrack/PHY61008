!N-body simulation of planetary (and small stellar) systems
!
!  nbody settings.nml   run without questions, using a settings file
!  nbody                ask for the main settings, using the original random
!                       Solar System
!
!The README lists every setting. The integrators are in integrator_*.f90
program nbody
    use constants
    use body_system
    use simulation
    !$ use omp_lib
    implicit none

    !Settings that can be given in the settings file
    character(len=16) :: method = 'radau'
    character(len=200) :: bodies = '', output = '', final_state = ''
    real(dp) :: years = 100, tolerance = 0, steps_per_orbit = 0, eta = 0, softening_au = 0
    integer :: outputs = 1000, runs = 1, seed = 0
    logical :: relativity = .false., check_positions = .false., randomise = .false.
    namelist /settings/ method, bodies, output, final_state, years, tolerance, steps_per_orbit, eta, &
        softening_au, outputs, runs, seed, relativity, check_positions, randomise

    type(run_settings) :: set
    type(nbody_system), allocatable :: start(:), finish(:)
    type(run_result), allocatable :: res(:)
    character(len=200) :: arg, msg
    character(len=1000) :: line
    integer :: ios, u, copy, k

    call get_command_argument(1, arg)
    if (len_trim(arg) > 0) then
        open(newunit=u, file=arg, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            write(*,*) 'Error: cannot open settings file ', trim(arg)
            stop 1
        end if
        !Copy it first: gfortran cannot read a namelist whose last line has no newline
        open(newunit=copy, status='scratch', action='readwrite')
        do
            read(u, '(A)', iostat=ios) line
            if (ios /= 0) exit
            write(copy, '(A)') trim(line)
        end do
        rewind(copy)
        read(copy, nml=settings, iostat=ios, iomsg=msg)
        close(copy)
        if (ios /= 0) then
            write(*,*) 'Error in settings file ', trim(arg), ': ', trim(msg)
            stop 1
        end if
        close(u)
    else
        call ask_settings()
    end if
    if (years <= 0) call fail('years must be greater than zero')
    if (runs < 1) call fail('runs must be at least 1')

    set%method = method
    set%years = years
    set%tolerance = tolerance
    set%steps_per_orbit = steps_per_orbit
    set%eta = eta
    set%outputs = outputs
    set%prefix = output
    set%progress = (runs == 1)
    call set_defaults(set)

    !Starting conditions of every run, made one after another so that a given
    !seed always gives the same set however many threads are used
    call set_seed(seed)
    allocate(start(runs), finish(runs), res(runs))
    do k = 1,runs
        if (len_trim(bodies) > 0) then
            call read_system(start(k), bodies)
            if (randomise) call randomise_phases(start(k))
        else
            call random_solar_system(start(k))
        end if
        start(k)%eps2 = (softening_au*AU)**2
        start(k)%relativity = relativity
        call prepare_system(start(k))
    end do

    if (runs == 1) then
        call single_run()
    else
        call many_runs()
    end if

contains

    subroutine ask_settings()
        integer :: choice
        write(*,*) 'Enter Sim Duration (Years)'
        read(*,*) years
        write(*,*) 'Log Data to Files? (Type 1 for yes, 0 for no)'
        read(*,*) choice
        if (choice == 1) output = 'run'
        write(*,*) 'Choose an integrator:'
        write(*,*) '  1  Wisdom-Holman, high order (fastest for long planetary runs)'
        write(*,*) '  2  Gauss-Radau (most accurate; copes with close encounters)'
        write(*,*) '  3  Adams-Bashforth-Moulton, one shared timestep'
        write(*,*) '  4  Adams-Bashforth-Moulton, per-particle timesteps'
        read(*,*) choice
        select case (choice)
        case (1)
            method = 'wh8'
        case (2)
            method = 'radau'
        case (3)
            method = 'abm'
        case (4)
            method = 'abm_block'
        case default
            call fail('choose 1, 2, 3 or 4')
        end select
        write(*,*) 'Repeat more precisely to check final positions? (1 for yes, 0 for no)'
        read(*,*) choice
        check_positions = (choice == 1)
    end subroutine ask_settings

    !seed = 0 picks a different seed each time
    subroutine set_seed(value)
        integer, intent(in) :: value
        integer :: i, m, clock
        integer, allocatable :: s(:)
        real(dp) :: burn(20)
        call random_seed(size=m)
        allocate(s(m))
        clock = value
        if (value == 0) call system_clock(count=clock)
        s = [(ieor(clock, 37*(i-1)*7919), i=1,m)]
        call random_seed(put=s)
        !Early numbers from similar seeds can be alike
        call random_number(burn)
    end subroutine set_seed

    subroutine single_run()
        type(run_settings) :: tight
        type(run_result) :: rescheck
        type(nbody_system) :: check
        real(dp) :: el(6), angle, dist
        integer :: i
        finish(1) = start(1)
        write(*,'(A,A,A,I0,A,ES10.3,A)') ' Method ', trim(set%method), ', ', start(1)%n, ' bodies, ', years, ' years'
        call run_simulation(finish(1), set, res(1))
        if (len_trim(final_state) > 0) call write_system(finish(1), final_state, years*year)

        write(*,*) ''
        write(*,*) 'Final orbits about ', trim(start(1)%name(start(1)%central))
        write(*,'(A)') '  body               distance (AU)     a (AU)          e         inc (deg)'
        do i = 1,finish(1)%n
            if (i == finish(1)%central) cycle
            if (i > 20) then
                write(*,'(A)') '  ...'
                exit
            end if
            call orbital_elements(finish(1), i, el(1), el(2), el(3), el(4), el(5), el(6))
            write(*,'(2X,A,F14.6,F16.6,F13.6,F12.5)') finish(1)%name(i), &
                norm2(finish(1)%r(:,i) - finish(1)%r(:,finish(1)%central))/AU, el(1)/AU, el(2), el(3)/degree
        end do
        write(*,*) ''
        write(*,'(A,ES10.2,A,ES10.2)') ' Relative energy error, final:           ', res(1)%de_final, '   largest: ', res(1)%de_max
        write(*,'(A,ES10.2,A,ES10.2)') ' Relative angular momentum error, final: ', res(1)%dl_final, '   largest: ', res(1)%dl_max
        write(*,'(A,I0,A,I0,A,I0)') ' Steps ', res(1)%steps, ', redone ', res(1)%rejected, &
            ', acceleration evaluations ', res(1)%evals
        write(*,'(A,F0.3)') ' Time taken (s) ', res(1)%wall
        call warn(res(1))

        if (check_positions) then
            !Energy says little about where along its orbit a planet is, so
            !repeat the run more precisely and compare final positions
            tight = tightened(set)
            tight%prefix = ''
            tight%progress = .false.
            write(*,*) ''
            write(*,*) 'Repeating with tighter settings to check positions...'
            check = start(1)
            call run_simulation(check, tight, rescheck)
            write(*,'(A)') '  body               difference (deg)  difference (AU)'
            do i = 1,check%n
                if (i == check%central) cycle
                call position_difference(finish(1), check, i, angle, dist)
                write(*,'(2X,A,ES18.2,ES17.2)') check%name(i), angle, dist
            end do
            write(*,*) 'These estimate the error of the run above. Above about 90 degrees the'
            write(*,*) 'position along the orbit is not known at all.'
        end if
    end subroutine single_run

    !Many independent runs shared between processor cores
    subroutine many_runs()
        type(run_settings) :: one
        integer :: r, i, us, nthreads
        integer(i8) :: c0, c1, rate
        nthreads = 1
        !$ nthreads = omp_get_max_threads()
        write(*,'(1X,I0,A,A,A,I0,A)') runs, ' runs with ', trim(set%method), ' on ', nthreads, ' thread(s)'
        call system_clock(c0, rate)
        !$omp parallel do private(one) schedule(dynamic,1)
        do r = 1,runs
            one = set
            if (len_trim(set%prefix) > 0) write(one%prefix,'(A,"_",I4.4)') trim(set%prefix), r
            finish(r) = start(r)
            call run_simulation(finish(r), one, res(r))
        end do
        !$omp end parallel do
        call system_clock(c1)
        write(*,'(A,F0.3)') ' Time taken (s) ', real(c1 - c0, dp)/rate
        write(*,'(A,ES10.2)') ' Largest relative energy error in any run: ', maxval(res%de_max)
        do r = 1,runs
            if (res(r)%encounter) then
                write(*,'(A,I0,A)') ' Warning, run ', r, ':'
                call warn(res(r))
            end if
        end do
        if (len_trim(set%prefix) > 0) then
            open(newunit=us, file=trim(set%prefix)//'_summary.csv', status='replace', action='write')
            write(us,'(A)') 'run,body,a_min_au,a_max_au,e_min,e_max,energy_error'
            do r = 1,runs
                do i = 1,finish(r)%n
                    if (i == finish(r)%central) cycle
                    write(us,'(I0,",",A,5(",",ES16.8))') r, trim(finish(r)%name(i)), res(r)%amin(i)/AU, &
                        res(r)%amax(i)/AU, res(r)%emin(i), res(r)%emax(i), res(r)%de_max
                end do
            end do
            close(us)
        end if
    end subroutine many_runs

    subroutine warn(r)
        type(run_result), intent(in) :: r
        if (r%encounter) then
            write(*,*) 'Warning: two bodies came within 3 Hill radii of each other. Wisdom-Holman is'
            write(*,*) 'not reliable for close encounters: repeat with method = ''radau'''
        end if
    end subroutine warn

end program nbody
