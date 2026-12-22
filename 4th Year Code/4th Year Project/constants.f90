!Physical constants and unit conversions (SI), all in double precision
module constants
    implicit none
    integer, parameter :: dp = kind(1.d0)
    integer, parameter :: i8 = selected_int_kind(18)
    real(dp), parameter :: pi = 3.141592653589793238462643_dp
    real(dp), parameter :: twopi = 2*pi
    real(dp), parameter :: degree = pi/180
    real(dp), parameter :: G = 6.67408e-11_dp
    real(dp), parameter :: AU = 1.495978707e11_dp
    real(dp), parameter :: day = 86400._dp
    real(dp), parameter :: year = 365.25_dp*day
    real(dp), parameter :: clight = 299792458._dp
    !G * (mass of the Sun) is known to ~10 figures, G alone only to ~5, so
    !masses read in solar masses are turned into G*M with this value
    real(dp), parameter :: GMsun = 1.32712440041e20_dp

contains

    !Stop with a message, and a status that tells scripts the run failed
    subroutine fail(message)
        character(len=*), intent(in) :: message
        write(*,*) 'Error: ', message
        stop 1
    end subroutine fail

end module constants
