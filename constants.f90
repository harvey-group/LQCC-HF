module constants
! Kind parameters and constants used throughout LQCC.
implicit none
save

! Kind parameters
integer, parameter :: dp  = kind(1.0d0)            ! double-precision real
integer, parameter :: i4b = selected_int_kind(9)   ! integers up to about 2e9
integer, parameter :: i8b = selected_int_kind(12)  ! 64-bit integers (packed integral indices, counts)
integer, parameter :: lgt = kind(.true.)           ! default logical

! Mathematical constants
real(dp), parameter :: pi      = 3.141592653589793238462643383279502884197_dp
real(dp), parameter :: twopi   = 2._dp * pi
real(dp), parameter :: fourpi  = 4._dp * pi
real(dp), parameter :: pi32    = sqrt(pi**3)                    ! pi^(3/2)
real(dp), parameter :: rt2pi54 = sqrt(2._dp * pi**2 * sqrt(pi)) ! sqrt(2) pi^(5/4)

! Length conversion (CODATA 2018 value of the bohr radius)
real(dp), parameter :: bohrtoang = 0.529177210903_dp  ! 1 bohr in angstrom
real(dp), parameter :: bohr      = 1._dp / bohrtoang  ! 1 angstrom in bohr

end module constants
