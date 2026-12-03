module timing_mod
! Provides wall-clock timing routines with explicit interfaces.
! Use this module in any file that calls time_checker or time_diff_omp.
implicit none

contains

subroutine time_checker(ff, titstring, elapsed)
! Wall-clock timer using system_clock. Writes to unit 9.
!   ff =  0 : initialise (call once at program start)
!   ff = -1 : print time since last call; optional elapsed returns dt in seconds
!   ff =  1 : print total time since initialisation; optional elapsed returns total
use constants
implicit none

integer,          intent(in)            :: ff
character(len=*), intent(in)            :: titstring
real(dp),         intent(out), optional :: elapsed

integer  :: tmin, count_val, count_rate, count_max
real(dp), save :: t0, tnow, tprec
real(dp) :: tsec, dt

if (ff == 0) then
   call system_clock(count_val, count_rate, count_max)
   tnow = real(count_val, dp) / real(count_rate, dp)
   t0   = tnow

else if (ff == 1) then
   call system_clock(count_val, count_rate, count_max)
   tnow = real(count_val, dp) / real(count_rate, dp)
   dt   = tnow - t0
   tmin = int(dt / 60._dp)
   tsec = dt - 60._dp * real(tmin, dp)
   write(9, '(A,I3,A,F7.3,A)') titstring, tmin, " min ", tsec, " sec"
   flush(9)
   if (present(elapsed)) elapsed = dt

else   ! ff == -1: interval since last call
   tprec = tnow
   call system_clock(count_val, count_rate, count_max)
   tnow  = real(count_val, dp) / real(count_rate, dp)
   dt    = tnow - tprec
   tmin  = int(dt / 60._dp)
   tsec  = dt - 60._dp * real(tmin, dp)
   write(9, '(A,I3,A,F7.3,A)') titstring, tmin, " min ", tsec, " sec"
   flush(9)
   if (present(elapsed)) elapsed = dt

end if

end subroutine time_checker


subroutine time_diff_omp(ff, titstring)
! Wall-clock timer using omp_get_wtime. Writes interval and total to unit 9.
! Intended for timing within or around the parallel Fock build.
!   ff =  0 : initialise
!   ff =  1 : print interval and total since initialisation
use constants
use omp_lib
implicit none

integer,          intent(in) :: ff
character(len=*), intent(in) :: titstring

real(dp), save :: t0, tnow, tprec
real(dp)       :: cyctime, tottime

if (ff == 0) then
   t0   = omp_get_wtime()
   tnow = t0

else   ! ff == 1
   tprec   = tnow
   tnow    = omp_get_wtime()
   cyctime = tnow - tprec
   tottime = tnow - t0
   write(9, '(A,2F10.3)') titstring, cyctime, tottime
   flush(9)

end if

end subroutine time_diff_omp

end module timing_mod
