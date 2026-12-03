module boys
! Boys function F_n(x) = integral_0^1 t^(2n) exp(-x t^2) dt, for n = 0..maxboys.
! Every routine returns F_0 .. F_n together, since the integral recursions
! need all orders up to the top one.
!
! Two regimes, with a boundary xasym(n) that depends on the top order n:
!
!  x < xasym(n): Taylor expansion about the nearest grid point
!       x_i = i*delta  (delta = 0.1, so |x - x_i| <= 0.05).
!     Because dF_n/dx = -F_(n+1), with d = x_i - x,
!       F_n(x) = sum_(k=0..korder) F_(n+k)(x_i) d^k / k!
!     The truncation error is below (0.05)^8/8! F_n ~ 1e-15 F_n for
!     korder = 7. Only the top order F_n is expanded; the lower orders
!     follow by downward recursion, which is numerically stable:
!       F_(m-1)(x) = [2x F_m(x) + exp(-x)] / (2m-1)
!
!  x >= xasym(n): asymptotic form, upward recursion without the exp term:
!       F_0(x) = sqrt(pi/x)/2,   F_m(x) = F_(m-1)(x) (m - 1/2) / x
!     This drops terms in exp(-x) whose relative weight grows with m; xasym(n)
!     is the point beyond which they are below 2e-15 relative for every
!     order up to n (32 for F_0, rising to 57 for F_9).
!
! Overall accuracy: ~2e-15 relative for all n <= 9 and all x (checked
! against 40-digit reference values). Cost per call (Apple M3, one core):
! 3-10 ns, from n = 0 to n = 9.
!
! Table: ftab(m, i) = F_m(x_i) for m = 0..maxboys+korder and x_i up to
! xasym(maxboys), 17 x 571 values (78 kB, small enough to stay in cache).
! It is built once by boys_init from the convergent series
!   F_m(x) = exp(-x) sum_(k>=0) (2x)^k / [(2m+1)(2m+3)...(2m+2k+1)]
! whose terms are all positive (no cancellation).
!
! maxboys = 9 covers derivatives of (dd|dd)-type integrals (L_total = 9).
use constants
implicit none
save

integer,  parameter :: maxboys = 9          ! Highest order F_n available
integer,  parameter :: korder  = 7          ! Order of the Taylor expansion
real(dp), parameter :: delta   = 0.1_dp     ! Grid spacing
real(dp), parameter :: rdelta  = 10._dp     ! 1/delta
! Start of the asymptotic regime for top order n = 0..maxboys
integer,  parameter :: xasym(0:maxboys) = (/ 32, 36, 40, 42, 45, 48, 50, 53, 55, 57 /)
integer,  parameter :: ngrid   = 570        ! Grid points 0..ngrid cover x < xasym(maxboys)

real(dp) :: ftab(0:maxboys+korder, 0:ngrid) ! F_m(x_i), x_i = i*delta
real(dp) :: rfac(0:korder)                  ! 1/k!
real(dp) :: rodd(maxboys)                   ! 1/(2m-1), downward recursion
real(dp) :: half(maxboys)                   ! m - 1/2,  asymptotic recursion
real(dp), parameter :: hsqrtpi = sqrt(PI) / 2._dp
logical  :: boys_ready = .false.

contains

subroutine boys_init()
! Builds ftab and the recursion factors. Safe to call more than once.
integer  :: i, m, k
real(dp) :: x, term, total

if (boys_ready) return

do i = 0, ngrid
   x = real(i, dp) * delta
   do m = 0, maxboys + korder
      term  = 1._dp / real(2*m + 1, dp)
      total = term
      k = 0
      do
         k = k + 1
         term  = term * 2._dp * x / real(2*m + 2*k + 1, dp)
         total = total + term
         if (term < 1.e-17_dp * total) exit
      end do
      ftab(m,i) = total * exp(-x)
   end do
end do

rfac(0) = 1._dp
do k = 1, korder
   rfac(k) = rfac(k-1) / real(k, dp)
end do
do m = 1, maxboys
   rodd(m) = 1._dp / real(2*m - 1, dp)
   half(m) = real(m, dp) - 0.5_dp
end do

boys_ready = .true.

end subroutine boys_init


pure function boys_taylor(n, x) result(fn)
! F_n(x) alone, from the Taylor expansion about the nearest grid point
! (x < xasym(n) is assumed). Horner form in d = x_i - x.
integer,  intent(in) :: n
real(dp), intent(in) :: x
real(dp) :: fn

integer  :: i, k
real(dp) :: d

i  = nint(x * rdelta)
d  = real(i, dp) * delta - x
fn = ftab(n+korder, i) * rfac(korder)
do k = korder-1, 0, -1
   fn = fn * d + ftab(n+k, i) * rfac(k)
end do

end function boys_taylor


pure subroutine boys_0(x, f0)
! F_0 only: no recursion, hence no exp(-x) needed.
real(dp), intent(in)  :: x
real(dp), intent(out) :: f0

if (x >= xasym(0)) then
   f0 = hsqrtpi / sqrt(x)
else
   f0 = boys_taylor(0, x)
end if

end subroutine boys_0


pure subroutine boys_1(x, fn)
! F_0 and F_1.
real(dp), intent(in)  :: x
real(dp), intent(out) :: fn(0:1)

if (x >= xasym(1)) then
   fn(0) = hsqrtpi / sqrt(x)
   fn(1) = fn(0) * 0.5_dp / x
else
   fn(1) = boys_taylor(1, x)
   fn(0) = 2._dp * x * fn(1) + exp(-x)
end if

end subroutine boys_1


pure subroutine boys_2(x, fn)
! F_0 through F_2.
real(dp), intent(in)  :: x
real(dp), intent(out) :: fn(0:2)

real(dp) :: ex

if (x >= xasym(2)) then
   fn(0) = hsqrtpi / sqrt(x)
   fn(1) = fn(0) * 0.5_dp / x
   fn(2) = fn(1) * 1.5_dp / x
else
   ex    = exp(-x)
   fn(2) = boys_taylor(2, x)
   fn(1) = (2._dp * x * fn(2) + ex) / 3._dp
   fn(0) =  2._dp * x * fn(1) + ex
end if

end subroutine boys_2


pure subroutine boys_n(n, x, fn)
! General routine: F_0 through F_n, for n <= maxboys.
integer,  intent(in)  :: n
real(dp), intent(in)  :: x
real(dp), intent(out) :: fn(0:n)

integer  :: m
real(dp) :: ex

if (x >= xasym(n)) then
   ! Asymptotic form, upward recursion
   fn(0) = hsqrtpi / sqrt(x)
   do m = 1, n
      fn(m) = fn(m-1) * half(m) / x
   end do
else
   ! Taylor expansion for F_n, downward recursion to F_0
   ex    = exp(-x)
   fn(n) = boys_taylor(n, x)
   do m = n, 1, -1
      fn(m-1) = (2._dp * x * fn(m) + ex) * rodd(m)
   end do
end if

end subroutine boys_n

end module boys
