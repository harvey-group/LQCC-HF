subroutine buildindices()
use constants
use molprops
implicit none

! Builds the integer index arrays used throughout the integral routines:
!
!   indexps(3, i)  : the (l,m,n) Cartesian exponent triple for 1D index i
!   minus1(3, i)   : for each direction j=1,2,3, the 1D index obtained by
!                    decrementing the j-th exponent of i by 1 (0 if impossible)
!   plus1(3, i)    : for each direction j=1,2,3, the 1D index obtained by
!                    incrementing the j-th exponent of i by 1
!   minus1s(3, i)  : smaller version of minus1, covering indices up to 35
!                    (sufficient for all (pp|pp) intermediates)
!   min1b(2, i)    : a single preferred decrement route for index i:
!                    min1b(1,i) = direction, min1b(2,i) = resulting index
!   ind2(i,j)      : composite pair index for basis functions i >= j
!   ioff(i)        : offset for triangular storage
!   revind2(2,ij)  : reverse map from pair index ij to (i,j)
!
! The ordering of Cartesian functions follows the standard (l+m+n = L,
! x-exponent outermost) convention, matching lstartend in molprops.
! All arrays are sized by labcdmax = 9 (see molprops).

integer :: i, j, l, m, n, cter, ll, lm1, mm1, nm1, ij, kl, jj, im1
integer :: facind(0:labcdmax, 0:labcdmax, 0:labcdmax)

! ------------------------------------------------------------------
! Composite pair indices
! ------------------------------------------------------------------

allocate(ioff(nb2))
ioff(1) = 0
do i = 2, nb2
   ioff(i) = ioff(i-1) + i - 1
end do

allocate(ind2(nb, nb))
do i = 1, nb
   do j = 1, i
      ind2(i,j) = ioff(i) + j
      ind2(j,i) = ind2(i,j)
   end do
end do

allocate(revind2(2, nb2))
ij = 1
kl = 1
do i = 1, nb*(nb+1)/2
   revind2(:,i) = (/ ij, i - ioff(ij) /)
   kl = kl + 1
   if (kl .gt. ij) then
      kl = 1
      ij = ij + 1
   end if
end do

! ------------------------------------------------------------------
! Build facind: maps (l,m,n) triple to its 1D index
! Build indexps: the inverse map
! ------------------------------------------------------------------

cter = 1
indexps(:,1) = (/ 0, 0, 0 /)
facind(0,0,0) = 1

do ll = 1, labcdmax
   do i = 0, ll
      l = ll - i
      do n = 0, i
         m = i - n
         cter = cter + 1
         facind(l,m,n) = cter
         indexps(:,cter) = (/ l, m, n /)
      end do
   end do
end do

! ------------------------------------------------------------------
! Build plus1 and minus1 from facind
! ------------------------------------------------------------------

plus1(:,0)  = 0
minus1(:,0) = 0

do i = 1, cter
   l = indexps(1,i)
   m = indexps(2,i)
   n = indexps(3,i)

   if (i .le. plu1max) then
      plus1(1,i) = facind(l+1, m,   n  )
      plus1(2,i) = facind(l,   m+1, n  )
      plus1(3,i) = facind(l,   m,   n+1)
   end if

   lm1 = l - 1
   if (lm1 .lt. 0) then
      minus1(1,i) = 0
   else
      minus1(1,i) = facind(lm1, m, n)
   end if

   mm1 = m - 1
   if (mm1 .lt. 0) then
      minus1(2,i) = 0
   else
      minus1(2,i) = facind(l, mm1, n)
   end if

   nm1 = n - 1
   if (nm1 .lt. 0) then
      minus1(3,i) = 0
   else
      minus1(3,i) = facind(l, m, nm1)
   end if
end do

! Compact version covering indices up to 35 (all (pp|pp) intermediates)
minus1s = minus1(:, 0:35)

! ------------------------------------------------------------------
! Build min1b: a single preferred decrement route per index
! ------------------------------------------------------------------

min1b = 0
outer: do i = 2, min1max
   do jj = 1, 3
      im1 = minus1(jj, i)
      if (im1 .ne. 0) then
         min1b(1,i) = jj
         min1b(2,i) = im1
         cycle outer
      end if
   end do
end do outer

! ------------------------------------------------------------------
! Optional diagnostic output
! ------------------------------------------------------------------

if (prtlevl .ge. 5) then
   open(unit=12, file="Summary_of_indices.txt")
   write(12,*) "Summary of indices used for +1/-1 angular momentum steps"
   write(12,*) "Functions (l,m,n) and their 1D index:"
   do i = 1, cter
      l = indexps(1,i)
      m = indexps(2,i)
      n = indexps(3,i)
      write(12,'("(",I2,",",I2,",",I2,")",I4)') l, m, n, facind(l,m,n)
   end do
   write(12,*)
   write(12,*) "Minus1 and Plus1 correspondences:"
   do i = 1, cter
      if (i .le. plu1max) then
         write(12,'(I5," (",I2,",",I2,",",I2,")",X,3I4,4X,3I4)') &
               i, indexps(:,i), minus1(:,i), plus1(:,i)
      else
         write(12,'(I5," (",I2,",",I2,",",I2,")",X,3I4)') &
               i, indexps(:,i), minus1(:,i)
      end if
   end do
   write(12,*)
   write(12,*) "Min1b routes (preferred decrement direction and target):"
   do i = 1, min1max
      write(12,'(I5," (",I2,",",I2,",",I2,")",X,I2,I5," (",I2,",",I2,",",I2,")")') &
            i, indexps(:,i), min1b(1,i), min1b(2,i), indexps(:,min1b(2,i))
   end do
   close(12)
end if

end subroutine buildindices


subroutine buildharmon()
! Builds the Cartesian -> real spherical harmonic transformation matrices:
!    matharmon(:,:,l), l = 0..lharm   (lharm = 4: up to g, for the
!                                      density-fitting auxiliary basis)
!    matharmond(6,5)                  (the d block, l = 2, as used by the
!                                      orbital-basis integral routines)
! matharmon(ic,is,l) is the coefficient of Cartesian component ic of a shell
! of angular momentum l in its spherical function is. The coefficients are
! computed by real_harmonic_coefficients (Schlegel & Frisch, IJQC 54, 83
! (1995)) and refer to Cartesian components that all share the normalisation
! constant N_l of subroutine normalize; with that constant the spherical
! functions are normalised.
!
! Cartesian components are in the order of indexps, e.g. for d:
!    1=xx, 2=xy, 3=xz, 4=yy, 5=yz, 6=zz
! Spherical functions are in the order m = 0, +1, -1, +2, -2, ..., where for
! these REAL harmonics m is only a label (they are not eigenfunctions of L_z):
! +|m| is the cos(|m| phi) combination of the complex pair Y_l,+-|m|, -|m| the
! sin(|m| phi) one. E.g. for d (orbital and auxiliary basis alike):
!    1=z2, 2=xz, 3=yz, 4=x2-y2, 5=xy
! and for f:
!    1=z3, 2=xz2, 3=yz2, 4=z(x2-y2), 5=xyz, 6=x(x2-3y2), 7=y(3x2-y2)
! This is also the order of the Molden format's [5D] and [7F] functions.
! For l = 1 the spherical functions are x, y, z themselves (in that order).
use constants
use molprops
implicit none

integer  :: l
real(dp) :: c((lharm+1)*(lharm+2)/2, 2*lharm+1)

matharmon = 0._dp
matharmon(1,1,0) = 1._dp                       ! s
matharmon(1,1,1) = 1._dp                       ! p: x, y, z unchanged
matharmon(2,2,1) = 1._dp
matharmon(3,3,1) = 1._dp
do l = 2, lharm
   call real_harmonic_coefficients(l, c)
   matharmon(1:(l+1)*(l+2)/2, 1:2*l+1, l) = c(1:(l+1)*(l+2)/2, 1:2*l+1)
end do

! d shells of the orbital basis: the same order, m = 0, +1, -1, +2, -2
matharmond = matharmon(1:6,1:5,2)              ! z2, xz, yz, x2-y2, xy

call check_harmonics()

end subroutine buildharmon


subroutine real_harmonic_coefficients(l, c)
! Coefficients c(ic, is) of the real solid harmonics of angular momentum l
! in terms of the Cartesian components x^lx y^ly z^lz (lx+ly+lz = l, in the
! order of indexps) of a shell, all with one common normalisation constant
! (see normalize). Columns is = 1, 2, 3, 4, 5, ... are m = 0, +1, -1, +2, -2, ...
!
! First the complex harmonics Y_lm (eq. 15 of Schlegel & Frisch):
!    Y_lm = sum_{lx,ly,lz} t1 * t2 * t3 * t4 * x^lx y^ly z^lz  (normalised
!           Cartesians), where t4 may be imaginary (flag imag),
! then the real combinations
!    S_l0 = Y_l0,  S_l+m = (Y_l-m + Y_lm)/sqrt(2),  S_l-m = (Y_lm - Y_l-m)/sqrt(2),
! and finally each coefficient is divided by sqrt((2lx-1)!!(2ly-1)!!(2lz-1)!!)
! to pass from normalised Cartesians to the common-constant ones.
use constants
use molprops, only: lharm
implicit none

integer,  intent(in)  :: l
real(dp), intent(out) :: c((lharm+1)*(lharm+2)/2, 2*lharm+1)

integer  :: lx, ly, lz, m, am, ic, i, j, k, t4exp, t4, sgn
logical  :: imag
real(dp) :: t1, t2, t3, cplx((l+1)*(l+2)/2, -l:l), cr

c = 0._dp
do m = -l, l
   am = abs(m)
   ic = 0
   do lx = l, 0, -1                    ! same order as indexps
      do ly = l - lx, 0, -1
         lz = l - lx - ly
         ic = ic + 1
         cplx(ic,m) = 0._dp
         j = lx + ly - am
         if (mod(j,2) /= 0) cycle
         j = j / 2
         t1 = sqrt(fact(2*lx) / fact(lx) * fact(2*ly) / fact(ly) * fact(2*lz) / fact(lz) &
                   / (fact(2*l) / fact(l)) / (fact(l+am) / fact(l-am)))
         t2 = 1._dp / (2._dp**l * fact(l))
         t3 = 0._dp
         do i = 0, (l - am) / 2
            t3 = t3 + binom(l,i) * binom(i,j) * (-1)**i * fact(2*l-2*i) / fact(l-am-2*i)
         end do
         t4exp = am - lx
         imag = (mod(t4exp,2) /= 0)    ! odd: the coefficient is imaginary
         t4 = 0
         do k = 0, j
            if (.not. imag) then
               sgn = (-1)**(abs(t4exp + 2*k) / 2)
            else if (m >= 0) then
               sgn = (-1)**(abs(t4exp + 2*k - 1) / 2)
            else
               sgn = (-1)**(abs(t4exp + 2*k + 1) / 2)
            end if
            t4 = t4 + nint(binom(j,k) * binom(am,lx-2*k)) * sgn
         end do
         cplx(ic,m) = t1 * t2 * t3 * real(t4,dp)
      end do
   end do
end do

! Real combinations, then the change to common-constant Cartesians
ic = 0
do lx = l, 0, -1
   do ly = l - lx, 0, -1
      lz = l - lx - ly
      ic = ic + 1
      cr = 1._dp / sqrt(dfact(2*lx-1) * dfact(2*ly-1) * dfact(2*lz-1))
      c(ic,1) = cr * cplx(ic,0)
      do m = 1, l
         c(ic,2*m)   = cr * (cplx(ic,-m) + cplx(ic,m)) / sqrt(2._dp)
         c(ic,2*m+1) = cr * (cplx(ic,m) - cplx(ic,-m)) / sqrt(2._dp)
      end do
   end do
end do

contains

pure real(dp) function fact(n)           ! n!, as a real
integer, intent(in) :: n
integer :: q
fact = 1._dp
do q = 2, n
   fact = fact * q
end do
end function fact

pure real(dp) function dfact(n)          ! n!! for odd n >= -1, as a real
integer, intent(in) :: n
integer :: q
dfact = 1._dp
do q = n, 2, -2
   dfact = dfact * q
end do
end function dfact

pure real(dp) function binom(n, k)       ! binomial coefficient, 0 outside 0 <= k <= n
integer, intent(in) :: n, k
binom = 0._dp
if (k < 0 .or. k > n) return
binom = fact(n) / (fact(k) * fact(n-k))
end function binom

end subroutine real_harmonic_coefficients


subroutine check_harmonics()
! Checks matharmon: with the common normalisation constant the overlap of
! two Cartesian components x^a y^b z^c and x^a' y^b' z^c' of one primitive
! is (a+a'-1)!! (b+b'-1)!! (c+c'-1)!! (zero if any sum is odd), so
! matharmon(:,:,l)^T S matharmon(:,:,l) must be the unit matrix: spherical
! functions orthonormal and free of lower-l (r^2 times ...) admixtures.
use constants
use molprops
implicit none

integer  :: l, nc, ns, p, q, e(3, (lharm+1)*(lharm+2)/2), lx, ly, k
real(dp) :: s((lharm+1)*(lharm+2)/2, (lharm+1)*(lharm+2)/2), g(2*lharm+1, 2*lharm+1)
real(dp) :: dev, one

do l = 0, lharm
   nc = (l+1)*(l+2)/2 ; ns = 2*l+1
   p = 0
   do lx = l, 0, -1
      do ly = l - lx, 0, -1
         p = p + 1 ; e(:,p) = (/ lx, ly, l-lx-ly /)
      end do
   end do
   do p = 1, nc
      do q = 1, nc
         s(p,q) = 1._dp
         do k = 1, 3
            if (mod(e(k,p)+e(k,q), 2) /= 0) then
               s(p,q) = 0._dp
            else
               s(p,q) = s(p,q) * dfact_odd(e(k,p)+e(k,q)-1)
            end if
         end do
      end do
   end do
   g(1:ns,1:ns) = matmul(transpose(matharmon(1:nc,1:ns,l)), matmul(s(1:nc,1:nc), matharmon(1:nc,1:ns,l)))
   dev = 0._dp
   do p = 1, ns
      do q = 1, ns
         one = 0._dp ; if (p == q) one = 1._dp
         dev = max(dev, abs(g(p,q) - one))
      end do
   end do
   if (dev > 1.e-12_dp) then
      write(*,'(A,I2,A,ES10.2)') " ERROR: spherical harmonics for l =", l, " not orthonormal:", dev
      stop "check_harmonics failed"
   end if
end do

contains

pure real(dp) function dfact_odd(n)      ! n!! for odd n >= -1
integer, intent(in) :: n
integer :: q
dfact_odd = 1._dp
do q = n, 2, -2
   dfact_odd = dfact_odd * q
end do
end function dfact_odd

end subroutine check_harmonics
