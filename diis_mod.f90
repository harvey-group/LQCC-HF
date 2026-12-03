module diis_mod
! ---------------------------------------------------------------------------
! Pulay DIIS (direct inversion in the iterative subspace), shared by every
! SCF driver: direct RHF, in-core RHF (also with density fitting), in-core
! UHF, and the atomic UHF used to build the SAD guess.
!
! What is stored: the last ndiis Fock matrices F' and their error matrices e,
! both in the ORTHOGONAL basis:
!     F' = S^-1/2 F S^-1/2 ,     e = S^-1/2 (F P S - S P F) S^-1/2
! Slot 1 always holds the newest pair. For UHF (nspin = 2) the alpha and beta
! matrices are stored side by side; the error inner product is summed over
! both spins and both spins are extrapolated with the SAME coefficients.
!
! Extrapolation: find coefficients c_i minimising |sum_i c_i e_i|^2 subject to
! sum_i c_i = 1, i.e. solve the bordered linear system
!
!     |  B   -1 | | c      |   |  0 |
!     | -1    0 | | lambda | = | -1 |        B_ij = <e_i|e_j>
!
! and return F' = sum_i c_i F'_i. B is divided by its largest diagonal
! element first; this leaves c unchanged but keeps the numbers O(1) even
! though the error norms span many orders of magnitude during an SCF.
!
! When the fit misbehaves -- the linear system is singular, or a coefficient
! is larger than cmax in magnitude -- the OLDEST vector is dropped and the
! fit is repeated. Large, cancelling coefficients amplify the numerical noise
! carried by the stored Fock matrices (important in incremental direct SCF).
! The subspace is never emptied completely: emptying it turns the next few
! cycles into plain Roothaan steps, which converge only linearly.
! ---------------------------------------------------------------------------
use constants
implicit none
private
public :: diis_init, diis_add, diis_extrapolate, diis_free

integer(i4b), parameter, public :: ndiis      = 6        ! max. stored vectors
! The molecular drivers use DIIS from the first cycle. Only the atomic UHF of
! GENCONFIG (incore_uhartreefock_atom) still damps the density first and
! switches DIIS on once the error is small (its results fix the SAD
! densities stored in the basis files):
real(dp),     parameter, public :: diis_start = 0.25_dp  ! atomic UHF: DIIS once max|e| < this
real(dp),     parameter, public :: dampfac    = 0.35_dp  ! atomic UHF: density damping before DIIS
real(dp),     parameter         :: cmax       = 10._dp   ! largest coefficient accepted

integer(i4b) :: nbas, nsp, nstored
real(dp), allocatable :: fstore(:,:,:,:)   ! (nb, nb, nspin, ndiis)  Fock matrices F'
real(dp), allocatable :: estore(:,:,:,:)   ! (nb, nb, nspin, ndiis)  error matrices e
real(dp) :: bfull(ndiis,ndiis)             ! B_ij = <e_i|e_j> for the stored vectors

contains

subroutine diis_init(nb, nspin)
! Prepare an empty subspace for nb basis functions and nspin (1 or 2) spins.
integer(i4b), intent(in) :: nb, nspin

call diis_free()
nbas = nb ;  nsp = nspin ;  nstored = 0
allocate(fstore(nb,nb,nspin,ndiis), estore(nb,nb,nspin,ndiis))
fstore = 0._dp ;  estore = 0._dp ;  bfull = 0._dp

end subroutine diis_init


subroutine diis_free()
if (allocated(fstore)) deallocate(fstore)
if (allocated(estore)) deallocate(estore)
nstored = 0
end subroutine diis_free


subroutine diis_add(fprim, err)
! Store a new (F', e) pair in slot 1, shifting the older ones back by one
! slot; when the subspace is full the oldest pair falls off the end.
real(dp), intent(in) :: fprim(nbas,nbas,nsp), err(nbas,nbas,nsp)

integer(i4b) :: j, nlen
real(dp) :: ddot

do j = min(nstored, ndiis-1), 1, -1
   fstore(:,:,:,j+1) = fstore(:,:,:,j)
   estore(:,:,:,j+1) = estore(:,:,:,j)
end do
bfull(2:ndiis,2:ndiis) = bfull(1:ndiis-1,1:ndiis-1)

fstore(:,:,:,1) = fprim
estore(:,:,:,1) = err
nstored = min(nstored+1, ndiis)

! New first row/column of B. ddot over the whole contiguous nb*nb*nspin
! block gives the Frobenius inner product summed over both spins.
nlen = nbas*nbas*nsp
do j = 1, nstored
   bfull(1,j) = ddot(nlen, estore(:,:,:,1), 1, estore(:,:,:,j), 1)
   bfull(j,1) = bfull(1,j)
end do

end subroutine diis_add


subroutine diis_extrapolate(fprim, nused)
! Return in fprim the DIIS-extrapolated Fock matrix (orthogonal basis) and in
! nused the number of stored vectors that went into it. With fewer than two
! usable vectors, fprim is simply the newest stored Fock matrix (nused = 1).
real(dp),     intent(out) :: fprim(nbas,nbas,nsp)
integer(i4b), intent(out) :: nused

integer(i4b), parameter :: lwork = 64*(ndiis+1)
integer(i4b) :: n, j, info, ipiv(ndiis+1)
real(dp) :: amat(ndiis+1,ndiis+1), rhs(ndiis+1), work(lwork), bscale

n = nstored
do while (n >= 2)
   bscale = maxval( (/ (bfull(j,j), j = 1, n) /) )
   ! All stored errors exactly zero (e.g. a one-electron atom): nothing to
   ! extrapolate, and dividing by bscale would give 0/0.
   if (bscale <= tiny(1._dp)) then
      n = 1
      exit
   end if
   amat = 0._dp
   amat(1:n,1:n) = bfull(1:n,1:n) / bscale
   amat(n+1,1:n) = -1._dp ;  amat(1:n,n+1) = -1._dp ;  amat(n+1,n+1) = 0._dp
   rhs = 0._dp ;  rhs(n+1) = -1._dp
   call dsysv('U', n+1, 1, amat, ndiis+1, ipiv, rhs, ndiis+1, work, lwork, info)
   ! Only look at the coefficients if the solve succeeded (info = 0);
   ! after a failed solve rhs may hold Inf/NaN.
   if (info == 0) then
      if (maxval(abs(rhs(1:n))) <= cmax) exit
   end if
   n = n - 1          ! drop the oldest vector and fit again
end do

if (n < 2) then
   fprim = fstore(:,:,:,1)
   nused = 1
   nstored = min(nstored, 1)
   return
end if

! Vectors older than n made the fit ill-behaved: discard them for good.
nstored = n
fprim = 0._dp
do j = 1, n
   fprim = fprim + rhs(j) * fstore(:,:,:,j)
end do
nused = n

end subroutine diis_extrapolate

end module diis_mod
