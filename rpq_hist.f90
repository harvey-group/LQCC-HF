module rpq_hist
! DUMPRPQ Y: distance dependence of the shell quartets of the direct Fock build.
!
! After a converged direct RHF run, rpq_build makes ONE extra Fock build with
! the converged density D, using the benchmark copy fock_build_non_diag_bench
! with bench_stub and bench_skip_digest off (so it computes the same F as the
! production routine) and bench_rpq on. For every shell quartet (ab|cd) the
! distance used is R_PQ, between the MIDPOINTS of the two shell pairs,
!     P = (A+B)/2,  Q = (C+D)/2
! (not the exponent-weighted Gaussian product centre). In bins of R_PQ it collects:
!
!   for every COMPUTED quartet, log10 histograms of
!     (1) Q_ab Q_cd           the Schwarz bound
!     (2) Q_ab Q_cd max|D|    the density-weighted bound tested against tau
!                             (max|D| = maxdmval: largest Coulomb block, or 1/4 of
!                             the largest exchange block)
!     (3) max|(ab|cd)|        the largest integral actually in the block
!   the number of quartets SKIPPED by the density test (quartets after the
!     Schwarz exit of a ket loop are never visited, so they are not counted)
!   for every DIGESTED integral v = (ij|kl), its Coulomb and exchange parts of
!     the two-electron energy E2 = 1/2 tr(D G):
!       E_J = 4 D_ij D_kl v,    E_K = -(D_ik D_jl + D_il D_jk) v
!     (v halved for i = j and again for k = l, as in fold_integral_into_fock),
!     summed with their sign and in absolute value.
!
! Everything is collected twice: class 1 = all quartets, class 2 = "local"
! quartets, in which both shell pairs have |A-B| <= RLOCAL.
! Quartets of a shell pair with itself (fock_build_direct_diag; R_PQ = 0) are
! not binned: their part of E2 is written to the header as one number.
! Check: the binned E_J + E_K must add up to 1/2 tr(D G_nd) of the same build.
!
! Output: rpqfile (<output>.rpq), read by tests/bench/pairdump/plot_rpq.jl.
use constants ; use molprops ; use shell_details ; use shell_pairs
use stub_integrals, only: ik8
implicit none
private
public :: rpq_build, rpq_alloc_local, rpq_add_local, rpq_rejected, rpq_quartet, rpq_integral

real(dp), parameter :: RBIN   = 0.5_dp    ! width of an R_PQ bin (Angstrom)
real(dp), parameter :: RLOCAL = 3.0_dp    ! class 2: both pairs no longer than this (Angstrom)
integer,  parameter :: NDEC   = 10        ! log10 bins per decade
integer,  parameter :: LOGLO  = -24       ! histograms run from 10^LOGLO ...
integer,  parameter :: LOGHI  = 2         ! ... to 10^LOGHI
integer,  parameter :: NLOG   = (LOGHI - LOGLO) * NDEC   ! bin 1 also takes 0 and anything smaller,
                                                         ! bin NLOG anything larger
integer,  parameter :: NQUANT = 3         ! Q_ab Q_cd, Q_ab Q_cd max|D|, max|(ab|cd)|
integer,  parameter :: NENER  = 4         ! E_J, E_K, |E_J|, |E_K|
integer,  parameter :: NCLASS = 2         ! all, local

integer :: nrbin = 0                      ! number of R_PQ bins (last one open-ended)
real(dp), allocatable :: ao_xyz(:,:)      ! (3,nb): centre of every basis function (bohr)

! totals over threads
integer(ik8), allocatable :: tot_h(:,:,:,:)   ! (NLOG, nrbin, NQUANT, NCLASS)
integer(ik8), allocatable :: tot_n(:,:)       ! (nrbin, NCLASS): quartets skipped by the density test
real(dp),     allocatable :: tot_e(:,:,:)     ! (nrbin, NENER, NCLASS)

contains

! ---------------------------------------------------------------- helpers
! R_PQ bin of the quartet with centres xa, xb (bra) and xc, xd (ket), in bohr.
integer function rbin_of(xa, xb, xc, xd)
real(dp), intent(in) :: xa(3), xb(3), xc(3), xd(3)
real(dp) :: r
r = 0.5_dp * sqrt(sum(((xa + xb) - (xc + xd))**2)) * bohrtoang
rbin_of = int(r / RBIN) + 1
if (rbin_of > nrbin) rbin_of = nrbin
end function rbin_of

! True if both pairs of the quartet are no longer than RLOCAL.
logical function is_local(xa, xb, xc, xd)
real(dp), intent(in) :: xa(3), xb(3), xc(3), xd(3)
real(dp) :: rab, rcd
rab = sqrt(sum((xa - xb)**2)) * bohrtoang
rcd = sqrt(sum((xc - xd)**2)) * bohrtoang
is_local = (rab <= RLOCAL) .and. (rcd <= RLOCAL)
end function is_local

! log10 bin of a value: bin il holds [10^(LOGLO + (il-1)/NDEC), 10^(LOGLO + il/NDEC)).
integer function logbin(v)
real(dp), intent(in) :: v
if (.not. (v > 0._dp)) then
   logbin = 1
else
   logbin = floor((log10(v) - LOGLO) * NDEC) + 1
   if (logbin < 1) logbin = 1
   if (logbin > NLOG) logbin = NLOG
end if
end function logbin

! ---------------------------------------------------------------- per-thread arrays
! Called by every thread at the start of the parallel region of the bench build.
subroutine rpq_alloc_local(h, n, e)
integer(ik8), allocatable, intent(inout) :: h(:,:,:,:), n(:,:)
real(dp),     allocatable, intent(inout) :: e(:,:,:)
allocate(h(NLOG, nrbin, NQUANT, NCLASS), n(nrbin, NCLASS), e(nrbin, NENER, NCLASS))
h = 0_ik8
n = 0_ik8
e = 0._dp
end subroutine rpq_alloc_local

! Called by every thread inside the CRITICAL section at the end: adds its
! arrays to the totals and frees them.
subroutine rpq_add_local(h, n, e)
integer(ik8), allocatable, intent(inout) :: h(:,:,:,:), n(:,:)
real(dp),     allocatable, intent(inout) :: e(:,:,:)
tot_h = tot_h + h
tot_n = tot_n + n
tot_e = tot_e + e
deallocate(h, n, e)
end subroutine rpq_add_local

! ---------------------------------------------------------------- the three hooks
! Quartet of shell pairs ab, cd (indices into shprs) skipped by the density test.
subroutine rpq_rejected(ab, cd, n)
integer, intent(in) :: ab, cd
integer(ik8), intent(inout) :: n(:,:)
real(dp) :: xa(3), xb(3), xc(3), xd(3)
integer :: ir
xa = shells(shprs(ab)%sh1)%xsh ;  xb = shells(shprs(ab)%sh2)%xsh
xc = shells(shprs(cd)%sh1)%xsh ;  xd = shells(shprs(cd)%sh2)%xsh
ir = rbin_of(xa, xb, xc, xd)
n(ir, 1) = n(ir, 1) + 1
if (is_local(xa, xb, xc, xd)) then
   n(ir, 2) = n(ir, 2) + 1
end if
end subroutine rpq_rejected

! Computed quartet: dmax = maxdmval of the screening test, blkmax = max|(ab|cd)|.
subroutine rpq_quartet(ab, cd, dmax, blkmax, h)
integer, intent(in) :: ab, cd
real(dp), intent(in) :: dmax, blkmax
integer(ik8), intent(inout) :: h(:,:,:,:)
real(dp) :: xa(3), xb(3), xc(3), xd(3), qq
integer :: ir, ic, nc
xa = shells(shprs(ab)%sh1)%xsh ;  xb = shells(shprs(ab)%sh2)%xsh
xc = shells(shprs(cd)%sh1)%xsh ;  xd = shells(shprs(cd)%sh2)%xsh
ir = rbin_of(xa, xb, xc, xd)
qq = shprs(ab)%schw * shprs(cd)%schw
nc = 1
if (is_local(xa, xb, xc, xd)) nc = 2
do ic = 1, nc
   h(logbin(qq),          ir, 1, ic) = h(logbin(qq),          ir, 1, ic) + 1
   h(logbin(qq * dmax),   ir, 2, ic) = h(logbin(qq * dmax),   ir, 2, ic) + 1
   h(logbin(blkmax),      ir, 3, ic) = h(logbin(blkmax),      ir, 3, ic) + 1
end do
end subroutine rpq_quartet

! Digested integral val = (i1 j1|k1 l1), basis-function indices, density p1.
! The halving matches fold_integral_into_fock, so each call stands for all
! eight permutations of the integral.
subroutine rpq_integral(i1, j1, k1, l1, p1, val, e)
integer, intent(in) :: i1, j1, k1, l1
real(dp), intent(in) :: p1(:,:), val
real(dp), intent(inout) :: e(:,:,:)
real(dp) :: v, ej, ek
integer :: ir, ic, nc
v = val
if (i1 == j1) v = .5_dp * v
if (k1 == l1) v = .5_dp * v
ej = 4._dp * p1(i1,j1) * p1(k1,l1) * v
ek = -(p1(i1,k1) * p1(j1,l1) + p1(i1,l1) * p1(j1,k1)) * v
ir = rbin_of(ao_xyz(:,i1), ao_xyz(:,j1), ao_xyz(:,k1), ao_xyz(:,l1))
nc = 1
if (is_local(ao_xyz(:,i1), ao_xyz(:,j1), ao_xyz(:,k1), ao_xyz(:,l1))) nc = 2
do ic = 1, nc
   e(ir, 1, ic) = e(ir, 1, ic) + ej
   e(ir, 2, ic) = e(ir, 2, ic) + ek
   e(ir, 3, ic) = e(ir, 3, ic) + abs(ej)
   e(ir, 4, ic) = e(ir, 4, ic) + abs(ek)
end do
end subroutine rpq_integral

! ---------------------------------------------------------------- driver
subroutine rpq_build(p)
real(dp), intent(in) :: p(nb,nb)
integer, parameter :: nfunc(4) = (/ 1, 3, 5, 4 /)   ! functions per shell, SHTYP_S/P/D/L
real(dp), allocatable :: gnd(:,:), gd(:,:)
real(dp) :: rmax, e_nd, e_d, e_bins
integer :: sh, i, ia, ja, ir, iq, ic, il, iu

! centre of every basis function
allocate(ao_xyz(3, nb))
do sh = 1, nsh
   do i = 0, nfunc(shells(sh)%shtyp) - 1
      ao_xyz(:, shells(sh)%aosh + i) = shells(sh)%xsh
   end do
end do
! enough R_PQ bins for the largest interatomic distance
rmax = 0._dp
do ia = 1, natom
   do ja = 1, ia - 1
      rmax = max(rmax, sqrt(sum((atcoords(ia,:) - atcoords(ja,:))**2)) * bohrtoang)
   end do
end do
nrbin = int(rmax / RBIN) + 2

allocate(tot_h(NLOG, nrbin, NQUANT, NCLASS), tot_n(nrbin, NCLASS), tot_e(nrbin, NENER, NCLASS))
tot_h = 0_ik8
tot_n = 0_ik8
tot_e = 0._dp

! the binned build: off-diagonal quartets only, G_nd from zero
allocate(gnd(nb,nb), gd(nb,nb))
gnd = 0._dp
gd  = 0._dp
bench_stub = .false.
bench_skip_digest = .false.
bench_schwarz_only = .false.
bench_rpq = .true.
call fock_build_non_diag_bench(gnd, p, intthresh)
bench_rpq = .false.
! the quartets of a shell pair with itself, not binned
call fock_build_direct_diag(gd, p, intthresh)

e_nd = 0.5_dp * sum(p * gnd)
e_d  = 0.5_dp * sum(p * gd)
e_bins = sum(tot_e(:, 1, 1)) + sum(tot_e(:, 2, 1))

open(newunit=iu, file=rpqfile, status='replace')
write(iu,'(A)') "# LQCC R_PQ histogram (DUMPRPQ Y): shell quartets of one direct Fock build at the converged D"
write(iu,'(A)') "# R_PQ = distance between the midpoints of the two shell pairs (Angstrom); see rpq_hist.f90"
write(iu,'(A,ES12.4,A,F6.3,A,F6.3,A,I3,A,I4,A,I4,A,I4)') "# tau (INTTHRESH) = ", intthresh, &
      "   RBIN = ", RBIN, "   RLOCAL = ", RLOCAL, "   NDEC = ", NDEC, "   LOGLO = ", LOGLO, &
      "   NLOG = ", NLOG, "   NRBIN = ", nrbin
write(iu,'(A,F22.12)') "# E2 of the binned quartets, 1/2 tr(D G_nd) = ", e_nd
write(iu,'(A,F22.12)') "# sum over bins of E_J + E_K               = ", e_bins
write(iu,'(A,F22.12)') "# E2 of the shell pairs with themselves     = ", e_d
write(iu,'(A)') "# E rows: ibin R_lo R_hi, then for class 1 (all) and class 2 (local):"
write(iu,'(A)') "#         E_J E_K |E_J| |E_K| n_skipped"
do ir = 1, nrbin
   write(iu,'(A,I5,2F8.2,2(4ES20.11,I14))') "E", ir, (ir-1)*RBIN, ir*RBIN, &
         (tot_e(ir,1,ic), tot_e(ir,2,ic), tot_e(ir,3,ic), tot_e(ir,4,ic), tot_n(ir,ic), ic = 1, NCLASS)
end do
write(iu,'(A)') "# H rows (non-zero counts only): iquant iclass ibin ilog count;"
write(iu,'(A)') "#   iquant 1 = Q_ab Q_cd, 2 = Q_ab Q_cd max|D|, 3 = max|(ab|cd)|;"
write(iu,'(A)') "#   ilog bin holds [10^(LOGLO+(ilog-1)/NDEC), 10^(LOGLO+ilog/NDEC)), bin 1 also everything below"
do iq = 1, NQUANT
   do ic = 1, NCLASS
      do ir = 1, nrbin
         do il = 1, NLOG
            if (tot_h(il,ir,iq,ic) > 0) then
               write(iu,'(A,2I3,I6,I5,I16)') "H", iq, ic, ir, il, tot_h(il,ir,iq,ic)
            end if
         end do
      end do
   end do
end do
close(iu)

write(9,'(A,A)')       " DUMPRPQ: R_PQ histograms written to ", trim(rpqfile)
write(9,'(A,I16)')     " DUMPRPQ: quartets computed       ", sum(tot_h(:,:,1,1))
write(9,'(A,I16)')     " DUMPRPQ: quartets skipped (D)    ", sum(tot_n(:,1))
write(9,'(A,F22.12)')  " DUMPRPQ: 1/2 tr(D G_nd)          ", e_nd
write(9,'(A,F22.12,A,ES10.2,A)') " DUMPRPQ: sum of binned E_J + E_K ", e_bins, &
      "   (difference ", e_bins - e_nd, ")"
write(9,'(A,F22.12)')  " DUMPRPQ: E2 of self-pair quartets", e_d

deallocate(gnd, gd, ao_xyz, tot_h, tot_n, tot_e)
end subroutine rpq_build

end module rpq_hist
