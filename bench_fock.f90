subroutine bench_fock(p, fscf, hcore, ntier, dtier, dtier_cycle, dtier_max, dtier_thr)
! ---------------------------------------------------------------------------
! Post-convergence benchmark of the direct Fock build (input: BENCHMARK Y).
!
! TABLE A. The full Fock matrix is rebuilt from the converged density p,
! benchrepeat times for each variant, always from scratch (no incremental
! build), so every variant sees exactly the same input. Reported per
! variant: minimum and median wall time, the energy E = 1/2 Tr P(H+F) + E_nuc,
! its difference from the converged SCF energy, and max|F - F_SCF|.
!
!   R0  production screening: Schwarz x density bound < intthresh
!   R1  Schwarz-only screening: every density bound set to 1, so the
!       density-weighted test reduces to the plain Schwarz test
!   R2  no shell-quartet screening: threshold 0, every quartet of the
!       (pair-screened) shell-pair list is computed
!   R0b as R0, but through the generated benchmark copy
!       fock_build_non_diag_bench with all its switches off: must give the
!       same F as R0; the time difference is the cost of the switches
!   R3  benchmark copy with stub kernels (module stub_integrals): the
!       integrals cost R0b - R3. E and F are then not meaningful.
!   R4  benchmark copy, real kernels, blocks NOT added into F (digestion
!       skipped; each block's sum goes into bench_checksum so the kernel
!       calls cannot be optimised away): digestion costs R0b - R4
!   R5  benchmark copy, stub kernels and no digestion: what is left is the
!       loop structure, screening tests, dispatch and the stub itself
!   So, per full Fock build:  integrals ~ R0b - R3,  digestion ~ R0b - R4,
!   and R5 is the floor. For R4 and R5 the checksum per rebuild is printed
!   in place of E: R4's is a sum of real integrals and should not change
!   from run to run beyond rounding.
!
! PAIR-LEVEL SCREENING. Before any Fock build, shell pairs with
! Q_ab * Q_max < intthresh and primitive pairs below PRIMTHRESH are dropped. The
! counts of all vs kept shell pairs, primitive pairs and shell quartets are
! printed first: table B only sees quartets of the kept pairs.
!
! TABLE B. Shell-quartet counts per Fock build, from the counters in the
! benchmark copy (real kernels): for the full density with each screening
! mode, and for each incremental density dD (below). Columns: quartets never
! visited (the Schwarz test ended the ket loop before them), rejected because
! of the density bound, computed, computed but below intthresh (not digested),
! digested, and prim/quartet = average nzz(ab)*nzz(cd) (primitive quartets)
! per computed quartet, a measure of the integral work per quartet.
!
! TABLE C. The same Fock builds from the incremental densities dD = P - P_repr
! that the SCF actually used, captured by direct_hartreefock the first time
! max|dD| fell below 1e-2, 1e-4 and 1e-6 (dtier). In the SCF these give the
! two-electron part of an incremental build; density screening removes far
! more quartets than with the full density, which is the realistic
! situation for most SCF cycles. Variants R0, R0b, R3, R4, R5 (R1 and R2
! ignore the density, so they cost the same as in table A). Minimum times,
! and max|F(R0) - F(R0b)| as a check.
!
! In all variants the shell-pair list and the cutoff below which computed
! integrals are not added into F (intthresh) are unchanged. The diagonal
! (xy|xy) contributions (fock_build_direct_diag) are the same in all
! variants: they come from the stored diagonal-pass integrals.
! ---------------------------------------------------------------------------
use constants ; use molprops ; use omp_lib ; use stub_integrals
use shell_pairs, only: nshellpairs, nprimpairs
use shell_details, only: nsh, shells
implicit none

real(dp), intent(in) :: p(nb,nb), fscf(nb,nb), hcore(nb,nb)
integer(i4b), intent(in) :: ntier, dtier_cycle(ntier)
real(dp), intent(in) :: dtier(nb,nb,ntier), dtier_max(ntier), dtier_thr(ntier)

! The variants. Columns: Schwarz-only screening (R1), no quartet screening
! (R2), use the benchmark copy of the Fock build, stub kernels, skip the
! digestion of blocks into F.
integer(i4b), parameter :: nvar = 7
character(len=34), parameter :: label(nvar) = (/ &
   "R0  production (Schwarz x density)", &
   "R1  Schwarz-only screening        ", &
   "R2  no quartet screening          ", &
   "R0b benchmark copy, switches off  ", &
   "R3  benchmark copy, stub kernels  ", &
   "R4  real kernels, no digestion    ", &
   "R5  stub kernels, no digestion    " /)
!                                                    R0       R1       R2       R0b      R3       R4       R5
logical(lgt), parameter :: v_schwarz_only(nvar) = (/ .false., .true.,  .false., .false., .false., .false., .false. /)
logical(lgt), parameter :: v_no_screen(nvar)    = (/ .false., .false., .true.,  .false., .false., .false., .false. /)
logical(lgt), parameter :: v_bench_copy(nvar)   = (/ .false., .false., .false., .true.,  .true.,  .true.,  .true.  /)
logical(lgt), parameter :: v_stub(nvar)         = (/ .false., .false., .false., .false., .true.,  .false., .true.  /)
logical(lgt), parameter :: v_skip_digest(nvar)  = (/ .false., .false., .false., .false., .false., .true.,  .true.  /)
integer(i4b), parameter :: R0 = 1, R1 = 2, R2 = 3, R0b = 4, R3 = 5, R4 = 6, R5 = 7
integer(i4b), parameter :: tier_variants(5) = (/ R0, R0b, R3, R4, R5 /)   ! table C rows

real(dp) :: f(nb,nb), f_r0(nb,nb), tmin, tmed, ebench, dfmax
real(dp) :: tfull(nvar), ttier(nvar,ntier), dfcheck(ntier)
integer(ik8) :: cnt(5), cnt_full(5,3), cnt_tier(5,ntier), cnt_stub(5), nquartets
integer(ik8) :: npairs_all, nprim_all
integer(i4b) :: ia, ib
integer(i4b) :: iv, it, j
character(len=60) :: rowlabel

call stub_init(nb)
nquartets = int(nshellpairs, ik8)
nquartets = nquartets * (nquartets - 1) / 2       ! pairs of different shell pairs

! ---- Table A: full density ----
write (9,*) ""
write (9,'(A)') " ============================================================="
write (9,'(A)') " BENCHMARK: full Fock rebuilds from the converged density"
write (9,'(A,I3,A,I3,A)') " (", benchrepeat, " repeats per variant, ", &
                          omp_get_max_threads(), " OpenMP threads)"
write (9,'(A)') " ============================================================="
write (9,'(A)') " variant                              t_min (s)  t_med (s)" // &
                "              E (Eh)    E - E_SCF  max|F-F_SCF|"
do iv = 1, nvar
   call run_variant(iv, p, .true., benchrepeat, f, tmin, tmed, cnt)
   tfull(iv) = tmin
   if (iv == R0b) cnt_full(:,1) = cnt
   if (iv == R3)  cnt_stub = cnt
   if (v_skip_digest(iv)) then
      write (9,'(1X,A,2F11.3,A,ES22.14)') label(iv), tmin, tmed, &
            "  not digested; checksum per rebuild:", bench_checksum / benchrepeat
   else if (v_stub(iv)) then
      write (9,'(1X,A,2F11.3,A)') label(iv), tmin, tmed, &
            "      (stub integrals: E and F not meaningful)"
   else
      ebench = 0.5_dp * sum(p * (hcore + f)) + unuc
      dfmax  = maxval(abs(f - fscf))
      write (9,'(1X,A,2F11.3,F20.10,2ES13.2)') label(iv), tmin, tmed, ebench, &
                                                ebench - etot, dfmax
   end if
end do
write (9,'(A)') " ============================================================="

! ---- Counting passes for R1 and R2 screening (the production routine does
!      not count): one untimed build each through the benchmark copy with
!      real kernels and no digestion (digestion does not change the counts).
call count_pass(R1, cnt_full(:,2))
call count_pass(R2, cnt_full(:,3))

! ---- Table C timings (and table B counts) from the incremental densities ----
ttier = -1._dp ;  dfcheck = -1._dp ;  cnt_tier = 0
do it = 1, ntier
   if (dtier_cycle(it) == 0) cycle                ! tier not reached in the SCF
   do j = 1, size(tier_variants)
      iv = tier_variants(j)
      call run_variant(iv, dtier(:,:,it), .false., benchrepeat, f, tmin, tmed, cnt)
      ttier(iv,it) = tmin
      if (iv == R0)  f_r0 = f
      if (iv == R0b) then
         cnt_tier(:,it) = cnt
         dfcheck(it) = maxval(abs(f - f_r0))
      end if
   end do
end do

! ---- Shell-pair (Q_ab*Q_max) and primitive-pair (PRIMTHRESH) screening ----
! This happens once, before any Fock build: pairs below the cutoffs never
! enter the pair list, so their quartets are not counted in table B.
npairs_all = int(nsh, ik8) * int(nsh + 1, ik8) / 2
nprim_all  = 0
do ia = 1, nsh
   do ib = 1, ia
      nprim_all = nprim_all + int(shells(ia)%nzet, ik8) * int(shells(ib)%nzet, ik8)
   end do
end do
write (9,*) ""
write (9,'(A)') " Pair-level screening (once, before the Fock builds)"
write (9,'(A,I14,A,I14,A,F6.1,A)') " shell pairs:      all", npairs_all, "   kept (Q*Qmax)  ", &
      int(nshellpairs, ik8), "  (", 100._dp * nshellpairs / real(npairs_all, dp), "%)"
write (9,'(A,I14,A,I14,A,F6.1,A)') " primitive pairs:  all", nprim_all, "   kept (both cuts)", &
      int(nprimpairs, ik8), "  (", 100._dp * nprimpairs / real(nprim_all, dp), "%)"
write (9,'(A,I14,A,I14,A,F6.1,A)') " shell quartets of different pairs: all", &
      npairs_all * (npairs_all - 1) / 2, "   from kept pairs", nquartets, "  (", &
      100._dp * real(nquartets, dp) / (real(npairs_all, dp) * real(npairs_all - 1, dp) / 2), "%)"
write (9,'(A,I14,A)') " (plus", int(nshellpairs, ik8), &
      " diagonal quartets (ab|ab), from the stored diagonal-pass integrals)"

! ---- Table B: quartet counts ----
write (9,*) ""
write (9,'(A)') " Shell-quartet counts per Fock build (benchmark copy, real kernels)"
write (9,'(A,I14)') " quartets of different shell pairs (all visited without screening):", nquartets
write (9,'(A)') " density / screening                  never visited  rej. density" // &
                "      computed   below cutoff      digested  prim/quartet"
call write_counts("full D, R0 (Schwarz x density)", cnt_full(:,1))
call write_counts("full D, R1 (Schwarz only)", cnt_full(:,2))
call write_counts("full D, R2 (no quartet screening)", cnt_full(:,3))
do it = 1, ntier
   if (dtier_cycle(it) == 0) cycle
   write (rowlabel,'(A,ES7.0,A,I3,A)') "dD <", dtier_thr(it), " (cycle", dtier_cycle(it), "), R0"
   call write_counts(trim(rowlabel), cnt_tier(:,it))
end do
write (9,'(A,I14,A,I14,A)') " (stub kernels, full D: below cutoff", cnt_stub(4), &
      " of", cnt_stub(3), " computed; the stub is the Schwarz upper bound)"

! ---- Table C: timings with incremental densities ----
write (9,*) ""
write (9,'(A)') " Fock builds from incremental densities dD = P - P_repr used in the SCF"
write (9,'(A,I3,A)') " (two-electron part; minimum of", benchrepeat, " repeats, seconds)"
write (9,'(A)',advance='no') " variant                                 full D"
do it = 1, ntier
   if (dtier_cycle(it) == 0) then
      write (9,'(A)',advance='no') "      (not reached)"
   else
      write (9,'(A,ES7.0,A,I3,A)',advance='no') "  dD <", dtier_thr(it), " (cyc", dtier_cycle(it), ")"
   end if
end do
write (9,*)
write (9,'(A)',advance='no') " max|dD| of the captured density            1"
do it = 1, ntier
   if (dtier_cycle(it) == 0) then
      write (9,'(A)',advance='no') "                   "
   else
      write (9,'(ES19.2)',advance='no') dtier_max(it)
   end if
end do
write (9,*)
do j = 1, size(tier_variants)
   iv = tier_variants(j)
   write (9,'(1X,A,F11.3)',advance='no') label(iv), tfull(iv)
   do it = 1, ntier
      if (dtier_cycle(it) == 0) then
         write (9,'(A)',advance='no') "                   "
      else
         write (9,'(F19.3)',advance='no') ttier(iv,it)
      end if
   end do
   write (9,*)
end do
write (9,'(A)',advance='no') " check: max|F(R0) - F(R0b)|                  "
do it = 1, ntier
   if (dtier_cycle(it) == 0) then
      write (9,'(A)',advance='no') "                   "
   else
      write (9,'(ES19.2)',advance='no') dfcheck(it)
   end if
end do
write (9,*)
write (9,'(A)') " ============================================================="

contains

subroutine run_variant(iv, d, add_hcore, nrep, fout, tmin, tmed, cnt)
! Build F from density d nrep times with variant iv; return the last F,
! min/median time and the quartet counts per build (benchmark copy only).
integer(i4b), intent(in)  :: iv, nrep
real(dp),     intent(in)  :: d(nb,nb)
logical(lgt), intent(in)  :: add_hcore        ! full F (true) or two-electron part only
real(dp),     intent(out) :: fout(nb,nb), tmin, tmed
integer(ik8), intent(out) :: cnt(5)

real(dp) :: thr, t0, times(nrep)
integer(i4b) :: k

thr = intthresh
if (v_no_screen(iv)) thr = 0._dp
bench_schwarz_only = v_schwarz_only(iv)
bench_stub         = v_stub(iv)
bench_skip_digest  = v_skip_digest(iv)
bench_checksum     = 0._dp
bench_counts       = 0_ik8

do k = 1, nrep
   t0 = omp_get_wtime()
   fout = 0._dp
   if (add_hcore) fout = hcore
   call fock_build_direct_diag(fout, d, thr)
   if (v_bench_copy(iv)) then
      call fock_build_non_diag_bench(fout, d, thr)
   else
      call fock_build_non_diag(fout, d, thr)
   end if
   times(k) = omp_get_wtime() - t0
end do
bench_schwarz_only = .false.
bench_stub         = .false.
bench_skip_digest  = .false.

call min_and_median(nrep, times, tmin, tmed)
cnt = bench_counts / nrep
end subroutine run_variant


subroutine count_pass(iv_screen, cnt)
! One untimed build through the benchmark copy with the screening of
! variant iv_screen, real kernels and no digestion: quartet counts only.
integer(i4b), intent(in)  :: iv_screen
integer(ik8), intent(out) :: cnt(5)
real(dp) :: thr, fdummy(nb,nb)

thr = intthresh
if (v_no_screen(iv_screen)) thr = 0._dp
bench_schwarz_only = v_schwarz_only(iv_screen)
bench_skip_digest  = .true.
bench_counts       = 0_ik8
fdummy = 0._dp
call fock_build_non_diag_bench(fdummy, p, thr)
bench_schwarz_only = .false.
bench_skip_digest  = .false.
cnt = bench_counts
end subroutine count_pass


subroutine write_counts(rowname, c)
! c = (exit, rej, comp, cut); visited = exit + rej + comp.
character(len=*), intent(in) :: rowname
integer(ik8),     intent(in) :: c(5)
write (9,'(1X,A36,5I14,F14.1)') rowname, nquartets - (c(1) + c(2) + c(3)), c(2), c(3), c(4), &
                                c(3) - c(4), real(c(5), dp) / real(max(c(3), 1_ik8), dp)
end subroutine write_counts

end subroutine bench_fock


subroutine min_and_median(n, t, tmin, tmed)
! Minimum and median of n timings (t is copied, not reordered).
use constants
implicit none
integer(i4b), intent(in) :: n
real(dp), intent(in)  :: t(n)
real(dp), intent(out) :: tmin, tmed

real(dp) :: s(n), x
integer(i4b) :: i, j

s = t
do i = 2, n                       ! insertion sort: n is a handful of repeats
   x = s(i)
   j = i - 1
   do while (j >= 1)
      if (s(j) <= x) exit
      s(j+1) = s(j)
      j = j - 1
   end do
   s(j+1) = x
end do
tmin = s(1)
if (mod(n,2) == 1) then
   tmed = s((n+1)/2)
else
   tmed = 0.5_dp * (s(n/2) + s(n/2+1))
end if

end subroutine min_and_median


subroutine bench_check(p)
! ---------------------------------------------------------------------------
! BENCHCHECK Y: run-time completeness test of the Fock build, with stub
! integrals (module stub_integrals), for SMALL basis sets only (an nb^4
! array is stored; nb <= 64 means at most 134 MB).
!
! The off-diagonal-pair part of F (what fock_build_non_diag computes: every
! pair of DIFFERENT shell pairs, each once) is built in two ways:
!   (1) by the benchmark copy fock_build_non_diag_bench with stub kernels and
!       no quartet screening (thr = 0), i.e. through the real 55-class
!       dispatch, block layouts and digestion code;
!   (2) by brute force: every stub "integral" of every pair of different
!       shell pairs is stored, at all 8 permutations, in a full array
!       G(mu,nu,la,si), and F(mu,nu) = sum_la,si P(la,si) [ G(mu,nu,la,si)
!       - 1/2 G(mu,la,nu,si) ] is formed directly.
! Both apply the same block cutoff (a block is skipped if all its elements
! are below intthresh). They must agree to rounding. A class that is missing,
! visited twice, called with the wrong shells or offsets, or digested with a
! wrong permutation factor shows up as a difference.
! ---------------------------------------------------------------------------
use constants ; use molprops ; use shell_pairs ; use shell_details ; use stub_integrals
implicit none

real(dp), intent(in) :: p(nb,nb)

integer(i4b), parameter :: nbmax = 64
integer(i4b), parameter :: nfun(4) = (/ 1, 3, 5, 4 /)    ! functions per shell: s, p, d, l
real(dp), allocatable :: g(:,:,:,:)
real(dp) :: fbench(nb,nb), fref(nb,nb), q, v, blockmax, s, dmax, fmax
integer(i4b) :: ip, iq, ao(4), n(4), i, j, k, l, mu, nu, la, si, nblocks
logical(lgt) :: pass

write (9,*) ""
if (nb > nbmax) then
   write (9,'(A,I5,A,I3,A)') " BENCHCHECK skipped: nb =", nb, " > ", nbmax, &
                             " (needs an nb^4 array)."
   return
end if
call stub_init(nb)

! (1) Through the benchmark copy: stub kernels, no quartet screening.
fbench = 0._dp
bench_stub = .true.
call fock_build_non_diag_bench(fbench, p, 0._dp)
bench_stub = .false.

! (2) Brute force over all pairs of different shell pairs.
allocate(g(nb,nb,nb,nb))
g = 0._dp
nblocks = 0
do ip = 1, nshellpairs
   do iq = 1, ip - 1
      q  = shprs(ip)%schw * shprs(iq)%schw
      ao = (/ shprs(ip)%aosh1, shprs(ip)%aosh2, shprs(iq)%aosh1, shprs(iq)%aosh2 /)
      n  = (/ nfun(shells(shprs(ip)%sh1)%shtyp), nfun(shells(shprs(ip)%sh2)%shtyp), &
              nfun(shells(shprs(iq)%sh1)%shtyp), nfun(shells(shprs(iq)%sh2)%shtyp) /)
      ! The same block cutoff as in the Fock build.
      blockmax = 0._dp
      do l = 0, n(4)-1 ; do k = 0, n(3)-1 ; do j = 0, n(2)-1 ; do i = 0, n(1)-1
         blockmax = max(blockmax, stub_value(q, ao(1)+i, ao(2)+j, ao(3)+k, ao(4)+l))
      end do ; end do ; end do ; end do
      if (blockmax < intthresh) cycle
      nblocks = nblocks + 1
      do l = 0, n(4)-1 ; do k = 0, n(3)-1 ; do j = 0, n(2)-1 ; do i = 0, n(1)-1
         mu = ao(1)+i ; nu = ao(2)+j ; la = ao(3)+k ; si = ao(4)+l
         v = stub_value(q, mu, nu, la, si)
         g(mu,nu,la,si) = v ;  g(nu,mu,la,si) = v ;  g(mu,nu,si,la) = v ;  g(nu,mu,si,la) = v
         g(la,si,mu,nu) = v ;  g(si,la,mu,nu) = v ;  g(la,si,nu,mu) = v ;  g(si,la,nu,mu) = v
      end do ; end do ; end do ; end do
   end do
end do

do nu = 1, nb
   do mu = 1, nb
      s = 0._dp
      do si = 1, nb
         do la = 1, nb
            s = s + p(la,si) * (g(mu,nu,la,si) - 0.5_dp * g(mu,la,nu,si))
         end do
      end do
      fref(mu,nu) = s
   end do
end do
deallocate(g)

dmax = maxval(abs(fbench - fref))
fmax = maxval(abs(fref))
pass = (dmax <= 1.e-12_dp * fmax)
write (9,'(A,I8,A)')        " BENCHCHECK: stub Fock build vs brute force over", nblocks, &
                            " shell-pair blocks"
write (9,'(A,ES10.2,A,ES10.2,A,ES10.2,2A)') " BENCHCHECK: max|F_bench - F_ref| =", dmax, &
      "  (max|F_ref| =", fmax, ", relative", dmax / max(fmax, tiny(1._dp)), ")  ", &
      merge("PASS", "FAIL", pass)

end subroutine bench_check
