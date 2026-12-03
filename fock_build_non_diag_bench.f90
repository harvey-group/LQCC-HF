! ==========================================================================
! GENERATED FILE -- DO NOT EDIT.
! Made from fock_build_non_diag.f90 by tools/make_bench_fock_build.py;
! regenerate after any change to fock_build_non_diag.f90:
!     python3 tools/make_bench_fock_build.py
! (tests/run_regression.py fails if this file is out of date).
!
! Benchmark copy of the direct Fock build. Identical to the production
! routine except for three run-time switches, all in molprops:
!   bench_stub        : replace every i2e_* kernel by the stub (module stub_integrals)
!   bench_skip_digest : compute each block but do not add it into F; its sum
!                       goes into bench_checksum instead
!   bench_rpq         : also bin every quartet and integral by R_PQ (module
!                       rpq_hist, DUMPRPQ Y); F is unchanged
! With all switches off it computes exactly the same F as the production
! routine (benchmark variant R0b checks this). It also counts shell
! quartets (cnt_exit, cnt_rej, cnt_comp, cnt_cut, cnt_prim -> bench_counts), see
! tools/make_bench_fock_build.py for where each is counted.
! ==========================================================================
subroutine fock_build_non_diag_bench(f,p,thr)
use constants; use molprops ; use omp_lib ; use s_sp_l_terms ; use shell_pairs ; use shell_details ; use stub_integrals ; use rpq_hist
use s_d_l_terms ; use s_p_d_terms ; use mixed_s_p_d_l_terms
implicit none

! This is the routine called to build the Fock matrix in cycles other than the first
! So the Schwarz integrals are available.
! This only does the OFF-diagonal shell pairs

real(dp), intent(in) :: p(nb,nb), thr
real(dp), intent(inout) :: f(nb,nb)

integer(i4b) :: i, j, k,l,ii,jj, ia, ja, ka, la, sh1, sh2, sh3, sh4, jmax, lmax
real(dp) :: essss, esssp(3), esspp(3,3), espsp(3,3), esppp(3,3,3), epppp(3,3,3,3)
real(dp) :: esssd(5), essdd(5,5), esdsd(5,5), esddd(5,5,5), edddd(5,5,5,5)
real(dp) :: esspd(3,5),espsd(3,5),esppd(3,3,5),espdd(3,5,5),esdpp(5,3,3),esdpd(5,3,5),epppd(3,3,3,5)
real(dp) :: esssl(4), esspl(3,4), essll(4,4), espsl(3,4), esppl(3,3,4), espll(3,4,4)
real(dp) :: eslsl(4,4), eslpp(4,3,3), eslpl(4,3,4), eslll(4,4,4), epppl(3,3,3,4)
real(dp) :: esldl(4,5,4), esldd(4,5,5), esdll(5,4,4), esddl(5,5,4), esdsl(5,4), essdl(5,4)
real(dp) :: eppll(3,3,4,4), eplpl(3,4,3,4), eplll(3,4,4,4), ellll(4,4,4,4), edlll(5,4,4,4)
real(dp) :: eppdd(3,3,5,5), epdpd(3,5,3,5), epddd(3,5,5,5), eddll(5,5,4,4), edldl(5,4,5,4), edddl(5,5,5,4)
real(dp) :: espdl(3,5,4), esdpl(5,3,4), eppdl(3,3,5,4)
real(dp) :: epdpl(3,5,3,4), epddl(3,5,5,4), epdll(3,5,4,4)
real(dp) :: epldd(3,4,5,5), epldl(3,4,5,4), eslpd(4,3,5)
real(dp) :: maxdm(nsh*(nsh+1)/2), fac, maxdmcoul, maxdmexch, maxdmval
real(dp), allocatable :: floc(:,:)
real(dp) :: bench_sum              ! sum of skipped blocks (bench_skip_digest)
integer(ik8) :: cnt_exit, cnt_rej, cnt_comp, cnt_cut, cnt_prim   ! quartet counters
integer(ik8), allocatable :: rpq_h(:,:,:,:), rpq_n(:,:)   ! bench_rpq: per-thread
real(dp), allocatable :: rpq_e(:,:,:)                    !   R_PQ histograms

! Local aliases for per-type pair counts and offsets into unified shprs
integer :: nss, nsp, nsd, nsl, npp, npd, npl, ndd, ndl, nll
integer :: off_ss, off_sp, off_sd, off_sl, off_pp, off_pd, off_pl, off_dd, off_dl, off_ll

! Initialise per-type counts and offsets
nss = npairs_by_type(TYP_SS) ;  nsp = npairs_by_type(TYP_SP)
nsd = npairs_by_type(TYP_SD) ;  nsl = npairs_by_type(TYP_SL)
npp = npairs_by_type(TYP_PP) ;  npd = npairs_by_type(TYP_PD)
npl = npairs_by_type(TYP_PL) ;  ndd = npairs_by_type(TYP_DD)
ndl = npairs_by_type(TYP_DL) ;  nll = npairs_by_type(TYP_LL)

off_ss = 0 ; if (nss>0) off_ss = pair_idx(TYP_SS)%idx(1) - 1
off_sp = 0 ; if (nsp>0) off_sp = pair_idx(TYP_SP)%idx(1) - 1
off_sd = 0 ; if (nsd>0) off_sd = pair_idx(TYP_SD)%idx(1) - 1
off_sl = 0 ; if (nsl>0) off_sl = pair_idx(TYP_SL)%idx(1) - 1
off_pp = 0 ; if (npp>0) off_pp = pair_idx(TYP_PP)%idx(1) - 1
off_pd = 0 ; if (npd>0) off_pd = pair_idx(TYP_PD)%idx(1) - 1
off_pl = 0 ; if (npl>0) off_pl = pair_idx(TYP_PL)%idx(1) - 1
off_dd = 0 ; if (ndd>0) off_dd = pair_idx(TYP_DD)%idx(1) - 1
off_dl = 0 ; if (ndl>0) off_dl = pair_idx(TYP_DL)%idx(1) - 1
off_ll = 0 ; if (nll>0) off_ll = pair_idx(TYP_LL)%idx(1) - 1

call evaluate_maxdm(p,maxdm)
! Benchmark variant R1 (Schwarz-only screening, see bench_fock.f90): with every
! density bound equal to 1 the density-weighted test below reduces to the plain
! Schwarz test. Never set during a normal SCF.
if (bench_schwarz_only) maxdm = 1._dp
!write (9,*) "started non diag"
!flush(9)

! Start with (ss|ss)

bench_sum = 0._dp
cnt_exit = 0 ;  cnt_rej = 0 ;  cnt_comp = 0 ;  cnt_cut = 0 ;  cnt_prim = 0
!$OMP PARALLEL default(private) shared(maxdm,f,p,shprs,pprs, &
!$OMP      ind2,thr,nshellpairs,npairs_by_type,pair_idx,shells, &
!$OMP      nb,nss,nsp,nsd,nsl,npp,npd,npl,ndd,ndl,nll, &
!$OMP      off_ss,off_sp,off_sd,off_sl,off_pp,off_pd,off_pl,off_dd,off_dl,off_ll, &
!$OMP      bench_stub, bench_skip_digest, bench_rpq) &
!$OMP      reduction(+:bench_sum,cnt_exit,cnt_rej,cnt_comp,cnt_cut,cnt_prim)
allocate(floc(nb,nb))
floc = 0._dp
if (bench_rpq) call rpq_alloc_local(rpq_h, rpq_n, rpq_e)

!$OMP DO SCHEDULE(DYNAMIC)
do ii=1,nss     ! (ss|ss), (ss|sp), (ss|sd), (ss|sl), (ss|pp) ... (ss|ll)
   sh1 = shprs(off_ss+ii)%sh1
   sh2 = shprs(off_ss+ii)%sh2
   do jj = 1, ii - 1   ! (ss|ss)
      sh3 = shprs(off_ss+jj)%sh1
      sh4 = shprs(off_ss+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                         & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)

      if (shprs(off_ss+ii)%schw * shprs(off_ss+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_ss+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_ss+ii,off_ss+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_ss+jj)%nzz, ik8)
      if (bench_stub) then
         essss = stub_ssss(off_ss+ii,off_ss+jj)
      else
         call i2e_ssss(off_ss+ii,off_ss+jj,essss)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_ss+jj,maxdmval,abs(essss),rpq_h)
      if (abs(essss).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + essss
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      ka = shprs(off_ss+jj)%aosh1
      la = shprs(off_ss+jj)%aosh2
      call fold_integral_into_fock(ia,ja,ka,la,p,floc,essss)
      if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,essss,rpq_e)
   end do
   do jj = 1, nsp     !   (ss|sp)
      sh3 = shprs(off_sp+jj)%sh1
      sh4 = shprs(off_sp+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                           & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_ss+ii)%schw * shprs(off_sp+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_sp+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_ss+ii,off_sp+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_sp+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ss+ii,off_sp+jj,esssp,1,1,1,3)
      else
         call i2e_sssp(off_ss+ii,off_sp+jj,esssp)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_sp+jj,maxdmval,maxval(abs(esssp)),rpq_h)
      if (maxval(abs(esssp)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esssp)
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      ka = shprs(off_sp+jj)%aosh1
      do l = 1, 3
         la = shprs(off_sp+jj)%aosh2 + l - 1
         call fold_integral_into_fock(ia,ja,ka,la,p,floc,esssp(l))
         if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esssp(l),rpq_e)
      end do
   end do
   do jj = 1, nsd
      sh3 = shprs(off_sd+jj)%sh1
      sh4 = shprs(off_sd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                 & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_ss+ii)%schw * shprs(off_sd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_sd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_ss+ii,off_sd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_sd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ss+ii,off_sd+jj,esssd,1,1,1,5)
      else
         call i2e_sssd(off_ss+ii,off_sd+jj,esssd)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_sd+jj,maxdmval,maxval(abs(esssd)),rpq_h)
      if (maxval(abs(esssd)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esssd)
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      ka = shprs(off_sd+jj)%aosh1
      do l = 1, 5
         la = shprs(off_sd+jj)%aosh2 + l - 1
         call fold_integral_into_fock(ia,ja,ka,la,p,floc,esssd(l))
         if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esssd(l),rpq_e)
      end do
   end do
   do jj = 1, nsl
      sh3 = shprs(off_sl+jj)%sh1
      sh4 = shprs(off_sl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)),maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)),maxdm(ind2(sh1,sh4)),maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul,.25_dp*maxdmexch)
      if (shprs(off_ss+ii)%schw * shprs(off_sl+jj)%schw *maxdmval.lt.thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_sl+jj)%schw .lt. thr) then
            cnt_exit = cnt_exit + 1
            exit
         else
            cnt_rej = cnt_rej + 1
            if (bench_rpq) call rpq_rejected(off_ss+ii,off_sl+jj,rpq_n)
            cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_sl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ss+ii,off_sl+jj,esssl,1,1,1,4)
      else
         call i2e_sssl(off_ss+ii,off_sl+jj,esssl)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_sl+jj,maxdmval,maxval(abs(esssl)),rpq_h)
      if (maxval(abs(esssl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esssl)
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      ka = shprs(off_sl+jj)%aosh1
      do l = 1, 4
         la = shprs(off_sl+jj)%aosh2 + l - 1
         call fold_integral_into_fock(ia,ja,ka,la,p,floc,esssl(l))
         if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esssl(l),rpq_e)
      end do
   end do
   do jj = 1, npl   !   (ss|pl)
      sh3 = shprs(off_pl+jj)%sh1
      sh4 = shprs(off_pl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_ss+ii)%schw * shprs(off_pl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_pl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_ss+ii,off_pl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_pl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ss+ii,off_pl+jj,esspl,1,1,3,4)
      else
         call i2e_sspl(off_ss+ii,off_pl+jj,esspl)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_pl+jj,maxdmval,maxval(abs(esspl)),rpq_h)
      if (maxval(abs(esspl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esspl)
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 3
         ka = shprs(off_pl+jj)%aosh1 + k - 1
         do l = 1, 4
            la = shprs(off_pl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esspl(k,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esspl(k,l),rpq_e)
         end do
      end do
   end do
   do jj = 1, npp
      sh3 = shprs(off_pp+jj)%sh1
      sh4 = shprs(off_pp+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                           & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_ss+ii)%schw * shprs(off_pp+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_pp+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_ss+ii,off_pp+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_pp+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ss+ii,off_pp+jj,esspp,1,1,3,3)
      else
         call i2e_sspp(off_ss+ii,off_pp+jj,esspp)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_pp+jj,maxdmval,maxval(abs(esspp)),rpq_h)
      if (maxval(abs(esspp)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esspp)
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 3
         ka = shprs(off_pp+jj)%aosh1 + k - 1
         lmax = 3 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
         do l = 1, lmax
            la = shprs(off_pp+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esspp(k,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esspp(k,l),rpq_e)
         end do
      end do
   end do
   do jj = 1, npd !  (ss|pd)
      sh3 = shprs(off_pd+jj)%sh1
      sh4 = shprs(off_pd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)),maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)),maxdm(ind2(sh1,sh4)),maxdm(ind2(sh2,sh3)),&
                    & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_ss+ii)%schw * shprs(off_pd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_pd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_ss+ii,off_pd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_pd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ss+ii,off_pd+jj,esspd,1,1,3,5)
      else
         call i2e_sspd(off_ss+ii,off_pd+jj,esspd)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_pd+jj,maxdmval,maxval(abs(esspd)),rpq_h)
      if (maxval(abs(esspd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esspd)
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 3
         ka = shprs(off_pd+jj)%aosh1 + k - 1
         do l = 1, 5
            la = shprs(off_pd+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esspd(k,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esspd(k,l),rpq_e)
         end do
      end do
   end do
   ! Here need (ss|pl)
   do jj = 1, ndd
      sh3 = shprs(off_dd+jj)%sh1
      sh4 = shprs(off_dd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)),maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)),maxdm(ind2(sh1,sh4)),maxdm(ind2(sh2,sh3)),&
                      & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_ss+ii)%schw * shprs(off_dd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_dd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_ss+ii,off_dd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_dd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ss+ii,off_dd+jj,essdd,1,1,5,5)
      else
         call i2e_ssdd(off_ss+ii,off_dd+jj,essdd)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_dd+jj,maxdmval,maxval(abs(essdd)),rpq_h)
      if (maxval(abs(essdd)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(essdd)
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 5
         ka = shprs(off_dd+jj)%aosh1 + k - 1
         lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
         do l = 1, lmax
            la = shprs(off_dd+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,essdd(k,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,essdd(k,l),rpq_e)
         end do
      end do
   end do
   do jj = 1, ndl
      sh3 = shprs(off_dl+jj)%sh1
      sh4 = shprs(off_dl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)),maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)),maxdm(ind2(sh1,sh4)),maxdm(ind2(sh2,sh3)),&
                    & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_ss+ii)%schw * shprs(off_dl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_dl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_ss+ii,off_dl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_dl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ss+ii,off_dl+jj,essdl,1,1,5,4)
      else
         call i2e_ssdl(off_ss+ii,off_dl+jj,essdl)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_dl+jj,maxdmval,maxval(abs(essdl)),rpq_h)
      if (maxval(abs(essdl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(essdl)
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 5
         ka = shprs(off_dl+jj)%aosh1 + k - 1
         do l = 1, 4
            la = shprs(off_dl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,essdl(k,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,essdl(k,l),rpq_e)
         end do
      end do
   end do
   do jj = 1, nll
      sh3 = shprs(off_ll+jj)%sh1
      sh4 = shprs(off_ll+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)),maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)),maxdm(ind2(sh1,sh4)),maxdm(ind2(sh2,sh3)),&
                   & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul,.25_dp*maxdmexch)
      if (shprs(off_ss+ii)%schw * shprs(off_ll+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_ss+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
            cnt_exit = cnt_exit + 1
            exit
         else
            cnt_rej = cnt_rej + 1
            if (bench_rpq) call rpq_rejected(off_ss+ii,off_ll+jj,rpq_n)
            cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ss+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ss+ii,off_ll+jj,essll,1,1,4,4)
      else
         call i2e_ssll(off_ss+ii,off_ll+jj,essll)
      end if
      if (bench_rpq) call rpq_quartet(off_ss+ii,off_ll+jj,maxdmval,maxval(abs(essll)),rpq_h)
      if (maxval(abs(essll)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(essll)
         cycle
      end if
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 4
         ka = shprs(off_ll+jj)%aosh1 + k - 1
         lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
         do l = 1, lmax
            la = shprs(off_ll+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,essll(k,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,essll(k,l),rpq_e)
         end do
      end do
   end do
end do
!$OMP END DO

!$OMP DO SCHEDULE(DYNAMIC)
do ii = 1, nsp  !  (sp|sp), (sp|sd) and so on
   sh1 = shprs(off_sp+ii)%sh1
   sh2 = shprs(off_sp+ii)%sh2
   do jj = 1, ii - 1   !   (sp|sp)
      sh3 = shprs(off_sp+jj)%sh1
      sh4 = shprs(off_sp+jj)%sh2
      ka = shprs(off_sp+jj)%aosh1
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                            & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sp+ii)%schw * shprs(off_sp+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sp+ii)%schw * shprs(off_sp+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sp+ii,off_sp+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sp+ii)%nzz, ik8) * int(shprs(off_sp+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sp+ii,off_sp+jj,espsp,1,3,1,3)
      else
         call i2e_spsp(off_sp+ii,off_sp+jj,espsp)
      end if
      if (bench_rpq) call rpq_quartet(off_sp+ii,off_sp+jj,maxdmval,maxval(abs(espsp)),rpq_h)
      if (maxval(abs(espsp)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(espsp)
         cycle
      end if
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         ka = shprs(off_sp+jj)%aosh1
         do l = 1, 3
            la = shprs(off_sp+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,espsp(j,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,espsp(j,l),rpq_e)
         end do
      end do
   end do
   do jj = 1, nsd   !  (sp|sd)
      sh3 = shprs(off_sd+jj)%sh1
      sh4 = shprs(off_sd+jj)%sh2
      ka = shprs(off_sd+jj)%aosh1
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                            & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sp+ii)%schw * shprs(off_sd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sp+ii)%schw * shprs(off_sd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sp+ii,off_sd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sp+ii)%nzz, ik8) * int(shprs(off_sd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sp+ii,off_sd+jj,espsd,1,3,1,5)
      else
         call i2e_spsd(off_sp+ii,off_sd+jj,espsd)
      end if
      if (bench_rpq) call rpq_quartet(off_sp+ii,off_sd+jj,maxdmval,maxval(abs(espsd)),rpq_h)
      if (maxval(abs(espsd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(espsd)
         cycle
      end if
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         ka = shprs(off_sd+jj)%aosh1
         do l = 1, 5
            la = shprs(off_sd+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,espsd(j,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,espsd(j,l),rpq_e)
         end do
      end do
   end do
   do jj = 1, nsl   !   (sp|sl)
      sh3 = shprs(off_sl+jj)%sh1
      sh4 = shprs(off_sl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sp+ii)%schw * shprs(off_sl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sp+ii)%schw * shprs(off_sl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sp+ii,off_sl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sp+ii)%nzz, ik8) * int(shprs(off_sl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sp+ii,off_sl+jj,espsl,1,3,1,4)
      else
         call i2e_spsl(off_sp+ii,off_sl+jj,espsl)
      end if
      if (bench_rpq) call rpq_quartet(off_sp+ii,off_sl+jj,maxdmval,maxval(abs(espsl)),rpq_h)
      if (maxval(abs(espsl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(espsl)
         cycle
      end if
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         ka = shprs(off_sl+jj)%aosh1
         do l = 1, 4
            la = shprs(off_sl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,espsl(j,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,espsl(j,l),rpq_e)
         end do
      end do
   end do
   do jj = 1 , npp   !   (sp|pp)
      sh3 = shprs(off_pp+jj)%sh1
      sh4 = shprs(off_pp+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                             & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sp+ii)%schw * shprs(off_pp+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sp+ii)%schw * shprs(off_pp+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sp+ii,off_pp+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sp+ii)%nzz, ik8) * int(shprs(off_pp+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sp+ii,off_pp+jj,esppp,1,3,3,3)
      else
         call i2e_sppp(off_sp+ii,off_pp+jj,esppp)
      end if
      if (bench_rpq) call rpq_quartet(off_sp+ii,off_pp+jj,maxdmval,maxval(abs(esppp)),rpq_h)
      if (maxval(abs(esppp)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esppp)
         cycle
      end if
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pp+jj)%aosh1 + k - 1
            lmax = 3 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_pp+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esppp(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esppp(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1 , npd   !   (sp|pd)
      sh3 = shprs(off_pd+jj)%sh1
      sh4 = shprs(off_pd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                             & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sp+ii)%schw * shprs(off_pd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sp+ii)%schw * shprs(off_pd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sp+ii,off_pd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sp+ii)%nzz, ik8) * int(shprs(off_pd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sp+ii,off_pd+jj,esppd,1,3,3,5)
      else
         call i2e_sppd(off_sp+ii,off_pd+jj,esppd)
      end if
      if (bench_rpq) call rpq_quartet(off_sp+ii,off_pd+jj,maxdmval,maxval(abs(esppd)),rpq_h)
      if (maxval(abs(esppd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esppd)
         cycle
      end if
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pd+jj)%aosh1 + k - 1
            do l = 1, 5
               la = shprs(off_pd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esppd(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esppd(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, npl   !   (sp|pl)
      sh3 = shprs(off_pl+jj)%sh1
      sh4 = shprs(off_pl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sp+ii)%schw * shprs(off_pl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sp+ii)%schw * shprs(off_pl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sp+ii,off_pl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sp+ii)%nzz, ik8) * int(shprs(off_pl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sp+ii,off_pl+jj,esppl,1,3,3,4)
      else
         call i2e_sppl(off_sp+ii,off_pl+jj,esppl)
      end if
      if (bench_rpq) call rpq_quartet(off_sp+ii,off_pl+jj,maxdmval,maxval(abs(esppl)),rpq_h)
      if (maxval(abs(esppl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esppl)
         cycle
      end if
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_pl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esppl(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esppl(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1 , ndd   !   (sp|dd)
      sh3 = shprs(off_dd+jj)%sh1
      sh4 = shprs(off_dd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                             & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sp+ii)%schw * shprs(off_dd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sp+ii)%schw * shprs(off_dd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sp+ii,off_dd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sp+ii)%nzz, ik8) * int(shprs(off_dd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sp+ii,off_dd+jj,espdd,1,3,5,5)
      else
         call i2e_spdd(off_sp+ii,off_dd+jj,espdd)
      end if
      if (bench_rpq) call rpq_quartet(off_sp+ii,off_dd+jj,maxdmval,maxval(abs(espdd)),rpq_h)
      if (maxval(abs(espdd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(espdd)
         cycle
      end if
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dd+jj)%aosh1 + k - 1
            lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_dd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,espdd(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,espdd(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, ndl   !   (sp|dl)
      sh3 = shprs(off_dl+jj)%sh1
      sh4 = shprs(off_dl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sp+ii)%schw * shprs(off_dl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sp+ii)%schw * shprs(off_dl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sp+ii,off_dl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sp+ii)%nzz, ik8) * int(shprs(off_dl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sp+ii,off_dl+jj,espdl,1,3,5,4)
      else
         call i2e_spdl(off_sp+ii,off_dl+jj,espdl)
      end if
      if (bench_rpq) call rpq_quartet(off_sp+ii,off_dl+jj,maxdmval,maxval(abs(espdl)),rpq_h)
      if (maxval(abs(espdl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(espdl)
         cycle
      end if
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_dl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,espdl(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,espdl(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, nll   !   (sp|ll)
      sh3 = shprs(off_ll+jj)%sh1
      sh4 = shprs(off_ll+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sp+ii)%schw * shprs(off_ll+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sp+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sp+ii,off_ll+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sp+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sp+ii,off_ll+jj,espll,1,3,4,4)
      else
         call i2e_spll(off_sp+ii,off_ll+jj,espll)
      end if
      if (bench_rpq) call rpq_quartet(off_sp+ii,off_ll+jj,maxdmval,maxval(abs(espll)),rpq_h)
      if (maxval(abs(espll)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(espll)
         cycle
      end if
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 4
            ka = shprs(off_ll+jj)%aosh1 + k - 1
            lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_ll+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,espll(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,espll(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
end do
!$OMP END DO

!$OMP DO SCHEDULE(DYNAMIC)
do ii = 1, nsd    !   (sd|sd), (sd|sl) and so on
   sh1 = shprs(off_sd+ii)%sh1
   sh2 = shprs(off_sd+ii)%sh2
   do jj = 1, ii - 1  !  (sd|sd)
      sh3 = shprs(off_sd+jj)%sh1
      sh4 = shprs(off_sd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                      & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul,.25_dp*maxdmexch)
      if (shprs(off_sd+ii)%schw * shprs(off_sd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sd+ii)%schw * shprs(off_sd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sd+ii,off_sd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sd+ii)%nzz, ik8) * int(shprs(off_sd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sd+ii,off_sd+jj,esdsd,1,5,1,5)
      else
         call i2e_sdsd(off_sd+ii,off_sd+jj,esdsd)
      end if
      if (bench_rpq) call rpq_quartet(off_sd+ii,off_sd+jj,maxdmval,maxval(abs(esdsd)),rpq_h)
      if (maxval(abs(esdsd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esdsd)
         cycle
      end if
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         ka = shprs(off_sd+jj)%aosh1
         do l = 1, 5
            la = shprs(off_sd+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdsd(j,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esdsd(j,l),rpq_e)
         end do
      end do
   end do
   do jj = 1, nsl  !  (sd|sl)
      sh3 = shprs(off_sl+jj)%sh1
      sh4 = shprs(off_sl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                            & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sd+ii)%schw * shprs(off_sl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sd+ii)%schw * shprs(off_sl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sd+ii,off_sl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sd+ii)%nzz, ik8) * int(shprs(off_sl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sd+ii,off_sl+jj,esdsl,1,5,1,4)
      else
         call i2e_sdsl(off_sd+ii,off_sl+jj,esdsl)
      end if
      if (bench_rpq) call rpq_quartet(off_sd+ii,off_sl+jj,maxdmval,maxval(abs(esdsl)),rpq_h)
      if (maxval(abs(esdsl)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esdsl)
         cycle
      end if
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         ka = shprs(off_sl+jj)%aosh1
         do l = 1, 4
            la = shprs(off_sl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdsl(j,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esdsl(j,l),rpq_e)
         end do
      end do
   end do
   do jj = 1, npp   ! (sd|pp)
      sh3 = shprs(off_pp+jj)%sh1
      sh4 = shprs(off_pp+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                        & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul,.25_dp * maxdmexch)
      if (shprs(off_sd+ii)%schw * shprs(off_pp+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sd+ii)%schw * shprs(off_pp+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sd+ii,off_pp+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sd+ii)%nzz, ik8) * int(shprs(off_pp+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sd+ii,off_pp+jj,esdpp,1,5,3,3)
      else
         call i2e_sdpp(off_sd+ii,off_pp+jj,esdpp)
      end if
      if (bench_rpq) call rpq_quartet(off_sd+ii,off_pp+jj,maxdmval,maxval(abs(esdpp)),rpq_h)
      if (maxval(abs(esdpp)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esdpp)
         cycle
      end if
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pp+jj)%aosh1 + k - 1
            lmax = 3 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_pp+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdpp(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esdpp(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, npd   ! (sd|pd)
      sh3 = shprs(off_pd+jj)%sh1
      sh4 = shprs(off_pd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                        & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul,.25_dp * maxdmexch)
      if (shprs(off_sd+ii)%schw * shprs(off_pd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sd+ii)%schw * shprs(off_pd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sd+ii,off_pd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sd+ii)%nzz, ik8) * int(shprs(off_pd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sd+ii,off_pd+jj,esdpd,1,5,3,5)
      else
         call i2e_sdpd(off_sd+ii,off_pd+jj,esdpd)
      end if
      if (bench_rpq) call rpq_quartet(off_sd+ii,off_pd+jj,maxdmval,maxval(abs(esdpd)),rpq_h)
      if (maxval(abs(esdpd)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esdpd)
         cycle
      end if
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pd+jj)%aosh1 + k - 1
            do l = 1, 5
               la = shprs(off_pd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdpd(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esdpd(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, npl   !   (sd|pl)
      sh3 = shprs(off_pl+jj)%sh1
      sh4 = shprs(off_pl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sd+ii)%schw * shprs(off_pl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sd+ii)%schw * shprs(off_pl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sd+ii,off_pl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sd+ii)%nzz, ik8) * int(shprs(off_pl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sd+ii,off_pl+jj,esdpl,1,5,3,4)
      else
         call i2e_sdpl(off_sd+ii,off_pl+jj,esdpl)
      end if
      if (bench_rpq) call rpq_quartet(off_sd+ii,off_pl+jj,maxdmval,maxval(abs(esdpl)),rpq_h)
      if (maxval(abs(esdpl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esdpl)
         cycle
      end if
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_pl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdpl(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esdpl(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, ndd   ! (sd|dd)
      sh3 = shprs(off_dd+jj)%sh1
      sh4 = shprs(off_dd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                        & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul,.25_dp * maxdmexch)
      if (shprs(off_sd+ii)%schw * shprs(off_dd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sd+ii)%schw * shprs(off_dd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sd+ii,off_dd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sd+ii)%nzz, ik8) * int(shprs(off_dd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sd+ii,off_dd+jj,esddd,1,5,5,5)
      else
         call i2e_sddd(off_sd+ii,off_dd+jj,esddd)
      end if
      if (bench_rpq) call rpq_quartet(off_sd+ii,off_dd+jj,maxdmval,maxval(abs(esddd)),rpq_h)
      if (maxval(abs(esddd)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esddd)
         cycle
      end if
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dd+jj)%aosh1 + k - 1
            lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_dd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esddd(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esddd(j,k,l),rpq_e)
            end do
         end do
      end do
  end do
  do jj = 1, ndl   ! (sd|dl)
     sh3 = shprs(off_dl+jj)%sh1
     sh4 = shprs(off_dl+jj)%sh2
     maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
     maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)), &
                          & maxdm(ind2(sh2,sh4)))
     maxdmval = max(maxdmcoul,.25_dp * maxdmexch)
     if (shprs(off_sd+ii)%schw * shprs(off_dl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sd+ii)%schw * shprs(off_dl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sd+ii,off_dl+jj,rpq_n)
             cycle
         end if
      end if
     cnt_comp = cnt_comp + 1
     cnt_prim = cnt_prim + int(shprs(off_sd+ii)%nzz, ik8) * int(shprs(off_dl+jj)%nzz, ik8)
     if (bench_stub) then
        call stub_block(off_sd+ii,off_dl+jj,esddl,1,5,5,4)
     else
        call i2e_sddl(off_sd+ii,off_dl+jj,esddl)
     end if
     if (bench_rpq) call rpq_quartet(off_sd+ii,off_dl+jj,maxdmval,maxval(abs(esddl)),rpq_h)
     if (maxval(abs(esddl)).lt.intthresh) then
        cnt_cut = cnt_cut + 1
        cycle
     end if
     if (bench_skip_digest) then
        bench_sum = bench_sum + sum(esddl)
        cycle
     end if
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_dl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esddl(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esddl(j,k,l),rpq_e)
            end do
         end do
      end do
  end do
  do jj = 1, nll   ! (sd|ll)
     sh3 = shprs(off_ll+jj)%sh1
     sh4 = shprs(off_ll+jj)%sh2
     maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
     maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                       & maxdm(ind2(sh2,sh4)))
     maxdmval = max(maxdmcoul,.25_dp * maxdmexch)
     if (shprs(off_sd+ii)%schw * shprs(off_ll+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sd+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sd+ii,off_ll+jj,rpq_n)
             cycle
         end if
      end if
     cnt_comp = cnt_comp + 1
     cnt_prim = cnt_prim + int(shprs(off_sd+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
     if (bench_stub) then
        call stub_block(off_sd+ii,off_ll+jj,esdll,1,5,4,4)
     else
        call i2e_sdll(off_sd+ii,off_ll+jj,esdll)
     end if
     if (bench_rpq) call rpq_quartet(off_sd+ii,off_ll+jj,maxdmval,maxval(abs(esdll)),rpq_h)
     if (maxval(abs(esdll)) .lt. intthresh) then
        cnt_cut = cnt_cut + 1
        cycle
     end if
     if (bench_skip_digest) then
        bench_sum = bench_sum + sum(esdll)
        cycle
     end if
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 4
            ka = shprs(off_ll+jj)%aosh1 + k - 1
            lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_ll+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdll(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esdll(j,k,l),rpq_e)
            end do
         end do
      end do
  end do
end do
!$OMP END DO

!$OMP DO SCHEDULE(DYNAMIC)
do ii = 1, nsl  !  (sl|sl) and co
   sh1 = shprs(off_sl+ii)%sh1
   sh2 = shprs(off_sl+ii)%sh2
   do jj = 1, ii - 1  !  (sl|sl)
      sh3 = shprs(off_sl+jj)%sh1
      sh4 = shprs(off_sl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                         & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sl+ii)%schw * shprs(off_sl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sl+ii)%schw * shprs(off_sl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sl+ii,off_sl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sl+ii)%nzz, ik8) * int(shprs(off_sl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sl+ii,off_sl+jj,eslsl,1,4,1,4)
      else
         call i2e_slsl(off_sl+ii,off_sl+jj,eslsl)
      end if
      if (bench_rpq) call rpq_quartet(off_sl+ii,off_sl+jj,maxdmval,maxval(abs(eslsl)),rpq_h)
      if (maxval(abs(eslsl)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eslsl)
         cycle
      end if
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         ka = shprs(off_sl+jj)%aosh1
         do l = 1, 4
            la = shprs(off_sl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslsl(j,l))
            if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eslsl(j,l),rpq_e)
         end do
      end do
   end do
   do jj = 1, npp   !   (sl|pp)
      sh3 = shprs(off_pp+jj)%sh1
      sh4 = shprs(off_pp+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sl+ii)%schw * shprs(off_pp+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sl+ii)%schw * shprs(off_pp+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sl+ii,off_pp+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sl+ii)%nzz, ik8) * int(shprs(off_pp+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sl+ii,off_pp+jj,eslpp,1,4,3,3)
      else
         call i2e_slpp(off_sl+ii,off_pp+jj,eslpp)
      end if
      if (bench_rpq) call rpq_quartet(off_sl+ii,off_pp+jj,maxdmval,maxval(abs(eslpp)),rpq_h)
      if (maxval(abs(eslpp)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eslpp)
         cycle
      end if
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pp+jj)%aosh1 + k - 1
            lmax = 3 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_pp+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslpp(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eslpp(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, npd   ! (sl|pd)   <-- the missing combination
      sh3 = shprs(off_pd+jj)%sh1
      sh4 = shprs(off_pd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                         & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sl+ii)%schw * shprs(off_pd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sl+ii)%schw * shprs(off_pd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sl+ii,off_pd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sl+ii)%nzz, ik8) * int(shprs(off_pd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sl+ii,off_pd+jj,eslpd,1,4,3,5)
      else
         call i2e_slpd(off_sl+ii,off_pd+jj,eslpd)
      end if
      if (bench_rpq) call rpq_quartet(off_sl+ii,off_pd+jj,maxdmval,maxval(abs(eslpd)),rpq_h)
      if (maxval(abs(eslpd)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eslpd)
         cycle
      end if
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pd+jj)%aosh1 + k - 1
            do l = 1, 5
               la = shprs(off_pd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslpd(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eslpd(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, npl   !   (sl|pl)
      sh3 = shprs(off_pl+jj)%sh1
      sh4 = shprs(off_pl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sl+ii)%schw * shprs(off_pl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sl+ii)%schw * shprs(off_pl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sl+ii,off_pl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sl+ii)%nzz, ik8) * int(shprs(off_pl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sl+ii,off_pl+jj,eslpl,1,4,3,4)
      else
         call i2e_slpl(off_sl+ii,off_pl+jj,eslpl)
      end if
      if (bench_rpq) call rpq_quartet(off_sl+ii,off_pl+jj,maxdmval,maxval(abs(eslpl)),rpq_h)
      if (maxval(abs(eslpl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eslpl)
         cycle
      end if
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_pl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslpl(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eslpl(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, ndd   ! (sl|dd)
      sh3 = shprs(off_dd+jj)%sh1
      sh4 = shprs(off_dd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                         & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sl+ii)%schw * shprs(off_dd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sl+ii)%schw * shprs(off_dd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sl+ii,off_dd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sl+ii)%nzz, ik8) * int(shprs(off_dd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sl+ii,off_dd+jj,esldd,1,4,5,5)
      else
         call i2e_sldd(off_sl+ii,off_dd+jj,esldd)
      end if
      if (bench_rpq) call rpq_quartet(off_sl+ii,off_dd+jj,maxdmval,maxval(abs(esldd)),rpq_h)
      if (maxval(abs(esldd)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esldd)
         cycle
      end if
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dd+jj)%aosh1 + k - 1
            lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_dd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esldd(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esldd(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, ndl   ! (sl|dl)
      sh3 = shprs(off_dl+jj)%sh1
      sh4 = shprs(off_dl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                        & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sl+ii)%schw * shprs(off_dl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_sl+ii)%schw * shprs(off_dl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sl+ii,off_dl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sl+ii)%nzz, ik8) * int(shprs(off_dl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sl+ii,off_dl+jj,esldl,1,4,5,4)
      else
         call i2e_sldl(off_sl+ii,off_dl+jj,esldl)
      end if
      if (bench_rpq) call rpq_quartet(off_sl+ii,off_dl+jj,maxdmval,maxval(abs(esldl)),rpq_h)
      if (maxval(abs(esldl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(esldl)
         cycle
      end if
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_dl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esldl(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,esldl(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
   do jj = 1, nll  !   (sl|ll)
      sh3 = shprs(off_ll+jj)%sh1
      sh4 = shprs(off_ll+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_sl+ii)%schw * shprs(off_ll+jj)%schw *maxdmval.lt.thr) then
         if (shprs(off_sl+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_sl+ii,off_ll+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_sl+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_sl+ii,off_ll+jj,eslll,1,4,4,4)
      else
         call i2e_slll(off_sl+ii,off_ll+jj,eslll)
      end if
      if (bench_rpq) call rpq_quartet(off_sl+ii,off_ll+jj,maxdmval,maxval(abs(eslll)),rpq_h)
      if (maxval(abs(eslll)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eslll)
         cycle
      end if
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 4
            ka = shprs(off_ll+jj)%aosh1 + k - 1
            lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_ll+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslll(j,k,l))
               if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eslll(j,k,l),rpq_e)
            end do
         end do
      end do
   end do
end do
!$OMP END DO

!$OMP DO SCHEDULE(DYNAMIC)
do ii = 1, npp  ! (pp|pp) and co.
   sh1 = shprs(off_pp+ii)%sh1
   sh2 = shprs(off_pp+ii)%sh2
   do jj = 1, ii - 1  !   (pp|pp)
      sh3 = shprs(off_pp+jj)%sh1
      sh4 = shprs(off_pp+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                          & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pp+ii)%schw * shprs(off_pp+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pp+ii)%schw * shprs(off_pp+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pp+ii,off_pp+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pp+ii)%nzz, ik8) * int(shprs(off_pp+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pp+ii,off_pp+jj,epppp,3,3,3,3)
      else
         call i2e_pppp(off_pp+ii,off_pp+jj,epppp)
      end if
      if (bench_rpq) call rpq_quartet(off_pp+ii,off_pp+jj,maxdmval,maxval(abs(epppp)),rpq_h)
      if (maxval(abs(epppp)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epppp)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pp+ii)%aosh1 + i - 1
         jmax = 3 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_pp+ii)%aosh2 + j - 1
            do k = 1, 3
               ka = shprs(off_pp+jj)%aosh1 + k - 1
               lmax = 3 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_pp+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epppp(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epppp(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, npd   !   (pp|pd)
      sh3 = shprs(off_pd+jj)%sh1
      sh4 = shprs(off_pd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
               & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pp+ii)%schw * shprs(off_pd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pp+ii)%schw * shprs(off_pd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pp+ii,off_pd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pp+ii)%nzz, ik8) * int(shprs(off_pd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pp+ii,off_pd+jj,epppd,3,3,3,5)
      else
         call i2e_pppd(off_pp+ii,off_pd+jj,epppd)
      end if
      if (bench_rpq) call rpq_quartet(off_pp+ii,off_pd+jj,maxdmval,maxval(abs(epppd)),rpq_h)
      if (maxval(abs(epppd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epppd)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pp+ii)%aosh1 + i - 1
         jmax = 3 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_pp+ii)%aosh2 + j - 1
            do k = 1, 3
               ka = shprs(off_pd+jj)%aosh1 + k - 1
               do l = 1, 5
                  la = shprs(off_pd+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epppd(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epppd(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, npl   !   (pp|pl)
      sh3 = shprs(off_pl+jj)%sh1
      sh4 = shprs(off_pl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pp+ii)%schw * shprs(off_pl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pp+ii)%schw * shprs(off_pl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pp+ii,off_pl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pp+ii)%nzz, ik8) * int(shprs(off_pl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pp+ii,off_pl+jj,epppl,3,3,3,4)
      else
         call i2e_pppl(off_pp+ii,off_pl+jj,epppl)
      end if
      if (bench_rpq) call rpq_quartet(off_pp+ii,off_pl+jj,maxdmval,maxval(abs(epppl)),rpq_h)
      if (maxval(abs(epppl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epppl)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pp+ii)%aosh1 + i - 1
         jmax = 3 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_pp+ii)%aosh2 + j - 1
            do k = 1, 3
               ka = shprs(off_pl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_pl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epppl(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epppl(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, ndd   !   (pp|dd)
      sh3 = shprs(off_dd+jj)%sh1
      sh4 = shprs(off_dd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                       & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pp+ii)%schw * shprs(off_dd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pp+ii)%schw * shprs(off_dd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pp+ii,off_dd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pp+ii)%nzz, ik8) * int(shprs(off_dd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pp+ii,off_dd+jj,eppdd,3,3,5,5)
      else
         call i2e_ppdd(off_pp+ii,off_dd+jj,eppdd)
      end if
      if (bench_rpq) call rpq_quartet(off_pp+ii,off_dd+jj,maxdmval,maxval(abs(eppdd)),rpq_h)
      if (maxval(abs(eppdd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eppdd)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pp+ii)%aosh1 + i - 1
         jmax = 3 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_pp+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dd+jj)%aosh1 + k - 1
               lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_dd+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,eppdd(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eppdd(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, ndl   !   (pp|dl)
      sh3 = shprs(off_dl+jj)%sh1
      sh4 = shprs(off_dl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pp+ii)%schw * shprs(off_dl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pp+ii)%schw * shprs(off_dl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pp+ii,off_dl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pp+ii)%nzz, ik8) * int(shprs(off_dl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pp+ii,off_dl+jj,eppdl,3,3,5,4)
      else
         call i2e_ppdl(off_pp+ii,off_dl+jj,eppdl)
      end if
      if (bench_rpq) call rpq_quartet(off_pp+ii,off_dl+jj,maxdmval,maxval(abs(eppdl)),rpq_h)
      if (maxval(abs(eppdl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eppdl)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pp+ii)%aosh1 + i - 1
         jmax = 3 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_pp+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_dl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,eppdl(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eppdl(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, nll   !   (pp|ll)
      sh3 = shprs(off_ll+jj)%sh1
      sh4 = shprs(off_ll+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pp+ii)%schw * shprs(off_ll+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pp+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pp+ii,off_ll+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pp+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pp+ii,off_ll+jj,eppll,3,3,4,4)
      else
         call i2e_ppll(off_pp+ii,off_ll+jj,eppll)
      end if
      if (bench_rpq) call rpq_quartet(off_pp+ii,off_ll+jj,maxdmval,maxval(abs(eppll)),rpq_h)
      if (maxval(abs(eppll)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eppll)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pp+ii)%aosh1 + i - 1
         jmax = 3 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_pp+ii)%aosh2 + j - 1
            do k = 1, 4
               ka = shprs(off_ll+jj)%aosh1 + k - 1
               lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_ll+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,eppll(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eppll(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END DO


!$OMP DO SCHEDULE(DYNAMIC)
do ii = 1, npd  ! (pd|pd) and co
   sh1 = shprs(off_pd+ii)%sh1
   sh2 = shprs(off_pd+ii)%sh2
   do jj = 1, ii - 1  !   (pd|pd)
      sh3 = shprs(off_pd+jj)%sh1
      sh4 = shprs(off_pd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                      & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pd+ii)%schw * shprs(off_pd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pd+ii)%schw * shprs(off_pd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pd+ii,off_pd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pd+ii)%nzz, ik8) * int(shprs(off_pd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pd+ii,off_pd+jj,epdpd,3,5,3,5)
      else
         call i2e_pdpd(off_pd+ii,off_pd+jj,epdpd)
      end if
      if (bench_rpq) call rpq_quartet(off_pd+ii,off_pd+jj,maxdmval,maxval(abs(epdpd)),rpq_h)
      if (maxval(abs(epdpd)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epdpd)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pd+ii)%aosh1 + i - 1
         do j = 1, 5
            ja = shprs(off_pd+ii)%aosh2 + j - 1
            do k = 1, 3
               ka = shprs(off_pd+jj)%aosh1 + k - 1
               do l = 1, 5
                  la = shprs(off_pd+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epdpd(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epdpd(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, npl   !   (pd|pl)
      sh3 = shprs(off_pl+jj)%sh1
      sh4 = shprs(off_pl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pd+ii)%schw * shprs(off_pl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pd+ii)%schw * shprs(off_pl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pd+ii,off_pl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pd+ii)%nzz, ik8) * int(shprs(off_pl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pd+ii,off_pl+jj,epdpl,3,5,3,4)
      else
         call i2e_pdpl(off_pd+ii,off_pl+jj,epdpl)
      end if
      if (bench_rpq) call rpq_quartet(off_pd+ii,off_pl+jj,maxdmval,maxval(abs(epdpl)),rpq_h)
      if (maxval(abs(epdpl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epdpl)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pd+ii)%aosh1 + i - 1
         do j = 1, 5
            ja = shprs(off_pd+ii)%aosh2 + j - 1
            do k = 1, 3
               ka = shprs(off_pl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_pl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epdpl(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epdpl(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, ndd   !   (pd|dd)
      sh3 = shprs(off_dd+jj)%sh1
      sh4 = shprs(off_dd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
               & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pd+ii)%schw * shprs(off_dd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pd+ii)%schw * shprs(off_dd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pd+ii,off_dd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pd+ii)%nzz, ik8) * int(shprs(off_dd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pd+ii,off_dd+jj,epddd,3,5,5,5)
      else
         call i2e_pddd(off_pd+ii,off_dd+jj,epddd)
      end if
      if (bench_rpq) call rpq_quartet(off_pd+ii,off_dd+jj,maxdmval,maxval(abs(epddd)),rpq_h)
      if (maxval(abs(epddd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epddd)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pd+ii)%aosh1 + i - 1
         do j = 1, 5
            ja = shprs(off_pd+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dd+jj)%aosh1 + k - 1
               lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_dd+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epddd(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epddd(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, ndl   !   (pd|dl)
      sh3 = shprs(off_dl+jj)%sh1
      sh4 = shprs(off_dl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pd+ii)%schw * shprs(off_dl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pd+ii)%schw * shprs(off_dl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pd+ii,off_dl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pd+ii)%nzz, ik8) * int(shprs(off_dl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pd+ii,off_dl+jj,epddl,3,5,5,4)
      else
         call i2e_pddl(off_pd+ii,off_dl+jj,epddl)
      end if
      if (bench_rpq) call rpq_quartet(off_pd+ii,off_dl+jj,maxdmval,maxval(abs(epddl)),rpq_h)
      if (maxval(abs(epddl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epddl)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pd+ii)%aosh1 + i - 1
         do j = 1, 5
            ja = shprs(off_pd+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_dl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epddl(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epddl(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, nll   !   (pd|ll)
      sh3 = shprs(off_ll+jj)%sh1
      sh4 = shprs(off_ll+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pd+ii)%schw * shprs(off_ll+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pd+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pd+ii,off_ll+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pd+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pd+ii,off_ll+jj,epdll,3,5,4,4)
      else
         call i2e_pdll(off_pd+ii,off_ll+jj,epdll)
      end if
      if (bench_rpq) call rpq_quartet(off_pd+ii,off_ll+jj,maxdmval,maxval(abs(epdll)),rpq_h)
      if (maxval(abs(epdll)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epdll)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pd+ii)%aosh1 + i - 1
         do j = 1, 5
            ja = shprs(off_pd+ii)%aosh2 + j - 1
            do k = 1, 4
               ka = shprs(off_ll+jj)%aosh1 + k - 1
               lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_ll+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epdll(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epdll(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
end do

!$OMP END DO


! (pl|pl), (pl|dd), (pl|dl), (pl|ll)

!$OMP DO SCHEDULE(DYNAMIC)
do ii = 1, npl  ! (pl|pl), (pl|dd), (pl|dl), (pl|ll)
   sh1 = shprs(off_pl+ii)%sh1
   sh2 = shprs(off_pl+ii)%sh2
   do jj = 1, ii - 1   !   (pl|pl)
      sh3 = shprs(off_pl+jj)%sh1
      sh4 = shprs(off_pl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pl+ii)%schw * shprs(off_pl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pl+ii)%schw * shprs(off_pl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pl+ii,off_pl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pl+ii)%nzz, ik8) * int(shprs(off_pl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pl+ii,off_pl+jj,eplpl,3,4,3,4)
      else
         call i2e_plpl(off_pl+ii,off_pl+jj,eplpl)
      end if
      if (bench_rpq) call rpq_quartet(off_pl+ii,off_pl+jj,maxdmval,maxval(abs(eplpl)),rpq_h)
      if (maxval(abs(eplpl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eplpl)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pl+ii)%aosh1 + i - 1
         do j = 1, 4
            ja = shprs(off_pl+ii)%aosh2 + j - 1
            do k = 1, 3
               ka = shprs(off_pl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_pl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,eplpl(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eplpl(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, ndd   !   (pl|dd)
      sh3 = shprs(off_dd+jj)%sh1
      sh4 = shprs(off_dd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pl+ii)%schw * shprs(off_dd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pl+ii)%schw * shprs(off_dd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pl+ii,off_dd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pl+ii)%nzz, ik8) * int(shprs(off_dd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pl+ii,off_dd+jj,epldd,3,4,5,5)
      else
         call i2e_pldd(off_pl+ii,off_dd+jj,epldd)
      end if
      if (bench_rpq) call rpq_quartet(off_pl+ii,off_dd+jj,maxdmval,maxval(abs(epldd)),rpq_h)
      if (maxval(abs(epldd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epldd)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pl+ii)%aosh1 + i - 1
         do j = 1, 4
            ja = shprs(off_pl+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dd+jj)%aosh1 + k - 1
               lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_dd+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epldd(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epldd(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, ndl   !   (pl|dl)
      sh3 = shprs(off_dl+jj)%sh1
      sh4 = shprs(off_dl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pl+ii)%schw * shprs(off_dl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pl+ii)%schw * shprs(off_dl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pl+ii,off_dl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pl+ii)%nzz, ik8) * int(shprs(off_dl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pl+ii,off_dl+jj,epldl,3,4,5,4)
      else
         call i2e_pldl(off_pl+ii,off_dl+jj,epldl)
      end if
      if (bench_rpq) call rpq_quartet(off_pl+ii,off_dl+jj,maxdmval,maxval(abs(epldl)),rpq_h)
      if (maxval(abs(epldl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(epldl)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pl+ii)%aosh1 + i - 1
         do j = 1, 4
            ja = shprs(off_pl+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_dl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epldl(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,epldl(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, nll   !   (pl|ll)
      sh3 = shprs(off_ll+jj)%sh1
      sh4 = shprs(off_ll+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                     & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_pl+ii)%schw * shprs(off_ll+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_pl+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_pl+ii,off_ll+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_pl+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_pl+ii,off_ll+jj,eplll,3,4,4,4)
      else
         call i2e_plll(off_pl+ii,off_ll+jj,eplll)
      end if
      if (bench_rpq) call rpq_quartet(off_pl+ii,off_ll+jj,maxdmval,maxval(abs(eplll)),rpq_h)
      if (maxval(abs(eplll)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eplll)
         cycle
      end if
      do i = 1, 3
         ia = shprs(off_pl+ii)%aosh1 + i - 1
         do j = 1, 4
            ja = shprs(off_pl+ii)%aosh2 + j - 1
            do k = 1, 4
               ka = shprs(off_ll+jj)%aosh1 + k - 1
               lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_ll+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,eplll(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eplll(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END DO


!$OMP DO SCHEDULE(DYNAMIC)
do ii = 1, ndd  ! (dd|dd) and co.
   sh1 = shprs(off_dd+ii)%sh1
   sh2 = shprs(off_dd+ii)%sh2
   do jj = 1, ii - 1  !   (dd|dd)
      sh3 = shprs(off_dd+jj)%sh1
      sh4 = shprs(off_dd+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                         & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_dd+ii)%schw * shprs(off_dd+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_dd+ii)%schw * shprs(off_dd+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_dd+ii,off_dd+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_dd+ii)%nzz, ik8) * int(shprs(off_dd+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_dd+ii,off_dd+jj,edddd,5,5,5,5)
      else
         call i2e_dddd(off_dd+ii,off_dd+jj,edddd)
      end if
      if (bench_rpq) call rpq_quartet(off_dd+ii,off_dd+jj,maxdmval,maxval(abs(edddd)),rpq_h)
      if (maxval(abs(edddd)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(edddd)
         cycle
      end if
      do i = 1, 5
         ia = shprs(off_dd+ii)%aosh1 + i - 1
         jmax = 5 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_dd+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dd+jj)%aosh1 + k - 1
               lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_dd+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,edddd(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,edddd(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, ndl   !   (dd|dl)
      sh3 = shprs(off_dl+jj)%sh1
      sh4 = shprs(off_dl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
               & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_dd+ii)%schw * shprs(off_dl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_dd+ii)%schw * shprs(off_dl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_dd+ii,off_dl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_dd+ii)%nzz, ik8) * int(shprs(off_dl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_dd+ii,off_dl+jj,edddl,5,5,5,4)
      else
         call i2e_dddl(off_dd+ii,off_dl+jj,edddl)
      end if
      if (bench_rpq) call rpq_quartet(off_dd+ii,off_dl+jj,maxdmval,maxval(abs(edddl)),rpq_h)
      if (maxval(abs(edddl)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(edddl)
         cycle
      end if
      do i = 1, 5
         ia = shprs(off_dd+ii)%aosh1 + i - 1
         jmax = 5 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_dd+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_dl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,edddl(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,edddl(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do 
   do jj = 1, nll   !   (dd|ll)
      sh3 = shprs(off_ll+jj)%sh1
      sh4 = shprs(off_ll+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                       & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_dd+ii)%schw * shprs(off_ll+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_dd+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_dd+ii,off_ll+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_dd+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_dd+ii,off_ll+jj,eddll,5,5,4,4)
      else
         call i2e_ddll(off_dd+ii,off_ll+jj,eddll)
      end if
      if (bench_rpq) call rpq_quartet(off_dd+ii,off_ll+jj,maxdmval,maxval(abs(eddll)),rpq_h)
      if (maxval(abs(eddll)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(eddll)
         cycle
      end if
      do i = 1, 5
         ia = shprs(off_dd+ii)%aosh1 + i - 1
         jmax = 5 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_dd+ii)%aosh2 + j - 1
            do k = 1, 4
               ka = shprs(off_ll+jj)%aosh1 + k - 1
               lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_ll+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,eddll(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,eddll(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END DO

!$OMP DO SCHEDULE(DYNAMIC)
do ii = 1, ndl  ! (dl|dl) and (dl|ll)
   sh1 = shprs(off_dl+ii)%sh1
   sh2 = shprs(off_dl+ii)%sh2
   do jj = 1, ii - 1  !   (dl|dl)
      sh3 = shprs(off_dl+jj)%sh1
      sh4 = shprs(off_dl+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                      & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_dl+ii)%schw * shprs(off_dl+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_dl+ii)%schw * shprs(off_dl+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_dl+ii,off_dl+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_dl+ii)%nzz, ik8) * int(shprs(off_dl+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_dl+ii,off_dl+jj,edldl,5,4,5,4)
      else
         call i2e_dldl(off_dl+ii,off_dl+jj,edldl)
      end if
      if (bench_rpq) call rpq_quartet(off_dl+ii,off_dl+jj,maxdmval,maxval(abs(edldl)),rpq_h)
      if (maxval(abs(edldl)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(edldl)
         cycle
      end if
      do i = 1, 5
         ia = shprs(off_dl+ii)%aosh1 + i - 1
         do j = 1, 4
            ja = shprs(off_dl+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_dl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,edldl(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,edldl(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
   do jj = 1, nll   !   (dl|ll)
      sh3 = shprs(off_ll+jj)%sh1
      sh4 = shprs(off_ll+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)), maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)), maxdm(ind2(sh1,sh4)), maxdm(ind2(sh2,sh3)),&
                       & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul, .25_dp * maxdmexch)
      if (shprs(off_dl+ii)%schw * shprs(off_ll+jj)%schw * maxdmval .lt. thr) then
         if (shprs(off_dl+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
         else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_dl+ii,off_ll+jj,rpq_n)
             cycle
         end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_dl+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_dl+ii,off_ll+jj,edlll,5,4,4,4)
      else
         call i2e_dlll(off_dl+ii,off_ll+jj,edlll)
      end if
      if (bench_rpq) call rpq_quartet(off_dl+ii,off_ll+jj,maxdmval,maxval(abs(edlll)),rpq_h)
      if (maxval(abs(edlll)) .lt. intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(edlll)
         cycle
      end if
      do i = 1, 5
         ia = shprs(off_dl+ii)%aosh1 + i - 1
         do j = 1, 4
            ja = shprs(off_dl+ii)%aosh2 + j - 1
            do k = 1, 4
               ka = shprs(off_ll+jj)%aosh1 + k - 1
               lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_ll+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,edlll(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,edlll(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END DO
!$OMP DO SCHEDULE(DYNAMIC)
do ii = 1, nll  ! (ll|ll)
   sh1 = shprs(off_ll+ii)%sh1
   sh2 = shprs(off_ll+ii)%sh2
   do jj = 1, ii - 1  !   (ll|ll)
      sh3 = shprs(off_ll+jj)%sh1
      sh4 = shprs(off_ll+jj)%sh2
      maxdmcoul = max(maxdm(ind2(sh1,sh2)),maxdm(ind2(sh3,sh4)))
      maxdmexch = max(maxdm(ind2(sh1,sh3)),maxdm(ind2(sh1,sh4)),maxdm(ind2(sh2,sh3)),&
                        & maxdm(ind2(sh2,sh4)))
      maxdmval = max(maxdmcoul,.25_dp*maxdmexch)
      if (shprs(off_ll+ii)%schw * shprs(off_ll+jj)%schw *maxdmval.lt.thr) then
          if (shprs(off_ll+ii)%schw * shprs(off_ll+jj)%schw .lt. thr) then
             cnt_exit = cnt_exit + 1
             exit  !cycle
          else
             cnt_rej = cnt_rej + 1
             if (bench_rpq) call rpq_rejected(off_ll+ii,off_ll+jj,rpq_n)
             cycle
          end if
      end if
      cnt_comp = cnt_comp + 1
      cnt_prim = cnt_prim + int(shprs(off_ll+ii)%nzz, ik8) * int(shprs(off_ll+jj)%nzz, ik8)
      if (bench_stub) then
         call stub_block(off_ll+ii,off_ll+jj,ellll,4,4,4,4)
      else
         call i2e_llll(off_ll+ii,off_ll+jj,ellll)
      end if
      if (bench_rpq) call rpq_quartet(off_ll+ii,off_ll+jj,maxdmval,maxval(abs(ellll)),rpq_h)
      if (maxval(abs(ellll)).lt.intthresh) then
         cnt_cut = cnt_cut + 1
         cycle
      end if
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(ellll)
         cycle
      end if
      do i = 1, 4
         ia = shprs(off_ll+ii)%aosh1 + i - 1
         jmax = 4 ; if (sh1 == sh2) jmax = i   ! one shell: lower triangle
         do j = 1, jmax
            ja = shprs(off_ll+ii)%aosh2 + j - 1
            do k = 1, 4
               ka = shprs(off_ll+jj)%aosh1 + k - 1
               lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
               do l = 1, lmax
                  la = shprs(off_ll+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,ellll(i,j,k,l))
                  if (bench_rpq) call rpq_integral(ia,ja,ka,la,p,ellll(i,j,k,l),rpq_e)
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END DO

!$OMP CRITICAL
f = f + .5_dp * (floc + transpose(floc))   ! symmetrise: see fold_integral_into_fock
if (bench_rpq) call rpq_add_local(rpq_h, rpq_n, rpq_e)   ! also frees them
!$OMP END CRITICAL
deallocate(floc)
!$OMP END PARALLEL
bench_checksum = bench_checksum + bench_sum
bench_counts = bench_counts + (/ cnt_exit, cnt_rej, cnt_comp, cnt_cut, cnt_prim /)
return

contains

pure subroutine fold_integral_into_fock(i1,j1,k1,l1,p1,f1,i2eval)
! Digestion: adds the contributions of one integral v = (i1 j1|k1 l1) from an
! off-diagonal shell quartet to the Fock contribution f1:
!    F(mu,nu) += sum_{lam,sig} P(lam,sig) [ (mu nu|lam sig) - 1/2 (mu lam|nu sig) ]
! summed over the (up to) eight index permutations of v.
! Halving v when i1 = j1 and again when k1 = l1 makes every integral stand
! for exactly eight permutations (in an off-diagonal quartet the bra and ket
! pairs always differ), so the same six updates serve every integral, with
! no tests on the indices. Each update adds the contribution to an element
! and to its transpose into one of the two; the caller symmetrises,
! F = (f1 + f1^T)/2. The integral may be passed in any of its permutations.
implicit none

integer, intent(in) :: i1, j1, k1, l1
real(dp),intent(in) :: p1(:,:), i2eval
real(dp),intent(inout) :: f1(:,:)

real(dp) :: v

v = i2eval
if (i1 == j1) v = .5_dp * v
if (k1 == l1) v = .5_dp * v
! Coulomb
f1(i1,j1) = f1(i1,j1) + 4._dp * p1(k1,l1) * v
f1(k1,l1) = f1(k1,l1) + 4._dp * p1(i1,j1) * v
! Exchange
f1(i1,k1) = f1(i1,k1) - p1(j1,l1) * v
f1(i1,l1) = f1(i1,l1) - p1(j1,k1) * v
f1(j1,k1) = f1(j1,k1) - p1(i1,l1) * v
f1(j1,l1) = f1(j1,l1) - p1(i1,k1) * v

end subroutine fold_integral_into_fock

end subroutine fock_build_non_diag_bench

