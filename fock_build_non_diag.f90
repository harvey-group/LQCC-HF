subroutine fock_build_non_diag(f,p,thr)
use constants; use molprops ; use omp_lib ; use s_sp_l_terms ; use shell_pairs ; use shell_details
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

!$OMP PARALLEL default(private) shared(maxdm,f,p,shprs,pprs, &
!$OMP      ind2,thr,nshellpairs,npairs_by_type,pair_idx,shells, &
!$OMP      nb,nss,nsp,nsd,nsl,npp,npd,npl,ndd,ndl,nll, &
!$OMP      off_ss,off_sp,off_sd,off_sl,off_pp,off_pd,off_pl,off_dd,off_dl,off_ll) 
allocate(floc(nb,nb))
floc = 0._dp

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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_ssss(off_ss+ii,off_ss+jj,essss)
      if (abs(essss).lt.intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      ka = shprs(off_ss+jj)%aosh1
      la = shprs(off_ss+jj)%aosh2
      call fold_integral_into_fock(ia,ja,ka,la,p,floc,essss)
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sssp(off_ss+ii,off_sp+jj,esssp)
      if (maxval(abs(esssp)) .lt. intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      ka = shprs(off_sp+jj)%aosh1
      do l = 1, 3
         la = shprs(off_sp+jj)%aosh2 + l - 1
         call fold_integral_into_fock(ia,ja,ka,la,p,floc,esssp(l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sssd(off_ss+ii,off_sd+jj,esssd)
      if (maxval(abs(esssd)) .lt. intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      ka = shprs(off_sd+jj)%aosh1
      do l = 1, 5
         la = shprs(off_sd+jj)%aosh2 + l - 1
         call fold_integral_into_fock(ia,ja,ka,la,p,floc,esssd(l))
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
            exit
         else
            cycle
         end if
      end if
      call i2e_sssl(off_ss+ii,off_sl+jj,esssl)
      if (maxval(abs(esssl)).lt.intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      ka = shprs(off_sl+jj)%aosh1
      do l = 1, 4
         la = shprs(off_sl+jj)%aosh2 + l - 1
         call fold_integral_into_fock(ia,ja,ka,la,p,floc,esssl(l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_sspl(off_ss+ii,off_pl+jj,esspl)
      if (maxval(abs(esspl)).lt.intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 3
         ka = shprs(off_pl+jj)%aosh1 + k - 1
         do l = 1, 4
            la = shprs(off_pl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esspl(k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sspp(off_ss+ii,off_pp+jj,esspp)
      if (maxval(abs(esspp)) .lt. intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 3
         ka = shprs(off_pp+jj)%aosh1 + k - 1
         lmax = 3 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
         do l = 1, lmax
            la = shprs(off_pp+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esspp(k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sspd(off_ss+ii,off_pd+jj,esspd)
      if (maxval(abs(esspd)).lt.intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 3
         ka = shprs(off_pd+jj)%aosh1 + k - 1
         do l = 1, 5
            la = shprs(off_pd+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esspd(k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_ssdd(off_ss+ii,off_dd+jj,essdd)
      if (maxval(abs(essdd)) .lt. intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 5
         ka = shprs(off_dd+jj)%aosh1 + k - 1
         lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
         do l = 1, lmax
            la = shprs(off_dd+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,essdd(k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_ssdl(off_ss+ii,off_dl+jj,essdl)
      if (maxval(abs(essdl)).lt.intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 5
         ka = shprs(off_dl+jj)%aosh1 + k - 1
         do l = 1, 4
            la = shprs(off_dl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,essdl(k,l))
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
            exit
         else
            cycle
         end if
      end if
      call i2e_ssll(off_ss+ii,off_ll+jj,essll)
      if (maxval(abs(essll)).lt.intthresh) cycle
      ia = shprs(off_ss+ii)%aosh1
      ja = shprs(off_ss+ii)%aosh2
      do k = 1, 4
         ka = shprs(off_ll+jj)%aosh1 + k - 1
         lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
         do l = 1, lmax
            la = shprs(off_ll+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,essll(k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_spsp(off_sp+ii,off_sp+jj,espsp)
      if (maxval(abs(espsp)).lt.intthresh) cycle
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         ka = shprs(off_sp+jj)%aosh1
         do l = 1, 3
            la = shprs(off_sp+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,espsp(j,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_spsd(off_sp+ii,off_sd+jj,espsd)
      if (maxval(abs(espsd)).lt.intthresh) cycle
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         ka = shprs(off_sd+jj)%aosh1
         do l = 1, 5
            la = shprs(off_sd+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,espsd(j,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_spsl(off_sp+ii,off_sl+jj,espsl)
      if (maxval(abs(espsl)).lt.intthresh) cycle
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         ka = shprs(off_sl+jj)%aosh1
         do l = 1, 4
            la = shprs(off_sl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,espsl(j,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sppp(off_sp+ii,off_pp+jj,esppp)
      if (maxval(abs(esppp)).lt.intthresh) cycle
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pp+jj)%aosh1 + k - 1
            lmax = 3 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_pp+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esppp(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sppd(off_sp+ii,off_pd+jj,esppd)
      if (maxval(abs(esppd)).lt.intthresh) cycle
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pd+jj)%aosh1 + k - 1
            do l = 1, 5
               la = shprs(off_pd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esppd(j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_sppl(off_sp+ii,off_pl+jj,esppl)
      if (maxval(abs(esppl)).lt.intthresh) cycle
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_pl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esppl(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_spdd(off_sp+ii,off_dd+jj,espdd)
      if (maxval(abs(espdd)).lt.intthresh) cycle
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dd+jj)%aosh1 + k - 1
            lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_dd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,espdd(j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_spdl(off_sp+ii,off_dl+jj,espdl)
      if (maxval(abs(espdl)).lt.intthresh) cycle
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_dl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,espdl(j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_spll(off_sp+ii,off_ll+jj,espll)
      if (maxval(abs(espll)).lt.intthresh) cycle
      ia = shprs(off_sp+ii)%aosh1
      do j = 1, 3
         ja = shprs(off_sp+ii)%aosh2 + j - 1
         do k = 1, 4
            ka = shprs(off_ll+jj)%aosh1 + k - 1
            lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_ll+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,espll(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sdsd(off_sd+ii,off_sd+jj,esdsd)
      if (maxval(abs(esdsd)).lt.intthresh) cycle
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         ka = shprs(off_sd+jj)%aosh1
         do l = 1, 5
            la = shprs(off_sd+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdsd(j,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sdsl(off_sd+ii,off_sl+jj,esdsl)
      if (maxval(abs(esdsl)) .lt. intthresh) cycle
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         ka = shprs(off_sl+jj)%aosh1
         do l = 1, 4
            la = shprs(off_sl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdsl(j,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sdpp(off_sd+ii,off_pp+jj,esdpp)
      if (maxval(abs(esdpp)) .lt. intthresh) cycle
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pp+jj)%aosh1 + k - 1
            lmax = 3 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_pp+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdpp(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sdpd(off_sd+ii,off_pd+jj,esdpd)
      if (maxval(abs(esdpd)) .lt. intthresh) cycle
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pd+jj)%aosh1 + k - 1
            do l = 1, 5
               la = shprs(off_pd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdpd(j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_sdpl(off_sd+ii,off_pl+jj,esdpl)
      if (maxval(abs(esdpl)).lt.intthresh) cycle
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_pl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdpl(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sddd(off_sd+ii,off_dd+jj,esddd)
      if (maxval(abs(esddd)) .lt. intthresh) cycle
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dd+jj)%aosh1 + k - 1
            lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_dd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esddd(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
     call i2e_sddl(off_sd+ii,off_dl+jj,esddl)
     if (maxval(abs(esddl)).lt.intthresh) cycle
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_dl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esddl(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
     call i2e_sdll(off_sd+ii,off_ll+jj,esdll)
     if (maxval(abs(esdll)) .lt. intthresh) cycle
      ia = shprs(off_sd+ii)%aosh1
      do j = 1, 5
         ja = shprs(off_sd+ii)%aosh2 + j - 1
         do k = 1, 4
            ka = shprs(off_ll+jj)%aosh1 + k - 1
            lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_ll+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esdll(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_slsl(off_sl+ii,off_sl+jj,eslsl)
      if (maxval(abs(eslsl)) .lt. intthresh) cycle
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         ka = shprs(off_sl+jj)%aosh1
         do l = 1, 4
            la = shprs(off_sl+jj)%aosh2 + l - 1
            call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslsl(j,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_slpp(off_sl+ii,off_pp+jj,eslpp)
      if (maxval(abs(eslpp)).lt.intthresh) cycle
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pp+jj)%aosh1 + k - 1
            lmax = 3 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_pp+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslpp(j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_slpd(off_sl+ii,off_pd+jj,eslpd)
      if (maxval(abs(eslpd)) .lt. intthresh) cycle
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pd+jj)%aosh1 + k - 1
            do l = 1, 5
               la = shprs(off_pd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslpd(j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_slpl(off_sl+ii,off_pl+jj,eslpl)
      if (maxval(abs(eslpl)).lt.intthresh) cycle
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 3
            ka = shprs(off_pl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_pl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslpl(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sldd(off_sl+ii,off_dd+jj,esldd)
      if (maxval(abs(esldd)) .lt. intthresh) cycle
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dd+jj)%aosh1 + k - 1
            lmax = 5 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_dd+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esldd(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_sldl(off_sl+ii,off_dl+jj,esldl)
      if (maxval(abs(esldl)).lt.intthresh) cycle
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 5
            ka = shprs(off_dl+jj)%aosh1 + k - 1
            do l = 1, 4
               la = shprs(off_dl+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,esldl(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_slll(off_sl+ii,off_ll+jj,eslll)
      if (maxval(abs(eslll)).lt.intthresh) cycle
      ia = shprs(off_sl+ii)%aosh1
      do j = 1, 4
         ja = shprs(off_sl+ii)%aosh2 + j - 1
         do k = 1, 4
            ka = shprs(off_ll+jj)%aosh1 + k - 1
            lmax = 4 ; if (sh3 == sh4) lmax = k   ! one shell: lower triangle
            do l = 1, lmax
               la = shprs(off_ll+jj)%aosh2 + l - 1
               call fold_integral_into_fock(ia,ja,ka,la,p,floc,eslll(j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_pppp(off_pp+ii,off_pp+jj,epppp)
      if (maxval(abs(epppp)) .lt. intthresh) cycle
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_pppd(off_pp+ii,off_pd+jj,epppd)
      if (maxval(abs(epppd)).lt.intthresh) cycle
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
             exit
         else
             cycle
         end if
      end if
      call i2e_pppl(off_pp+ii,off_pl+jj,epppl)
      if (maxval(abs(epppl)).lt.intthresh) cycle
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_ppdd(off_pp+ii,off_dd+jj,eppdd)
      if (maxval(abs(eppdd)).lt.intthresh) cycle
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
             exit
         else
             cycle
         end if
      end if
      call i2e_ppdl(off_pp+ii,off_dl+jj,eppdl)
      if (maxval(abs(eppdl)).lt.intthresh) cycle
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
             exit
         else
             cycle
         end if
      end if
      call i2e_ppll(off_pp+ii,off_ll+jj,eppll)
      if (maxval(abs(eppll)).lt.intthresh) cycle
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_pdpd(off_pd+ii,off_pd+jj,epdpd)
      if (maxval(abs(epdpd)) .lt. intthresh) cycle
      do i = 1, 3
         ia = shprs(off_pd+ii)%aosh1 + i - 1
         do j = 1, 5
            ja = shprs(off_pd+ii)%aosh2 + j - 1
            do k = 1, 3
               ka = shprs(off_pd+jj)%aosh1 + k - 1
               do l = 1, 5
                  la = shprs(off_pd+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epdpd(i,j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_pdpl(off_pd+ii,off_pl+jj,epdpl)
      if (maxval(abs(epdpl)).lt.intthresh) cycle
      do i = 1, 3
         ia = shprs(off_pd+ii)%aosh1 + i - 1
         do j = 1, 5
            ja = shprs(off_pd+ii)%aosh2 + j - 1
            do k = 1, 3
               ka = shprs(off_pl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_pl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epdpl(i,j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_pddd(off_pd+ii,off_dd+jj,epddd)
      if (maxval(abs(epddd)).lt.intthresh) cycle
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
             exit
         else
             cycle
         end if
      end if
      call i2e_pddl(off_pd+ii,off_dl+jj,epddl)
      if (maxval(abs(epddl)).lt.intthresh) cycle
      do i = 1, 3
         ia = shprs(off_pd+ii)%aosh1 + i - 1
         do j = 1, 5
            ja = shprs(off_pd+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_dl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epddl(i,j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_pdll(off_pd+ii,off_ll+jj,epdll)
      if (maxval(abs(epdll)).lt.intthresh) cycle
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
             exit
         else
             cycle
         end if
      end if
      call i2e_plpl(off_pl+ii,off_pl+jj,eplpl)
      if (maxval(abs(eplpl)).lt.intthresh) cycle
      do i = 1, 3
         ia = shprs(off_pl+ii)%aosh1 + i - 1
         do j = 1, 4
            ja = shprs(off_pl+ii)%aosh2 + j - 1
            do k = 1, 3
               ka = shprs(off_pl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_pl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,eplpl(i,j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_pldd(off_pl+ii,off_dd+jj,epldd)
      if (maxval(abs(epldd)).lt.intthresh) cycle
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
             exit
         else
             cycle
         end if
      end if
      call i2e_pldl(off_pl+ii,off_dl+jj,epldl)
      if (maxval(abs(epldl)).lt.intthresh) cycle
      do i = 1, 3
         ia = shprs(off_pl+ii)%aosh1 + i - 1
         do j = 1, 4
            ja = shprs(off_pl+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_dl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,epldl(i,j,k,l))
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
             exit
         else
             cycle
         end if
      end if
      call i2e_plll(off_pl+ii,off_ll+jj,eplll)
      if (maxval(abs(eplll)).lt.intthresh) cycle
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_dddd(off_dd+ii,off_dd+jj,edddd)
      if (maxval(abs(edddd)).lt.intthresh) cycle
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_dddl(off_dd+ii,off_dl+jj,edddl)
      if (maxval(abs(edddl)).lt.intthresh) cycle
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_ddll(off_dd+ii,off_ll+jj,eddll)
      if (maxval(abs(eddll)).lt.intthresh) cycle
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_dldl(off_dl+ii,off_dl+jj,edldl)
      if (maxval(abs(edldl)) .lt. intthresh) cycle
      do i = 1, 5
         ia = shprs(off_dl+ii)%aosh1 + i - 1
         do j = 1, 4
            ja = shprs(off_dl+ii)%aosh2 + j - 1
            do k = 1, 5
               ka = shprs(off_dl+jj)%aosh1 + k - 1
               do l = 1, 4
                  la = shprs(off_dl+jj)%aosh2 + l - 1
                  call fold_integral_into_fock(ia,ja,ka,la,p,floc,edldl(i,j,k,l))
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
             exit  !cycle
         else
             cycle
         end if
      end if
      call i2e_dlll(off_dl+ii,off_ll+jj,edlll)
      if (maxval(abs(edlll)) .lt. intthresh) cycle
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
             exit  !cycle
          else
             cycle
          end if
      end if
      call i2e_llll(off_ll+ii,off_ll+jj,ellll)
      if (maxval(abs(ellll)).lt.intthresh) cycle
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
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END DO

!$OMP CRITICAL
f = f + .5_dp * (floc + transpose(floc))   ! symmetrise: see fold_integral_into_fock
!$OMP END CRITICAL
deallocate(floc)
!$OMP END PARALLEL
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

end subroutine fock_build_non_diag

