subroutine cmpt2e()
use constants; use molprops ; use shell_pairs
use s_sp_l_terms; use s_d_l_terms ; use s_p_d_terms ; use mixed_s_p_d_l_terms
use shell_details
implicit none

! Local aliases for per-type pair counts and offsets into unified shprs
integer :: nss, nsp, nsd, nsl, npp, npd, npl, ndd, ndl, nll
integer :: off_ss, off_sp, off_sd, off_sl, off_pp, off_pd, off_pl, off_dd, off_dl, off_ll

integer :: ao1, ao2, ao3, ao4, nschw
integer :: ii, jj, i, j, k, l, ij, kl
integer :: lij, lkl, lijkl
integer :: nsigss, nsigsp, nsigpp, nsigsd, nsigsl, nsigpd, nsigpl, nsigdd, nsigdl, nsigll

real(dp) :: essss, esssp(3), esspp(3,3), espsp(3,3), esppp(3,3,3), epppp(3,3,3,3)
real(dp) :: esssl(4), eslsl(4,4), essll(4,4), eslll(4,4,4), ellll(4,4,4,4)
real(dp) :: esssd(5), essdd(5,5), esdsd(5,5), esddd(5,5,5), edddd(5,5,5,5)
real(dp) :: esspd(3,5), espsd(3,5), esppd(3,3,5), esdpp(5,3,3)
real(dp) :: espdd(3,5,5), esdpd(5,3,5)
real(dp) :: epppd(3,3,3,5), eppdd(3,3,5,5), epdpd(3,5,3,5), epddd(3,5,5,5)
real(dp) :: epppl(3,3,3,4), eplpl(3,4,3,4), eppll(3,3,4,4), eplll(3,4,4,4)
real(dp) :: esspl(3,4), espsl(3,4), espll(3,4,4), eslpl(4,3,4)
real(dp) :: esppl(3,3,4), eslpp(4,3,3), epdll(3,5,4,4), epldl(3,4,5,4)
real(dp) :: esdpl(5,3,4), eslpd(4,3,5), espdl(3,5,4), epdpl(3,5,3,4)
real(dp) :: essdl(5,4), esdsl(5,4), esddl(5,5,4), esldd(4,5,5), epddl(3,5,5,4)
real(dp) :: esdll(5,4,4), esldl(4,5,4), epldd(3,4,5,5), eppdl(3,3,5,4)
real(dp) :: edddl(5,5,5,4), eddll(5,5,4,4), edldl(5,4,5,4), edlll(5,4,4,4)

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

! This subroutine manages computation of the two-=electron integrals 
! To do this, we make several classes of shell pairs and pairs of pairs, based on:
!  * their angular momentum s, p, d, l
!  * whether the bra or ket pairs are 'diagonal' i.e. involve the same shell
!  * whether the bra and ket pair and the same
! Each unique integral is stored in the eightfold-packed array eri (see
!   save_abcd_integral); an integral computed twice simply overwrites itself.
! Order of funcs, bra/kets: s, p, d, l, |ss), |sp), |sd), |sl), |pp), |pd), |pl), |dd), |dl), |ll)
! The diagonal quartets (bra pair = ket pair) were stored by cmpt2e_diag;
! here we loop over the off-diagonal ones. eri was allocated by allocate_eri.
!
! OpenMP: each block's loop over bra pairs (ii) is shared out between the
! threads. Different shell quartets hold different AO quartets, so no two
! threads ever write the same slot of eri; the count of screened quartets
! (nschw) is summed over the threads by the REDUCTION clause.

! Diagonal (Schwartz) integrals and bounds are already computed and
! stored by cmpt2e_diag.  All pairs in shprs(:) have already passed
! the shell-pair cutoff (Q_ab * Q_max >= intthresh), so nsigXX = nXX.
nsigss = nss ; nsigsp = nsp ; nsigsd = nsd ; nsigsl = nsl
nsigpp = npp ; nsigpd = npd ; nsigpl = npl
nsigdd = ndd ; nsigdl = ndl ; nsigll = nll

write (9,*) "Significant / Total  number of each type of shell pairs:"
write (9,'(A,I8,"/",I8,A,I8,"/",I8)') "  SS: ",nsigss,nss,"   SP: ",nsigsp,nsp
write (9,'(A,I8,"/",I8,A,I8,"/",I8)') "  SD: ",nsigsd,nsd,"   SL: ",nsigsl,nsl
write (9,'(A,I8,"/",I8,A,I8,"/",I8)') "  PP: ",nsigpp,npp,"   PD: ",nsigpd,npd
write (9,'(A,I8,"/",I8,A,I8,"/",I8)') "  PL: ",nsigpl,npl,"   DD: ",nsigdd,ndd
write (9,'(A,I8,"/",I8,A,I8,"/",I8)') "  DL: ",nsigdl,ndl,"   LL: ",nsigll,nll
flush(9)
write (9,*)
write (9,*) "Type of shell quadruples, Total number, n. based on sig, number screened"

! Now calculate them.
! Start with (ss|ss)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, essss)
do ii=2,nss
   ao1=shprs(off_ss+ii)%aosh1
   ao2=shprs(off_ss+ii)%aosh2
   do jj=1,ii-1
      ao3=shprs(off_ss+jj)%aosh1
      ao4=shprs(off_ss+jj)%aosh2
      if ((shprs(off_ss+ii)%schw * shprs(off_ss+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_ssss(off_ss+ii,off_ss+jj,essss)
      if (abs(essss).gt.intthresh) then
         call save_abcd_integral(ao1,ao2,ao3,ao4,essss)
      end if
   end do
end do
!$OMP END PARALLEL DO
if (nss.gt.0) then
   write (9,'(A,3I12)') "(ss|ss)",nss*(nss-1)/2,nsigss*(nsigss-1)/2,nschw
end if

nschw=0
! Then (ss|sp)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esssp)
do ii=1,nss
   ao1=shprs(off_ss+ii)%aosh1
   ao2=shprs(off_ss+ii)%aosh2
   do jj=1,nsp
      ao3=shprs(off_sp+jj)%aosh1
      ao4=shprs(off_sp+jj)%aosh2
      if ((shprs(off_ss+ii)%schw * shprs(off_sp+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sssp(off_ss+ii,off_sp+jj,esssp)
      do i=1,3
         if (abs(esssp(i)).gt.intthresh) then
            call save_abcd_integral(ao1,ao2,ao3,ao4+i-1,esssp(i))
         end if
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nss*nsp.gt.0) then
   write (9,'(A,3I12)') "(ss|sp)",nss*nsp,nsigss*nsigsp,nschw
end if

! Then (ss|sd)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esssd)
do ii=1,nss
   ao1=shprs(off_ss+ii)%aosh1
   ao2=shprs(off_ss+ii)%aosh2
   do jj=1,nsd
      ao3=shprs(off_sd+jj)%aosh1
      ao4=shprs(off_sd+jj)%aosh2
      if ((shprs(off_ss+ii)%schw * shprs(off_sd+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sssd(off_ss+ii,off_sd+jj,esssd)
      do i=1,5
         if (abs(esssd(i)).gt.intthresh) then
            call save_abcd_integral(ao1,ao2,ao3,ao4+i-1,esssd(i))
         end if
      end do
   end do
end do
!$OMP END PARALLEL DO
if(nss*nsd.gt.0) then
   write (9,'(A,3I12)') "(ss|sd)",nss*nsd,nsigss*nsigsd,nschw
end if

! Then (ss|sl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esssl)
do ii=1,nss
   ao1=shprs(off_ss+ii)%aosh1
   ao2=shprs(off_ss+ii)%aosh2
   do jj=1,nsl
      ao3=shprs(off_sl+jj)%aosh1
      ao4=shprs(off_sl+jj)%aosh2
      if ((shprs(off_ss+ii)%schw * shprs(off_sl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sssl(off_ss+ii,off_sl+jj,esssl)
      do i=1,4
         if (abs(esssl(i)).gt.intthresh) then
            call save_abcd_integral(ao1,ao2,ao3,ao4+i-1,esssl(i))
         end if
      end do
   end do
end do
!$OMP END PARALLEL DO
if(nss*nsl.gt.0) then
   write (9,'(A,3I12)') "(ss|sl)",nss*nsl,nsigss*nsigsl,nschw
end if

! Then (ss|pp), which can be (ab|cd) or (aa|bc) or (ab|cc) or (aa|cc)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esspp)
do ii=1,nss
   ao1=shprs(off_ss+ii)%aosh1
   ao2=shprs(off_ss+ii)%aosh2
   do jj=1,npp 
      ao3=shprs(off_pp+jj)%aosh1
      ao4=shprs(off_pp+jj)%aosh2
      if ((shprs(off_ss+ii)%schw * shprs(off_pp+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sspp(off_ss+ii,off_pp+jj,esspp)
      do i=1,3
         do j=1,3
            if ((ao3.eq.ao4).and.(j.gt.i)) cycle
            if (abs(esspp(i,j)).gt.intthresh) then
               call save_abcd_integral(ao1,ao2,ao3+i-1,ao4+j-1,esspp(i,j))
            end if
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if(nss*npp.gt.0) then
   write (9,'(A,3I12)') "(ss|pp)",nss*npp,nsigss*nsigpp,nschw
end if

! (ss|pd)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esspd)
do ii = 1, nss
   ao1 = shprs(off_ss+ii)%aosh1
   ao2 = shprs(off_ss+ii)%aosh2
   do jj = 1, npd
      ao3 = shprs(off_pd+jj)%aosh1
      ao4 = shprs(off_pd+jj)%aosh2
      if ((shprs(off_ss+ii)%schw * shprs(off_pd+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_sspd(off_ss+ii,off_pd+jj,esspd)
      do i = 1, 3
         do j = 1, 5
            if (abs(esspd(i,j)).gt.intthresh) then
               call save_abcd_integral(ao1,ao2,ao3+i-1,ao4+j-1,esspd(i,j))
            end if
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nss * npd .gt. 0) then
   write (9,'(A,3I12)') "(ss|pd)", nss * npd, nsigss * nsigpd, nschw
end if

! Then (ss|pl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esspl)
do ii=1,nss
  ao1=shprs(off_ss+ii)%aosh1
  ao2=shprs(off_ss+ii)%aosh2
  do jj=1,npl
    ao3=shprs(off_pl+jj)%aosh1
    ao4=shprs(off_pl+jj)%aosh2
    if ((shprs(off_ss+ii)%schw*shprs(off_pl+jj)%schw).lt.intthresh) then
      nschw=nschw+1
      cycle
    end if
    call i2e_sspl(off_ss+ii,off_pl+jj,esspl)
    do i=1,3
      do j=1,4
        if (abs(esspl(i,j)).gt.intthresh) then
          call save_abcd_integral(ao1,ao2,ao3+i-1,ao4+j-1,esspl(i,j))
        end if
      end do
    end do
  end do
end do
!$OMP END PARALLEL DO
if(nss*npl.gt.0) then
  write (9,'(A,3I12)') "(ss|pl)",nss*npl,nsigss*nsigpl,nschw
end if

! Then (ss|dd)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, essdd)
do ii = 1, nss
   ao1 = shprs(off_ss+ii)%aosh1
   ao2 = shprs(off_ss+ii)%aosh2
   do jj = 1, ndd
      ao3 = shprs(off_dd+jj)%aosh1
      ao4 = shprs(off_dd+jj)%aosh2
      if ((shprs(off_ss+ii)%schw * shprs(off_dd+jj)%schw) .lt. intthresh) then
         nschw=nschw+1
         cycle
       end if
       call i2e_ssdd(off_ss+ii,off_dd+jj,essdd)
       if (ao3.eq.ao4) then
          do i=1,5
             do j=1,i
                if (abs(essdd(i,j)).gt.intthresh) then
                   call save_abcd_integral(ao1,ao2,ao3+i-1,ao4+j-1,essdd(i,j))
                end if
             end do
          end do
       else
          do i=1,5
             do j=1,5
                if (abs(essdd(i,j)).gt.intthresh) then
                   call save_abcd_integral(ao1,ao2,ao3+i-1,ao4+j-1,essdd(i,j))
                end if
             end do
          end do
       end if
   end do
end do
!$OMP END PARALLEL DO
if (nss*ndd.gt.0) then
   write (9,'(A,3I12)') "(ss|dd)", nss * ndd, nsigss * nsigdd, nschw
end if

! Then (ss|dl)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, essdl)
do ii = 1, nss
   ao1 = shprs(off_ss+ii)%aosh1
   ao2 = shprs(off_ss+ii)%aosh2
   do jj = 1, ndl
      ao3 = shprs(off_dl+jj)%aosh1
      ao4 = shprs(off_dl+jj)%aosh2
      if ((shprs(off_ss+ii)%schw*shprs(off_dl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_ssdl(off_ss+ii,off_dl+jj,essdl)
      do i=1,5
         do j=1,4
            if (abs(essdl(i,j)).gt.intthresh) then
               call save_abcd_integral(ao1,ao2,ao3+i-1,ao4+j-1,essdl(i,j))
            end if
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nss*ndl.gt.0) then
   write (9,'(A,3I12)') "(ss|dl)",nss*ndl,nsigss*nsigdl,nschw
end if

! Then (ss|ll)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, essll)
do ii=1,nss
   ao1=shprs(off_ss+ii)%aosh1
   ao2=shprs(off_ss+ii)%aosh2
   do jj=1,nll
      ao3=shprs(off_ll+jj)%aosh1
      ao4=shprs(off_ll+jj)%aosh2
      if ((shprs(off_ss+ii)%schw*shprs(off_ll+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_ssll(off_ss+ii,off_ll+jj,essll)
      if (ao3.eq.ao4) then
         do i=1,4
            do j=1,i
               if (abs(essll(i,j)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2,ao3+i-1,ao4+j-1,essll(i,j))
               end if
            end do
         end do
      else
         do i=1,4
            do j=1,4
               if (abs(essll(i,j)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2,ao3+i-1,ao4+j-1,essll(i,j))
               end if
            end do
         end do
      end if
   end do
end do
!$OMP END PARALLEL DO
if (nss*nll.gt.0) then
  write (9,'(A,3I12)') "(ss|ll)",nss*nll,nsigss*nsigll,nschw
end if

! Then (sp|sp)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, espsp)
do ii=2,nsp
   ao1=shprs(off_sp+ii)%aosh1
   ao2=shprs(off_sp+ii)%aosh2
   do jj=1,ii-1
      ao3=shprs(off_sp+jj)%aosh1
      ao4=shprs(off_sp+jj)%aosh2
      if ((shprs(off_sp+ii)%schw * shprs(off_sp+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_spsp(off_sp+ii,off_sp+jj,espsp)
      do i=1,3
         do j=1,3
            if (abs(espsp(i,j)).gt.intthresh) then
               call save_abcd_integral(ao1,ao2+i-1,ao3,ao4+j-1,espsp(i,j))
            end if
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsp.gt.0) then
   write (9,'(A,3I12)') "(sp|sp)",nsp*(nsp-1)/2,nsigsp*(nsigsp-1)/2,nschw
end if

! (sp|sd)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, espsd)
do ii = 1, nsp
   ao1 = shprs(off_sp+ii)%aosh1
   ao2 = shprs(off_sp+ii)%aosh2
   do jj = 1, nsd 
      ao3 = shprs(off_sd+jj)%aosh1
      ao4 = shprs(off_sd+jj)%aosh2
      if ((shprs(off_sp+ii)%schw * shprs(off_sd+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_spsd(off_sp+ii,off_sd+jj,espsd)
      do i=1,3
         do j=1,5
            if (abs(espsd(i,j)).gt.intthresh) then
               call save_abcd_integral(ao1,ao2+i-1,ao3,ao4+j-1,espsd(i,j))
            end if
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsp * nsd .gt. 0) then
   write (9,'(A,3I12)') "(sp|sd)",nsp*nsd, nsigsp * nsigsd, nschw
end if

! (sp|sl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, espsl)
do ii = 1, nsp
   ao1 = shprs(off_sp+ii)%aosh1
   ao2 = shprs(off_sp+ii)%aosh2
   do jj = 1, nsl
      ao3 = shprs(off_sl+jj)%aosh1
      ao4 = shprs(off_sl+jj)%aosh2
      if ((shprs(off_sp+ii)%schw * shprs(off_sl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_spsl(off_sp+ii,off_sl+jj,espsl)
      do i=1,3
         do j=1,4
            if (abs(espsl(i,j)).gt.intthresh) then
               call save_abcd_integral(ao1,ao2+i-1,ao3,ao4+j-1,espsl(i,j))
            end if
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsp*nsl.gt.0) then
   write (9,'(A,3I12)') "(sp|sl)",nsp*nsl,nsigsp*nsigsl,nschw
end if

! Then (sp|pp)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esppp)
do ii = 1, nsp
   ao1 = shprs(off_sp+ii)%aosh1
   ao2 = shprs(off_sp+ii)%aosh2
   do jj = 1, npp 
      ao3 = shprs(off_pp+jj)%aosh1
      ao4 = shprs(off_pp+jj)%aosh2
      if ((shprs(off_sp+ii)%schw * shprs(off_pp+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sppp(off_sp+ii,off_pp+jj,esppp)
      do l=1,3
         do k=1,3
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,3
               if (abs(esppp(j,k,l)).gt.intthresh) then 
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,esppp(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsp*npp.gt.0) then
  write (9,'(A,3I12)') "(sp|pp)",nsp*npp,nsigsp*nsigpp,nschw
end if

! (sp|pd)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esppd)
do ii = 1, nsp
   ao1 = shprs(off_sp+ii)%aosh1
   ao2 = shprs(off_sp+ii)%aosh2
   do jj = 1, npd
      ao3 = shprs(off_pd+jj)%aosh1
      ao4 = shprs(off_pd+jj)%aosh2
      if ((shprs(off_sp+ii)%schw * shprs(off_pd+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sppd(off_sp+ii,off_pd+jj,esppd)
      do l = 1, 5
         do k = 1, 3
            do j = 1, 3
               if (abs(esppd(j,k,l)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,esppd(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsp*npd.gt.0) then
   write (9,'(A,3I12)') "(sp|pd)",nsp*npd,nsigsp*nsigpd,nschw
end if

! (sp|pl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esppl)
do ii = 1, nsp
   ao1 = shprs(off_sp+ii)%aosh1
   ao2 = shprs(off_sp+ii)%aosh2
   do jj = 1, npl
      ao3 = shprs(off_pl+jj)%aosh1
      ao4 = shprs(off_pl+jj)%aosh2
      if ((shprs(off_sp+ii)%schw * shprs(off_pl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sppl(off_sp+ii,off_pl+jj,esppl)
      do k=1,4
         do j=1,3
            do i=1,3
               if (abs(esppl(i,j,k)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+i-1,ao3+j-1,ao4+k-1,esppl(i,j,k))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsp*npl.gt.0) then
   write (9,'(A,3I12)') "(sp|pl)",nsp*npl,nsigsp*nsigpl,nschw
end if

! and (sp|dd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, espdd)
do ii = 1, nsp
   ao1 = shprs(off_sp+ii)%aosh1
   ao2 = shprs(off_sp+ii)%aosh2
   do jj = 1, ndd
      ao3 = shprs(off_dd+jj)%aosh1
      ao4 = shprs(off_dd+jj)%aosh2
      if ((shprs(off_sp+ii)%schw * shprs(off_dd+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_spdd(off_sp+ii,off_dd+jj,espdd)
      do l = 1, 5
         do k = 1, 5
            if ((ao3.eq.ao4) .and. (k.gt.l)) cycle
            do j = 1, 3
               if (abs(espdd(j,k,l)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,espdd(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsp*ndd.gt.0) then
  write (9,'(A,3I12)') "(sp|dd)",nsp*ndd,nsigsp*nsigdd,nschw
end if

! (sp|dl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, espdl)
do ii = 1, nsp
   ao1 = shprs(off_sp+ii)%aosh1
   ao2 = shprs(off_sp+ii)%aosh2
   do jj = 1, ndl
      ao3 = shprs(off_dl+jj)%aosh1
      ao4 = shprs(off_dl+jj)%aosh2
      if ((shprs(off_sp+ii)%schw * shprs(off_dl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle 
      end if      
      call i2e_spdl(off_sp+ii,off_dl+jj,espdl)
      do k=1,4
         do j=1,5
            if ((ao3.eq.ao4).and.(j.gt.k)) cycle
            do i=1,3
               if (abs(espdl(i,j,k)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+i-1,ao3+j-1,ao4+k-1,espdl(i,j,k))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsp*ndl.gt.0) then
   write (9,'(A,3I12)') "(sp|dl)",nsp*ndl,nsigsp*nsigdl,nschw
end if

! (sp|ll)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, espll)
do ii = 1, nsp
   ao1 = shprs(off_sp+ii)%aosh1
   ao2 = shprs(off_sp+ii)%aosh2
   do jj = 1, nll
      ao3 = shprs(off_ll+jj)%aosh1
      ao4 = shprs(off_ll+jj)%aosh2
      if ((shprs(off_sp+ii)%schw * shprs(off_ll+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_spll(off_sp+ii,off_ll+jj,espll)
      do k=1,4
         do j=1,4
            if ((ao3.eq.ao4).and.(j.gt.k)) cycle
            do i=1,3
               if (abs(espll(i,j,k)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+i-1,ao3+j-1,ao4+k-1,espll(i,j,k))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsp*nll.gt.0) then
   write (9,'(A,3I12)') "(sp|ll)",nsp*nll,nsigsp*nsigll,nschw
end if

! Then (sd|sd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esdsd)
do ii = 2, nsd
   ao1 = shprs(off_sd+ii)%aosh1
   ao2 = shprs(off_sd+ii)%aosh2
   do jj = 1, ii-1
      ao3 = shprs(off_sd+jj)%aosh1
      ao4 = shprs(off_sd+jj)%aosh2
      if ((shprs(off_sd+ii)%schw*shprs(off_sd+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_sdsd(off_sd+ii,off_sd+jj,esdsd)
      do l=1,5
         do j=1,5
            if (abs(esdsd(j,l)).gt.intthresh) then
               call save_abcd_integral(ao1,ao2+j-1,ao3,ao4+l-1,esdsd(j,l))
            end if
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsd.gt.0) then
   write (9,'(A,3I12)') "(sd|sd)",nsd*(nsd-1)/2,nsigsd*(nsigsd-1)/2,nschw
end if

! Then (sd|sl)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esdsl)
do ii = 1, nsd
   ao1 = shprs(off_sd+ii)%aosh1
   ao2 = shprs(off_sd+ii)%aosh2
   do jj = 1, nsl 
      ao3 = shprs(off_sl+jj)%aosh1
      ao4 = shprs(off_sl+jj)%aosh2
      if ((shprs(off_sd+ii)%schw*shprs(off_sl+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_sdsl(off_sd+ii,off_sl+jj,esdsl)
      do l=1,4
         do j=1,5
            if (abs(esdsl(j,l)).gt.intthresh) then
               call save_abcd_integral(ao1,ao2+j-1,ao3,ao4+l-1,esdsl(j,l))
            end if
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsd*nsl.gt.0) then
   write (9,'(A,3I12)') "(sd|sl)",nsd*nsl,nsigsd*nsigsl,nschw
end if

! (sd|pp)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esdpp)
do ii = 1, nsd
   ao1 = shprs(off_sd+ii)%aosh1
   ao2 = shprs(off_sd+ii)%aosh2
   do jj = 1, npp
      ao3 = shprs(off_pp+jj)%aosh1
      ao4 = shprs(off_pp+jj)%aosh2
      if ((shprs(off_sd+ii)%schw * shprs(off_pp+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sdpp(off_sd+ii,off_pp+jj,esdpp)
      do l = 1, 3
         do k = 1, 3
            if ((ao3.eq.ao4) .and. (k.gt.l)) cycle
            do j = 1, 5
               if (abs(esdpp(j,k,l)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,esdpp(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsd*npp.gt.0) then
  write (9,'(A,3I12)') "(sd|pp)",nsd*npp,nsigsd*nsigpp,nschw
end if

! (sd|pd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esdpd)
do ii = 1, nsd
   ao1 = shprs(off_sd+ii)%aosh1
   ao2 = shprs(off_sd+ii)%aosh2
   do jj = 1, npd
      ao3 = shprs(off_pd+jj)%aosh1
      ao4 = shprs(off_pd+jj)%aosh2
      if ((shprs(off_sd+ii)%schw * shprs(off_pd+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sdpd(off_sd+ii,off_pd+jj,esdpd)
      do l = 1, 5
         do k = 1, 3
            do j = 1, 5
               if (abs(esdpd(j,k,l)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,esdpd(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsd*npd.gt.0) then
  write (9,'(A,3I12)') "(sd|pd)",nsd*npd,nsigsd*nsigpd,nschw
end if

! (sd|pl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esdpl)
do ii = 1, nsd
   ao1 = shprs(off_sd+ii)%aosh1
   ao2 = shprs(off_sd+ii)%aosh2
   do jj = 1, npl
      ao3 = shprs(off_pl+jj)%aosh1
      ao4 = shprs(off_pl+jj)%aosh2
      if ((shprs(off_sd+ii)%schw * shprs(off_pl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sdpl(off_sd+ii,off_pl+jj,esdpl)
      do k=1,4
         do j=1,3
            do i=1,5
               if (abs(esdpl(i,j,k)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+i-1,ao3+j-1,ao4+k-1,esdpl(i,j,k))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsd*npl.gt.0) then
   write (9,'(A,3I12)') "(sd|pl)",nsd*npl,nsigsd*nsigpl,nschw
end if

! (sd|dd)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esddd)
do ii = 1, nsd
   ao1 = shprs(off_sd+ii)%aosh1
   ao2 = shprs(off_sd+ii)%aosh2
   do jj = 1, ndd
      ao3 = shprs(off_dd+jj)%aosh1
      ao4 = shprs(off_dd+jj)%aosh2
      if ((shprs(off_sd+ii)%schw * shprs(off_dd+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sddd(off_sd+ii,off_dd+jj,esddd)
      do l=1,5
         do k=1,5
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,5
               if (abs(esddd(j,k,l)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,esddd(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsd*ndd.gt.0) then
  write (9,'(A,3I12)') "(sd|dd)",nsd*ndd,nsigsd*nsigdd,nschw
end if

! (sd|dl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esddl)
do ii = 1, nsd
   ao1 = shprs(off_sd+ii)%aosh1
   ao2 = shprs(off_sd+ii)%aosh2
   do jj = 1, ndl
      ao3 = shprs(off_dl+jj)%aosh1
      ao4 = shprs(off_dl+jj)%aosh2
      if ((shprs(off_sd+ii)%schw * shprs(off_dl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sddl(off_sd+ii,off_dl+jj,esddl)
      do l=1,4
         do k=1,5
            do j=1,5
               if (abs(esddl(j,k,l)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,esddl(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsd*ndl.gt.0) then
  write (9,'(A,3I12)') "(sd|dl)",nsd*ndl,nsigsd*nsigdl,nschw
end if

! (sd|ll)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esdll)
do ii = 1, nsd
   ao1 = shprs(off_sd+ii)%aosh1
   ao2 = shprs(off_sd+ii)%aosh2
   do jj = 1, nll
      ao3 = shprs(off_ll+jj)%aosh1
      ao4 = shprs(off_ll+jj)%aosh2
      if ((shprs(off_sd+ii)%schw * shprs(off_ll+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_sdll(off_sd+ii,off_ll+jj,esdll)
      do l=1,4
         do k=1,4
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,5
               if (abs(esdll(j,k,l)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,esdll(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsd*nll.gt.0) then
  write (9,'(A,3I12)') "(sd|ll)",nsd*nll,nsigsd*nsigll,nschw
end if

! Then (sl|sl)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eslsl)
do ii = 2, nsl
   ao1 = shprs(off_sl+ii)%aosh1
   ao2 = shprs(off_sl+ii)%aosh2
   do jj = 1, ii-1
      ao3 = shprs(off_sl+jj)%aosh1
      ao4 = shprs(off_sl+jj)%aosh2
      if ((shprs(off_sl+ii)%schw*shprs(off_sl+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_slsl(off_sl+ii,off_sl+jj,eslsl)
      do l=1,4
         do j=1,4
            if (abs(eslsl(j,l)).gt.intthresh) then
               call save_abcd_integral(ao1,ao2+j-1,ao3,ao4+l-1,eslsl(j,l))
            end if
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsl.gt.0) then
   write (9,'(A,3I12)') "(sl|sl)",nsl*(nsl-1)/2,nsigsl*(nsigsl-1)/2,nschw
end if

! (sl|pp)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eslpp)
do ii = 1, nsl
   ao1 = shprs(off_sl+ii)%aosh1
   ao2 = shprs(off_sl+ii)%aosh2
   do jj = 1, npp
      ao3 = shprs(off_pp+jj)%aosh1
      ao4 = shprs(off_pp+jj)%aosh2
      if ((shprs(off_sl+ii)%schw * shprs(off_pp+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_slpp(off_sl+ii,off_pp+jj,eslpp)
      do k=1,3
         do j=1,3
            if ((ao3.eq.ao4).and.(j.gt.k)) cycle
            do i=1,4
               if (abs(eslpp(i,j,k)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+i-1,ao3+j-1,ao4+k-1,eslpp(i,j,k))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsl*npp.gt.0) then
   write (9,'(A,3I12)') "(sl|pp)",nsl*npp,nsigsl*nsigpp,nschw
end if

! (sl|pd)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eslpd)
do ii = 1, nsl
   ao1 = shprs(off_sl+ii)%aosh1
   ao2 = shprs(off_sl+ii)%aosh2
   do jj = 1, npd
      ao3 = shprs(off_pd+jj)%aosh1
      ao4 = shprs(off_pd+jj)%aosh2
      if ((shprs(off_sl+ii)%schw * shprs(off_pd+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_slpd(off_sl+ii,off_pd+jj,eslpd)
      do k=1,5
         do j=1,3
            do i=1,4
               if (abs(eslpd(i,j,k)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+i-1,ao3+j-1,ao4+k-1,eslpd(i,j,k))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsl*npd.gt.0) then
   write (9,'(A,3I12)') "(sl|pd)",nsl*npd,nsigsl*nsigpd,nschw
end if

! (sl|pl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eslpl)
do ii = 1, nsl
   ao1 = shprs(off_sl+ii)%aosh1
   ao2 = shprs(off_sl+ii)%aosh2
   do jj = 1, npl
      ao3 = shprs(off_pl+jj)%aosh1
      ao4 = shprs(off_pl+jj)%aosh2
      if ((shprs(off_sl+ii)%schw * shprs(off_pl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_slpl(off_sl+ii,off_pl+jj,eslpl)
      do k=1,4
         do j=1,3
            do i=1,4
               if (abs(eslpl(i,j,k)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+i-1,ao3+j-1,ao4+k-1,eslpl(i,j,k))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsl*npl.gt.0) then
   write (9,'(A,3I12)') "(sl|pl)",nsl*npl,nsigsl*nsigpl,nschw
end if

! Then (sl|dd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esldd)
do ii = 1, nsl
   ao1 = shprs(off_sl+ii)%aosh1
   ao2 = shprs(off_sl+ii)%aosh2
   do jj = 1, ndd
      ao3 = shprs(off_dd+jj)%aosh1
      ao4 = shprs(off_dd+jj)%aosh2
      if ((shprs(off_sl+ii)%schw*shprs(off_dd+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_sldd(off_sl+ii,off_dd+jj,esldd)
      do l = 1, 5
         do k = 1, 5
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j = 1, 4
               if (abs(esldd(j,k,l)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,esldd(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsl*ndd.gt.0) then
   write (9,'(A,3I12)') "(sl|dd)",nsl*ndd,nsigsl*nsigdd,nschw
end if

! Then (sl|dl)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, esldl)
do ii = 1, nsl
   ao1 = shprs(off_sl+ii)%aosh1
   ao2 = shprs(off_sl+ii)%aosh2
   do jj = 1, ndl
      ao3 = shprs(off_dl+jj)%aosh1
      ao4 = shprs(off_dl+jj)%aosh2
      if ((shprs(off_sl+ii)%schw*shprs(off_dl+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_sldl(off_sl+ii,off_dl+jj,esldl)
      do l = 1, 4
         do k = 1, 5
            do j = 1, 4
               if (abs(esldl(j,k,l)).gt.intthresh) then
                  call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,esldl(j,k,l))
               end if
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (nsl*ndl.gt.0) then
   write (9,'(A,3I12)') "(sl|dl)",nsl*ndl,nsigsl*nsigdl,nschw
end if


! Then (sl|ll)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eslll)
do ii=1,nsl
  ao1=shprs(off_sl+ii)%aosh1
  ao2=shprs(off_sl+ii)%aosh2
  do jj=1,nll
    ao3=shprs(off_ll+jj)%aosh1
    ao4=shprs(off_ll+jj)%aosh2
    if ((shprs(off_sl+ii)%schw*shprs(off_ll+jj)%schw).lt.intthresh) then
      nschw=nschw+1
      cycle
    end if
    call i2e_slll(off_sl+ii,off_ll+jj,eslll)
    do l=1,4
      do k=1,4
        if ((ao3.eq.ao4).and.(k.gt.l)) cycle
        do j=1,4
          if (abs(eslll(j,k,l)).gt.intthresh) then
            call save_abcd_integral(ao1,ao2+j-1,ao3+k-1,ao4+l-1,eslll(j,k,l))
          end if
        end do
      end do
    end do
  end do
end do
!$OMP END PARALLEL DO
if (nsl*nll.gt.0) then
  write (9,'(A,3I12)') "(sl|ll)",nsl*nll,nsigsl*nsigll,nschw
end if

! Then (pp|pp)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epppp)
do ii = 2, npp
   ao1 = shprs(off_pp+ii)%aosh1
   ao2 = shprs(off_pp+ii)%aosh2
   do jj = 1, ii-1
      ao3=shprs(off_pp+jj)%aosh1
      ao4=shprs(off_pp+jj)%aosh2
      if ((shprs(off_pp+ii)%schw * shprs(off_pp+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_pppp(off_pp+ii,off_pp+jj,epppp)
      do l=1,3
         do k=1,3
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,3
               do i=1,3
                  if ((ao1.eq.ao2).and.(i.gt.j)) cycle
                  if (abs(epppp(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epppp(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npp.gt.0) then
   write (9,'(A,3I12)') "(pp|pp)",npp*(npp-1)/2,nsigpp*(nsigpp-1)/2,nschw
end if

! (pp|pd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epppd)
do ii = 1, npp
   ao1 = shprs(off_pp+ii)%aosh1
   ao2 = shprs(off_pp+ii)%aosh2
   do jj = 1, npd 
      ao3 = shprs(off_pd+jj)%aosh1
      ao4 = shprs(off_pd+jj)%aosh2
      if ((shprs(off_pp+ii)%schw * shprs(off_pd+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_pppd(off_pp+ii,off_pd+jj,epppd)
      do l=1,5
         do k=1,3
            do j=1,3
               do i=1,3
                  if ((ao1.eq.ao2).and.(i.gt.j)) cycle
                  if (abs(epppd(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epppd(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npp * npd .gt. 0) then
   write (9,'(A,3I12)') "(pp|pd)", npp * npd, nsigpp * nsigpd, nschw
end if

! (pp|pl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epppl)
do ii = 1, npp
   ao1 = shprs(off_pp+ii)%aosh1
   ao2 = shprs(off_pp+ii)%aosh2
   do jj = 1, npl
      ao3 = shprs(off_pl+jj)%aosh1
      ao4 = shprs(off_pl+jj)%aosh2
      if ((shprs(off_pp+ii)%schw * shprs(off_pl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_pppl(off_pp+ii,off_pl+jj,epppl)
      do l=1,4
         do k=1,3
            do j=1,3
               do i=1,3
                  if ((ao1.eq.ao2).and.(i.gt.j)) cycle
                  if (abs(epppl(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epppl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npp*npl.gt.0) then
   write (9,'(A,3I12)') "(pp|pl)",npp*npl,nsigpp*nsigpl,nschw
end if

! (pp|dd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eppdd)
do ii = 1, npp
   ao1 = shprs(off_pp+ii)%aosh1
   ao2 = shprs(off_pp+ii)%aosh2
   do jj = 1, ndd 
      ao3 = shprs(off_dd+jj)%aosh1
      ao4 = shprs(off_dd+jj)%aosh2
      if ((shprs(off_pp+ii)%schw * shprs(off_dd+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_ppdd(off_pp+ii,off_dd+jj,eppdd)
      do l=1,5
         do k=1,5
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,3
               do i=1,3
                  if ((ao1.eq.ao2).and.(i.gt.j)) cycle
                  if (abs(eppdd(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,eppdd(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npp * ndd .gt. 0) then
   write (9,'(A,3I12)') "(pp|dd)", npp * ndd, nsigpp * nsigdd, nschw
end if

! (pp|dl)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eppdl)
do ii = 1, npp
   ao1 = shprs(off_pp+ii)%aosh1
   ao2 = shprs(off_pp+ii)%aosh2
   do jj = 1, ndl
      ao3 = shprs(off_dl+jj)%aosh1
      ao4 = shprs(off_dl+jj)%aosh2
      if ((shprs(off_pp+ii)%schw * shprs(off_dl+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_ppdl(off_pp+ii,off_dl+jj,eppdl)
      do l=1,4
         do k=1,5
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,3 
               do i=1,3
                  if ((ao1.eq.ao2).and.(i.gt.j)) cycle
                  if (abs(eppdl(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,eppdl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npp * ndd .gt. 0) then
   write (9,'(A,3I12)') "(pp|dl)", npp * ndl, nsigpp * nsigdl, nschw
end if

! (pp|ll)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eppll)
do ii = 1, npp
   ao1 = shprs(off_pp+ii)%aosh1
   ao2 = shprs(off_pp+ii)%aosh2
   do jj = 1, nll
      ao3 = shprs(off_ll+jj)%aosh1
      ao4 = shprs(off_ll+jj)%aosh2
      if ((shprs(off_pp+ii)%schw * shprs(off_ll+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_ppll(off_pp+ii,off_ll+jj,eppll)
      do l=1,4
         do k=1,4
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,3
               do i=1,3
                  if ((ao1.eq.ao2).and.(i.gt.j)) cycle
                  if (abs(eppll(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,eppll(i,j,k,l))
                  end if
               end do 
            end do
         end do
      end do
   end do         
end do
!$OMP END PARALLEL DO
if (npp * nll .gt. 0) then
   write (9,'(A,3I12)') "(pp|ll)", npp * nll, nsigpp * nsigll, nschw
end if


! (pd|pd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epdpd)
do ii = 2, npd
   ao1 = shprs(off_pd+ii)%aosh1
   ao2 = shprs(off_pd+ii)%aosh2
   do jj = 1, ii-1
      ao3 = shprs(off_pd+jj)%aosh1
      ao4 = shprs(off_pd+jj)%aosh2
      if ((shprs(off_pd+ii)%schw*shprs(off_pd+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_pdpd(off_pd+ii,off_pd+jj,epdpd)
      do l=1,5
         do k=1,3
            do j=1,5
               do i=1,3
                  if (abs(epdpd(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epdpd(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npd.gt.0) then
   write (9,'(A,3I12)') "(pd|pd)",npd*(npd-1)/2,nsigpd*(nsigpd-1)/2,nschw
end if

! (pd|pl)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epdpl)
do ii = 1, npd
   ao1 = shprs(off_pd+ii)%aosh1
   ao2 = shprs(off_pd+ii)%aosh2
   do jj = 1, npl
      ao3 = shprs(off_pl+jj)%aosh1
      ao4 = shprs(off_pl+jj)%aosh2
      if ((shprs(off_pd+ii)%schw*shprs(off_pl+jj)%schw).lt.intthresh) then
         nschw=nschw+1
         cycle
      end if
      call i2e_pdpl(off_pd+ii,off_pl+jj,epdpl)
      do l=1,4
         do k=1,3
            do j=1,5
               do i=1,3
                  if (abs(epdpl(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epdpl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npd*npl.gt.0) then
   write (9,'(A,3I12)') "(pd|pl)",npd*npl,nsigpd*nsigpl,nschw
end if

! (pd|dd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epddd)
do ii = 1, npd
   ao1 = shprs(off_pd+ii)%aosh1
   ao2 = shprs(off_pd+ii)%aosh2
   do jj = 1, ndd
      ao3 = shprs(off_dd+jj)%aosh1
      ao4 = shprs(off_dd+jj)%aosh2
      if ((shprs(off_pd+ii)%schw * shprs(off_dd+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_pddd(off_pd+ii,off_dd+jj,epddd)
      do l=1,5
         do k=1,5
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,5
               do i=1,3
                  if (abs(epddd(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epddd(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npd * ndd .gt. 0) then
   write (9,'(A,3I12)') "(pd|dd)", npd * ndd, nsigpd * nsigdd, nschw
end if

! (pd|dl)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epddl)
do ii = 1, npd
   ao1 = shprs(off_pd+ii)%aosh1
   ao2 = shprs(off_pd+ii)%aosh2
   do jj = 1, ndl
      ao3 = shprs(off_dl+jj)%aosh1
      ao4 = shprs(off_dl+jj)%aosh2
      if ((shprs(off_pd+ii)%schw * shprs(off_dl+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_pddl(off_pd+ii,off_dl+jj,epddl)
      do l=1,4
         do k=1,5
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,5
               do i=1,3
                  if (abs(epddl(i,j,k,l)).gt.intthresh) then 
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epddl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do 
end do
!$OMP END PARALLEL DO
if (npd * ndl .gt. 0) then 
   write (9,'(A,3I12)') "(pd|dl)", npd * ndl, nsigpd * nsigdl, nschw
end if

! (pd|ll)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epdll)
do ii = 1, npd
   ao1 = shprs(off_pd+ii)%aosh1
   ao2 = shprs(off_pd+ii)%aosh2
   do jj = 1, nll
      ao3 = shprs(off_ll+jj)%aosh1
      ao4 = shprs(off_ll+jj)%aosh2
      if ((shprs(off_pd+ii)%schw * shprs(off_ll+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_pdll(off_pd+ii,off_ll+jj,epdll)
      do l=1,4
         do k=1,4
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,5
               do i=1,3
                  if (abs(epdll(i,j,k,l)).gt.intthresh) then 
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epdll(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do 
end do
!$OMP END PARALLEL DO
if (npd * nll .gt. 0) then 
   write (9,'(A,3I12)') "(pd|ll)", npd * nll, nsigpd * nsigll, nschw
end if

! (pl|pl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eplpl)
do ii = 2, npl
   ao1 = shprs(off_pl+ii)%aosh1
   ao2 = shprs(off_pl+ii)%aosh2
   do jj = 1, ii-1
      ao3 = shprs(off_pl+jj)%aosh1
      ao4 = shprs(off_pl+jj)%aosh2
      if ((shprs(off_pl+ii)%schw*shprs(off_pl+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_plpl(off_pl+ii,off_pl+jj,eplpl)
      do l=1,4
         do k=1,3
            do j=1,4
               do i=1,3
                  if (abs(eplpl(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,eplpl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npl.gt.0) then
   write (9,'(A,3I12)') "(pl|pl)",npl*(npl-1)/2,nsigpl*(nsigpl-1)/2,nschw
end if


! (pl|dd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epldd)
do ii = 1, npl 
   ao1 = shprs(off_pl+ii)%aosh1
   ao2 = shprs(off_pl+ii)%aosh2
   do jj = 1, ndd    
      ao3 = shprs(off_dd+jj)%aosh1
      ao4 = shprs(off_dd+jj)%aosh2
      if ((shprs(off_pl+ii)%schw * shprs(off_dd+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_pldd(off_pl+ii,off_dd+jj,epldd)
      do l=1,5
         do k=1,5
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,4
               do i=1,3
                  if (abs(epldd(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epldd(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npl * nll .gt. 0) then
   write (9,'(A,3I12)') "(pl|dd)", npl * ndd, nsigpl * nsigdd, nschw
end if

! (pl|dl)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, epldl)
do ii = 1, npl
   ao1 = shprs(off_pl+ii)%aosh1
   ao2 = shprs(off_pl+ii)%aosh2
   do jj = 1, ndl
      ao3 = shprs(off_dl+jj)%aosh1
      ao4 = shprs(off_dl+jj)%aosh2
      if ((shprs(off_pl+ii)%schw * shprs(off_dl+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_pldl(off_pl+ii,off_dl+jj,epldl)
      do l=1,4
         do k=1,5
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,4
               do i=1,3
                  if (abs(epldl(i,j,k,l)).gt.intthresh) then 
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,epldl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do 
end do
!$OMP END PARALLEL DO
if (npl * ndl .gt. 0) then 
   write (9,'(A,3I12)') "(pl|dl)", npl * ndl, nsigpl * nsigdl, nschw
end if

! (pd|dd)
nschw = 0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eplll)
do ii = 1, npl
   ao1 = shprs(off_pl+ii)%aosh1
   ao2 = shprs(off_pl+ii)%aosh2
   do jj = 1, nll
      ao3 = shprs(off_ll+jj)%aosh1
      ao4 = shprs(off_ll+jj)%aosh2
      if ((shprs(off_pl+ii)%schw * shprs(off_ll+jj)%schw) .lt. intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_plll(off_pl+ii,off_ll+jj,eplll)
      do l=1,4
         do k=1,4
            if ((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,4
               do i=1,3
                  if (abs(eplll(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,eplll(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (npl * nll .gt. 0) then
   write (9,'(A,3I12)') "(pl|ll)", npl * nll, nsigpl * nsigll, nschw
end if

! Then (dd|dd)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, edddd)
do ii = 2, ndd
   ao1 = shprs(off_dd+ii)%aosh1
   ao2 = shprs(off_dd+ii)%aosh2
   do jj = 1, ii-1
      ao3 = shprs(off_dd+jj)%aosh1
      ao4 = shprs(off_dd+jj)%aosh2
      if ((shprs(off_dd+ii)%schw*shprs(off_dd+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_dddd(off_dd+ii,off_dd+jj,edddd)
      do l=1,5
         do k=1,5
            if((ao3.eq.ao4).and.(k.gt.l)) cycle
            do j=1,5
               do i=1,5
                  if((ao1.eq.ao2).and.(j.gt.i)) cycle
                  if (abs(edddd(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,edddd(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (ndd.gt.0) then
   write (9,'(A,3I12)') "(dd|dd)",ndd*(ndd-1)/2,nsigdd*(nsigdd-1)/2,nschw
end if

! Then (dd|dl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, edddl)
do ii = 1, ndd
   ao1 = shprs(off_dd+ii)%aosh1
   ao2 = shprs(off_dd+ii)%aosh2
   do jj = 1, ndl
      ao3 = shprs(off_dl+jj)%aosh1
      ao4 = shprs(off_dl+jj)%aosh2
      if ((shprs(off_dd+ii)%schw*shprs(off_dl+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_dddl(off_dd+ii,off_dl+jj,edddl)
      do l=1,4
         do k=1,5
            do j=1,5
               do i=1,5
                  if((ao1.eq.ao2).and.(j.gt.i)) cycle
                  if (abs(edddl(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,edddl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (ndd*ndl.gt.0) then
   write (9,'(A,3I12)') "(dd|dl)",ndd*ndl,nsigdd*nsigdl,nschw
end if

! Then (dd|ll)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, eddll)
do ii = 1, ndd
   ao1 = shprs(off_dd+ii)%aosh1
   ao2 = shprs(off_dd+ii)%aosh2
   do jj = 1, nll
      ao3 = shprs(off_ll+jj)%aosh1
      ao4 = shprs(off_ll+jj)%aosh2
      if ((shprs(off_dd+ii)%schw*shprs(off_ll+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_ddll(off_dd+ii,off_ll+jj,eddll)
      do l=1,4
         do k=1,4
            if((ao3.eq.ao4).and.(l.gt.k)) cycle
            do j=1,5
               do i=1,5
                  if((ao1.eq.ao2).and.(j.gt.i)) cycle
                  if (abs(eddll(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,eddll(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (ndd*nll.gt.0) then
   write (9,'(A,3I12)') "(dd|ll)",ndd*nll,nsigdd*nsigll,nschw
end if

! Then (dl|dl)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, edldl)
do ii = 2, ndl
   ao1 = shprs(off_dl+ii)%aosh1
   ao2 = shprs(off_dl+ii)%aosh2
   do jj = 1, ii-1
      ao3 = shprs(off_dl+jj)%aosh1
      ao4 = shprs(off_dl+jj)%aosh2
      if ((shprs(off_dl+ii)%schw*shprs(off_dl+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_dldl(off_dl+ii,off_dl+jj,edldl)
      do l=1,4
         do k=1,5
            do j=1,4
               do i=1,5
                  if (abs(edldl(i,j,k,l)).gt.intthresh) then 
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,edldl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (ndl.gt.0) then
   write (9,'(A,3I12)') "(dl|dl)",ndl*(ndl-1)/2,nsigdl*(nsigdl-1)/2,nschw
end if


! Then (dl|ll)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, edlll)
do ii = 1, ndl
   ao1 = shprs(off_dl+ii)%aosh1
   ao2 = shprs(off_dl+ii)%aosh2
   do jj = 1, nll
      ao3 = shprs(off_ll+jj)%aosh1
      ao4 = shprs(off_ll+jj)%aosh2
      if ((shprs(off_dl+ii)%schw*shprs(off_ll+jj)%schw).lt.intthresh) then
         nschw = nschw + 1
         cycle
      end if
      call i2e_dlll(off_dl+ii,off_ll+jj,edlll)
      do l=1,4
         do k=1,4
            if((ao3.eq.ao4).and.(l.gt.k)) cycle
            do j=1,4
               do i=1,5
                  if (abs(edlll(i,j,k,l)).gt.intthresh) then
                     call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,edlll(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
if (ndl*nll.gt.0) then
   write (9,'(A,3I12)') "(dl|ll)",ndl*nll,nsigdl*nsigll,nschw
end if


! Last but not least, (ll|ll)
nschw=0
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) REDUCTION(+:nschw) &
!$OMP    PRIVATE(jj, i, j, k, l, ao1, ao2, ao3, ao4, ellll)
do ii=2,nll
  ao1=shprs(off_ll+ii)%aosh1
  ao2=shprs(off_ll+ii)%aosh2
  do jj=1,ii-1
    ao3=shprs(off_ll+jj)%aosh1
    ao4=shprs(off_ll+jj)%aosh2
    if ((shprs(off_ll+ii)%schw*shprs(off_ll+jj)%schw).lt.intthresh) then
      nschw=nschw+1
      cycle
    end if
    call i2e_llll(off_ll+ii,off_ll+jj,ellll)
    do l=1,4
      do k=1,4
        if((ao3.eq.ao4).and.(k.gt.l)) cycle
        do j=1,4
          do i=1,4
            if((ao1.eq.ao2).and.(j.gt.i)) cycle
            if (abs(ellll(i,j,k,l)).gt.intthresh) then
              call save_abcd_integral(ao1+i-1,ao2+j-1,ao3+k-1,ao4+l-1,ellll(i,j,k,l))
            end if
          end do
        end do
      end do
    end do
  end do
end do
!$OMP END PARALLEL DO
if (nll.gt.0) then
  write (9,'(A,3I12)') "(ll|ll)",nll*(nll-1)/2,nsigll*(nsigll-1)/2,nschw
end if

end subroutine cmpt2e
