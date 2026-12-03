subroutine cmpt2e_diag()
! Computes diagonal (ab|ab) two-electron integrals for all shell pairs,
! extracts Schwartz bounds Q_ab = sqrt(max|(ab|ab)|), screens shell pairs,
! stores significant diagonal integrals classified by permutational symmetry,
! and builds the final Schwartz-sorted unified shprs/pprs arrays.
!
! Shell-pair cutoff: a pair is kept only if Q_ab * Q_max >= intthresh, where
! Q_max is the largest Schwarz factor of any pair. By the Schwarz inequality
! |(ab|cd)| <= Q_ab * Q_cd <= Q_ab * Q_max, so a dropped pair cannot give any
! integral above intthresh: the pair cutoff follows from the one integral
! threshold and has no free parameter of its own.
!
! On entry:  shprs_tmp and pprs_tmp are populated by precalcs_kabs().
! On exit:   shprs and pprs hold the screened, Schwartz-sorted pairs.
!            shprs_tmp and pprs_tmp are deallocated.
!            pair_idx(t)%idx holds indices into shprs for type t.
use constants
use molprops
use shell_details
use shell_pairs
use s_sp_l_terms
use s_d_l_terms
use s_p_d_terms
use mixed_s_p_d_l_terms
use timing_mod
implicit none

integer :: ii, jj, i, j, k, l, npair, nprims, zz1o, zzno, memstat
integer :: ao1, ao2, t, nsig_t(N_PAIR_TYPES), nsigp_t(N_PAIR_TYPES)
integer :: lij, lkl, lijkl
integer :: prevdupl(5000)   ! tracks stored integrals within one quartet block
                             ! max needed: (d1*d2*(d1*d2+1)/2) for largest shell type
                             ! DD: 325, GG: 1035, HH: 2211 - 5000 covers up to ~J shells

integer, allocatable :: pair_order(:), type_list(:)
real(dp) :: largest_int
real(dp) :: qmax2       ! Q_max**2: largest diagonal integral of any shell pair
real(dp) :: pairthresh  ! keep a pair if max|(ab|ab)| >= pairthresh = intthresh**2 / Q_max**2
type(contr_pair), allocatable :: shprs_final(:)
type(prim_pair),  allocatable :: pprs_final(:)

! Diagonal integral buffers - one per shell-pair type
real(dp) :: essss
real(dp) :: espsp(3,3)
real(dp) :: esdsd(5,5)
real(dp) :: eslsl(4,4)
real(dp) :: epppp(3,3,3,3)
real(dp) :: epdpd(3,5,3,5)
real(dp) :: eplpl(3,4,3,4)
real(dp) :: edddd(5,5,5,5)
real(dp) :: edldl(5,4,5,4)
real(dp) :: ellll(4,4,4,4)

! --- Allocate diagonal integral storage ---
! Exact upper bound: sum over all shell pairs of (d1*d2)*(d1*d2+1)/2
! where d1, d2 are the actual number of AO functions in each shell.
! Uses shtyp directly: S=1 func, P=3, D=5, L=4.
maxabcd_d = 0
do i = 1, size(shprs_tmp)
   select case (shells(shprs_tmp(i)%sh1)%shtyp)
   case (SHTYP_S) ; k = 1
   case (SHTYP_P) ; k = 3
   case (SHTYP_D) ; k = 5
   case (SHTYP_L) ; k = 4
   end select
   select case (shells(shprs_tmp(i)%sh2)%shtyp)
   case (SHTYP_S) ; l = 1
   case (SHTYP_P) ; l = 3
   case (SHTYP_D) ; l = 5
   case (SHTYP_L) ; l = 4
   end select
   j = k * l
   maxabcd_d = maxabcd_d + j*(j+1)/2
end do
allocate(i2eabcd_d(maxabcd_d), aonabcd_d(2,maxabcd_d), stat=memstat)
if (memstat /= 0) stop "Allocation failed: i2eabcd_d"

i2eabcd_d= 0._dp ;  aonabcd_d= 0 ;  nabcd_d = 0

! Allocate classified integral arrays (populated via save_abcd_integral_d)
! max(1,...) guards against zero-size allocation for minimal bases (e.g. He/6-31G = nb=2)
allocate(i2eaaaa(nb),                          aonaaaa(nb))
allocate(i2eaabb(nb*(nb-1)/2),                 aonaabb(nb*(nb-1)/2))
allocate(i2eabab(nb*(nb+1)),                   aonabab(nb*(nb+1)))
! (aa|bc) from the diagonal pass: at most maxabcd_d integrals in total, so
! size the buffer by that bound, NOT by nb*(nb-1)*(nb-2) (which is ~4 GB at
! nb=622 and is not needed in direct mode). cmpt2e enlarges it if the
! in-core path needs room for the off-diagonal (aa|bc) integrals as well.
allocate(i2eaabc(max(1,maxabcd_d)),            aonaabc(2,max(1,maxabcd_d)))
i2eaaaa=0._dp; aonaaaa=0; naaaa=0
i2eaabb=0._dp; aonaabb=0; naabb=0
i2eabab=0._dp; aonabab=0; nabab=0
i2eaabc=0._dp; aonaabc=0; naabc=0

! Make shprs/pprs available to integral routines during the diagonal pass.
! They will be rebuilt in screened Schwartz-sorted order in pass 2.
allocate(shprs(size(shprs_tmp)))
allocate(pprs(size(pprs_tmp)))
shprs = shprs_tmp
pprs  = pprs_tmp

nsig_t  = 0
nsigp_t = 0

! ----------------------------------------------------------------
! Pass 0: Q_max from the pairs of a shell with itself
! For basis functions mu, nu: (mu nu|mu nu) <= max((mu mu|mu mu), (nu nu|nu nu))
! (Schwarz inequality and positivity of 1/r12), so the largest Schwarz factor
! of ANY pair occurs for a shell paired with itself. These are only nsh pairs,
! all of type SS, PP, DD or LL.
! ----------------------------------------------------------------

qmax2 = 0._dp
do npair = 1, nshellpairs
   if (.not. shprs_tmp(npair)%samesh) cycle
   select case (shprs_tmp(npair)%typ)
   case (TYP_SS)
      call i2e_ssss(npair, npair, essss)
      qmax2 = max(qmax2, abs(essss))
   case (TYP_PP)
      call i2e_pppp(npair, npair, epppp)
      qmax2 = max(qmax2, maxval(abs(epppp)))
   case (TYP_DD)
      call i2e_dddd(npair, npair, edddd)
      qmax2 = max(qmax2, maxval(abs(edddd)))
   case (TYP_LL)
      call i2e_llll(npair, npair, ellll)
      qmax2 = max(qmax2, maxval(abs(ellll)))
   end select
end do
pairthresh = intthresh**2 / qmax2
if (dumppairs) then           ! DUMPPAIRS: keep Q of every pair, also those cut below
   allocate(qpair_all(nsh*(nsh+1)/2))
   qpair_all  = 0._dp
   qmax_pairs = sqrt(qmax2)
end if
write(9,'(A,ES10.3,A,ES10.3)') "Shell-pair cutoff: Q_ab * Q_max >= intthresh, Q_max =", &
      sqrt(qmax2), ", i.e. max|(ab|ab)| >=", pairthresh

! ----------------------------------------------------------------
! Pass 1: compute diagonal integrals, set Schwartz bounds, screen
! ----------------------------------------------------------------

do npair = 1, nshellpairs

   t   = shprs_tmp(npair)%typ
   ao1 = shprs_tmp(npair)%aosh1
   ao2 = shprs_tmp(npair)%aosh2

   select case (t)

   case (TYP_SS)
      call i2e_ssss(npair, npair, essss)
      largest_int = abs(essss)
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      if (abs(essss) > intthresh) &
         call save_abcd_integral_d(ao1, ao2, ao1, ao2, essss)

   case (TYP_SP)
      call i2e_spsp(npair, npair, espsp)
      largest_int = maxval(abs(espsp))
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      do i = 1, 3
         do j = 1, i
            if (abs(espsp(i,j)) > intthresh) &
               call save_abcd_integral_d(ao1, ao2+i-1, ao1, ao2+j-1, espsp(i,j))
         end do
      end do

   case (TYP_SD)
      call i2e_sdsd(npair, npair, esdsd)
      largest_int = maxval(abs(esdsd))
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      do i = 1, 5
         do j = 1, i
            if (abs(esdsd(i,j)) > intthresh) &
               call save_abcd_integral_d(ao1, ao2+i-1, ao1, ao2+j-1, esdsd(i,j))
         end do
      end do

   case (TYP_SL)
      call i2e_slsl(npair, npair, eslsl)
      largest_int = maxval(abs(eslsl))
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      do i = 1, 4
         do j = 1, i
            if (abs(eslsl(i,j)) > intthresh) &
               call save_abcd_integral_d(ao1, ao2+i-1, ao1, ao2+j-1, eslsl(i,j))
         end do
      end do

   case (TYP_PP)
      call i2e_pppp(npair, npair, epppp)
      largest_int = maxval(abs(epppp))
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      prevdupl = 0
      do i = 1, 3
         do j = 1, 3
            if (ao1==ao2) then
               lij = ind2(i,j)
            else
               lij = ind2(i,j+3)
            end if
            do k = 1, i
               do l = 1, 3
                  if (abs(epppp(i,j,k,l)) > intthresh) then
                     if (ao1==ao2) then
                        lkl = ind2(k,l)
                     else
                        lkl = ind2(k,l+3)
                     end if
                     lijkl = merge(ioff(lij)+lkl, ioff(lkl)+lij, lij>lkl)
                     if (prevdupl(lijkl) /= 0) cycle
                     prevdupl(lijkl) = 1
                     call save_abcd_integral_d(ao1+i-1,ao2+j-1,ao1+k-1,ao2+l-1,epppp(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do

   case (TYP_PD)
      call i2e_pdpd(npair, npair, epdpd)
      largest_int = maxval(abs(epdpd))
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      prevdupl = 0
      do i = 1, 3
         do j = 1, 5
            lij = ind2(i, j+3)
            do k = 1, i
               do l = 1, 5
                  if (abs(epdpd(i,j,k,l)) > intthresh) then
                     lkl = ind2(k, l+3)
                     lijkl = merge(ioff(lij)+lkl, ioff(lkl)+lij, lij>lkl)
                     if (prevdupl(lijkl) /= 0) cycle
                     prevdupl(lijkl) = 1
                     call save_abcd_integral_d(ao1+i-1,ao2+j-1,ao1+k-1,ao2+l-1,epdpd(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do

   case (TYP_PL)
      call i2e_plpl(npair, npair, eplpl)
      largest_int = maxval(abs(eplpl))
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      prevdupl = 0
      do i = 1, 3
         do j = 1, 4
            lij = ind2(i, j+3)
            do k = 1, i
               do l = 1, 4
                  if (abs(eplpl(i,j,k,l)) > intthresh) then
                     lkl = ind2(k, l+3)
                     lijkl = merge(ioff(lij)+lkl, ioff(lkl)+lij, lij>lkl)
                     if (prevdupl(lijkl) /= 0) cycle
                     prevdupl(lijkl) = 1
                     call save_abcd_integral_d(ao1+i-1,ao2+j-1,ao1+k-1,ao2+l-1,eplpl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do

   case (TYP_DD)
      call i2e_dddd(npair, npair, edddd)
      largest_int = maxval(abs(edddd))
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      prevdupl = 0
      do i = 1, 5
         do j = 1, 5
            if (ao1==ao2) then
               lij = ind2(i,j)
            else
               lij = ind2(i,j+5)
            end if
            do k = 1, i
               do l = 1, 5
                  if (abs(edddd(i,j,k,l)) > intthresh) then
                     if (ao1==ao2) then
                        lkl = ind2(k,l)
                     else
                        lkl = ind2(k,l+5)
                     end if
                     lijkl = merge(ioff(lij)+lkl, ioff(lkl)+lij, lij>lkl)
                     if (prevdupl(lijkl) /= 0) cycle
                     prevdupl(lijkl) = 1
                     call save_abcd_integral_d(ao1+i-1,ao2+j-1,ao1+k-1,ao2+l-1,edddd(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do

   case (TYP_DL)
      call i2e_dldl(npair, npair, edldl)
      largest_int = maxval(abs(edldl))
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      prevdupl = 0
      do i = 1, 5
         do j = 1, 4
            lij = ind2(i, j+5)
            do k = 1, i
               do l = 1, 4
                  if (abs(edldl(i,j,k,l)) > intthresh) then
                     lkl = ind2(k, l+5)
                     lijkl = merge(ioff(lij)+lkl, ioff(lkl)+lij, lij>lkl)
                     if (prevdupl(lijkl) /= 0) cycle
                     prevdupl(lijkl) = 1
                     call save_abcd_integral_d(ao1+i-1,ao2+j-1,ao1+k-1,ao2+l-1,edldl(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do

   case (TYP_LL)
      call i2e_llll(npair, npair, ellll)
      largest_int = maxval(abs(ellll))
      if (dumppairs) qpair_all(ind2(shprs_tmp(npair)%sh1, shprs_tmp(npair)%sh2)) = sqrt(largest_int)
      if (largest_int < pairthresh) cycle
      shprs_tmp(npair)%schw = sqrt(largest_int)
      nsig_t(t)  = nsig_t(t)  + 1
      nsigp_t(t) = nsigp_t(t) + shprs_tmp(npair)%nzz
      prevdupl = 0
      do i = 1, 4
         do j = 1, 4
            if (ao1==ao2) then
               lij = ind2(i,j)
            else
               lij = ind2(i,j+4)
            end if
            do k = 1, i
               do l = 1, 4
                  if (abs(ellll(i,j,k,l)) > intthresh) then
                     if (ao1==ao2) then
                        lkl = ind2(k,l)
                     else
                        lkl = ind2(k,l+4)
                     end if
                     lijkl = merge(ioff(lij)+lkl, ioff(lkl)+lij, lij>lkl)
                     if (prevdupl(lijkl) /= 0) cycle
                     prevdupl(lijkl) = 1
                     call save_abcd_integral_d(ao1+i-1,ao2+j-1,ao1+k-1,ao2+l-1,ellll(i,j,k,l))
                  end if
               end do
            end do
         end do
      end do

   end select

end do

call time_checker(-1, "Diagonal two-electron integrals:")

! Report screening statistics
write(9,*) "Significant / Total shell pairs by type:"
write(9,'(A,I7,"/",I7,A,I7,"/",I7)') "  SS: ",nsig_t(TYP_SS),npairs_by_type(TYP_SS), &
                                     "   SP: ",nsig_t(TYP_SP),npairs_by_type(TYP_SP)
write(9,'(A,I7,"/",I7,A,I7,"/",I7)') "  SD: ",nsig_t(TYP_SD),npairs_by_type(TYP_SD), &
                                     "   SL: ",nsig_t(TYP_SL),npairs_by_type(TYP_SL)
write(9,'(A,I7,"/",I7,A,I7,"/",I7)') "  PP: ",nsig_t(TYP_PP),npairs_by_type(TYP_PP), &
                                     "   PD: ",nsig_t(TYP_PD),npairs_by_type(TYP_PD)
write(9,'(A,I7,"/",I7,A,I7,"/",I7)') "  PL: ",nsig_t(TYP_PL),npairs_by_type(TYP_PL), &
                                     "   DD: ",nsig_t(TYP_DD),npairs_by_type(TYP_DD)
write(9,'(A,I7,"/",I7,A,I7,"/",I7)') "  DL: ",nsig_t(TYP_DL),npairs_by_type(TYP_DL), &
                                     "   LL: ",nsig_t(TYP_LL),npairs_by_type(TYP_LL)
flush(9)

! ----------------------------------------------------------------
! Pass 2: build final Schwartz-sorted shprs and pprs
! Sort within each type block by descending Schwartz value.
! Pack all type blocks contiguously into the final arrays.
! ----------------------------------------------------------------

! Total significant pairs across all types
nshellpairs = sum(nsig_t)
nprimpairs  = sum(nsigp_t)

allocate(shprs_final(nshellpairs))
allocate(pprs_final(nprimpairs))

! Allocate per-type index arrays (into final shprs)
do t = 1, N_PAIR_TYPES
   if (nsig_t(t) > 0) allocate(pair_idx(t)%idx(nsig_t(t)))
end do

! Build a list of tmp indices for each type that passed screening
allocate(type_list(maxval(npairs_by_type)))

jj = 0   ! running index into shprs_final
ii = 0   ! running index into pprs_final

do t = 1, N_PAIR_TYPES
   if (nsig_t(t) == 0) then
      npairs_by_type(t) = 0
      cycle
   end if

   ! Collect tmp indices for pairs of this type that passed screening
   npair = 0
   do i = 1, size(shprs_tmp)
      if (shprs_tmp(i)%typ == t .and. shprs_tmp(i)%schw > 0._dp) then
         npair = npair + 1
         type_list(npair) = i
      end if
   end do

   ! Sort this type's list by descending Schwartz value.
   ! Extract values into a plain real array to avoid derived-type
   ! array section temporaries in the index_sort call.
   allocate(pair_order(npair))
   block
      real(dp) :: schw_vals(npair)
      integer  :: kk
      do kk = 1, npair
         schw_vals(kk) = shprs_tmp(type_list(kk))%schw
      end do
      call index_sort(npair, schw_vals, pair_order)
   end block

   ! Pack into final arrays in sorted order
   do i = 1, npair
      nprims = shprs_tmp(type_list(pair_order(i)))%nzz
      shprs_final(jj+i) = shprs_tmp(type_list(pair_order(i)))
      shprs_final(jj+i)%zz1 = ii + 1
      shprs_final(jj+i)%zzn = ii + nprims
      zz1o = shprs_tmp(type_list(pair_order(i)))%zz1
      zzno = shprs_tmp(type_list(pair_order(i)))%zzn
      pprs_final(ii+1 : ii+nprims) = pprs_tmp(zz1o:zzno)
      ! Update parpair to point into final shprs
      pprs_final(ii+1:ii+nprims)%parpair = jj + i
      ii = ii + nprims
      pair_idx(t)%idx(i) = jj + i
   end do

   npairs_by_type(t) = npair
   jj = jj + npair
   deallocate(pair_order)

end do

deallocate(type_list)

! Move final arrays into module-level shprs/pprs
! (deallocate the tmp copies made at the start of pass 1 first)
deallocate(shprs, pprs)
allocate(shprs(nshellpairs))
allocate(pprs(nprimpairs))
shprs = shprs_final
pprs  = pprs_final
deallocate(shprs_final, pprs_final)

! Deallocate temporary arrays from precalcs_kabs
deallocate(shprs_tmp, pprs_tmp)

write(9,'(A,I8)') "Significant shell pairs after screening: ", nshellpairs
flush(9)

end subroutine cmpt2e_diag
