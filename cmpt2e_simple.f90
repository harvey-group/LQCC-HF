subroutine cmpt2e_simple()
! ================================================================
! Reference two-electron integrals via McMurchie-Davidson.
! Computes all ERIs into a full (nb,nb,nb,nb) array, then
! compares against the production packed store eri.
! ================================================================
use constants
use molprops
use shell_details
use boys,               only: boys_n
use simple_ints_helpers
implicit none

integer  :: ish, jsh, ksh, lsh, ic, jc, kc, lc
integer  :: ip, jp, kp, lp
integer  :: ncart_i, ncart_j, ncart_k, ncart_l
integer  :: nsph_i, nsph_j, nsph_k, nsph_l
integer  :: lmn_i(3,6), lmn_j(3,6), lmn_k(3,6), lmn_l(3,6)
integer  :: li,mi,ni, lj,mj,nj, lk,mk,nk, ll,ml,nl
integer  :: ia, ja, ka, la, ii, jj, kk, ll2, max_bn, lsh_max
real(dp) :: alpha, beta, gamma_c, delta, p, q, alph
real(dp) :: RA(3), RB(3), RC(3), RD(3), Px(3), Qx(3), PQ(3), PQ2
real(dp) :: da, db, dc, dd, val
real(dp), allocatable :: boysfn(:)
real(dp), allocatable :: full_ref(:,:,:,:)
real(dp), allocatable :: full_prod(:,:,:,:)

! Cartesian integral block (up to 6x6x6x6 for dddd)
real(dp) :: cart(6,6,6,6)
! Intermediate arrays for D-shell spherical transformation
real(dp) :: tmp1(6,6,6,6), tmp2(6,6,6,6)

! For comparison
integer  :: i_ao, j_ao, k_ao, l_ao, kl
real(dp) :: err, maxerr_all
integer(i8b) :: nmissing

write(9,*)
write(9,*) "=== McMurchie-Davidson reference 2e integrals ==="
write(9,'(A,I0,A,I0)') " Shells: ", nsh, "   Basis functions: ", nb
write(9,'(A,F8.1,A)') " Full array size: ", real(nb,dp)**4 * 8._dp / 1.e6_dp, " MB"
flush(9)

allocate(full_ref(nb,nb,nb,nb))
full_ref = 0._dp

! Maximum Boys function order: sum of max angular momenta over 4 shells
! For dddd: 2+2+2+2 = 8
allocate(boysfn(0:8))

! ================================================================
! Loop over unique shell quartets
! (ish >= jsh, ksh >= lsh, bra_pair >= ket_pair)
! ================================================================
do ish = 1, nsh
   do jsh = 1, ish

      call shell_cart_info(shells(ish)%shtyp, nsph_i, ncart_i, lmn_i)
      call shell_cart_info(shells(jsh)%shtyp, nsph_j, ncart_j, lmn_j)
      RA = shells(ish)%xsh
      RB = shells(jsh)%xsh

      do ksh = 1, ish
         lsh_max = merge(ksh, jsh, ksh < ish)
         do lsh = 1, lsh_max

            call shell_cart_info(shells(ksh)%shtyp, nsph_k, ncart_k, lmn_k)
            call shell_cart_info(shells(lsh)%shtyp, nsph_l, ncart_l, lmn_l)
            RC = shells(ksh)%xsh
            RD = shells(lsh)%xsh

            cart = 0._dp

            ! Loop over primitive quartets
            do ip = 1, shells(ish)%nzet
               do jp = 1, shells(jsh)%nzet
                  alpha = shells(ish)%zeta(ip)
                  beta  = shells(jsh)%zeta(jp)
                  p = alpha + beta
                  Px = (alpha*RA + beta*RB) / p

                  do kp = 1, shells(ksh)%nzet
                     do lp = 1, shells(lsh)%nzet
                        gamma_c = shells(ksh)%zeta(kp)
                        delta   = shells(lsh)%zeta(lp)
                        q    = gamma_c + delta
                        alph = p * q / (p + q)
                        Qx   = (gamma_c*RC + delta*RD) / q
                        PQ   = Px - Qx
                        PQ2  = PQ(1)**2 + PQ(2)**2 + PQ(3)**2

                        max_bn = ang_mom_max(shells(ish)%shtyp) &
                               + ang_mom_max(shells(jsh)%shtyp) &
                               + ang_mom_max(shells(ksh)%shtyp) &
                               + ang_mom_max(shells(lsh)%shtyp)
                        call boys_n(max_bn, alph*PQ2, boysfn)

                        ! Loop over Cartesian component quartets
                        do ic = 1, ncart_i
                           li=lmn_i(1,ic); mi=lmn_i(2,ic); ni=lmn_i(3,ic)
                           da = shells(ish)%djk(ip)
                           if (shells(ish)%shtyp==SHTYP_L .and. ic>1) da=da*shells(ish)%djkl(ip)

                           do jc = 1, ncart_j
                              lj=lmn_j(1,jc); mj=lmn_j(2,jc); nj=lmn_j(3,jc)
                              db = shells(jsh)%djk(jp)
                              if (shells(jsh)%shtyp==SHTYP_L .and. jc>1) db=db*shells(jsh)%djkl(jp)

                              do kc = 1, ncart_k
                                 lk=lmn_k(1,kc); mk=lmn_k(2,kc); nk=lmn_k(3,kc)
                                 dc = shells(ksh)%djk(kp)
                                 if (shells(ksh)%shtyp==SHTYP_L .and. kc>1) dc=dc*shells(ksh)%djkl(kp)

                                 do lc = 1, ncart_l
                                    ll=lmn_l(1,lc); ml=lmn_l(2,lc); nl=lmn_l(3,lc)
                                    dd = shells(lsh)%djk(lp)
                                    if (shells(lsh)%shtyp==SHTYP_L .and. lc>1) dd=dd*shells(lsh)%djkl(lp)

                                    val = eri_prim(li,mi,ni,lj,mj,nj,lk,mk,nk,ll,ml,nl, &
                                                   alpha,RA,beta,RB,gamma_c,RC,delta,RD,boysfn)
                                    cart(ic,jc,kc,lc) = cart(ic,jc,kc,lc) + val*da*db*dc*dd

                                 end do
                              end do
                           end do
                        end do

                     end do ! lp
                  end do ! kp
               end do ! jp
            end do ! ip

            ! --------------------------------------------------------
            ! Spherical harmonic transformation for D shells
            ! Apply matharmond(:,is) on each D-shell index.
            ! matharmond(ic,is): ic=1..6 Cartesian, is=1..5 spherical.
            ! sph(is) = sum_{ic=1}^{6} cart(ic) * matharmond(ic, is)
            ! --------------------------------------------------------
            call transform_d_shells_4idx(cart, &
               shells(ish)%shtyp, shells(jsh)%shtyp, &
               shells(ksh)%shtyp, shells(lsh)%shtyp, &
               nsph_i, nsph_j, nsph_k, nsph_l, &
               ncart_i, ncart_j, ncart_k, ncart_l, &
               tmp1, tmp2)

            ! Store in full array with 8-fold symmetry
            ia = shells(ish)%aosh
            ja = shells(jsh)%aosh
            ka = shells(ksh)%aosh
            la = shells(lsh)%aosh

            do ii = 1, nsph_i
            do jj = 1, nsph_j
            do kk = 1, nsph_k
            do ll2 = 1, nsph_l
               val = cart(ii,jj,kk,ll2)
               full_ref(ia+ii-1,ja+jj-1,ka+kk-1,la+ll2-1) = val
               full_ref(ja+jj-1,ia+ii-1,ka+kk-1,la+ll2-1) = val
               full_ref(ia+ii-1,ja+jj-1,la+ll2-1,ka+kk-1) = val
               full_ref(ja+jj-1,ia+ii-1,la+ll2-1,ka+kk-1) = val
               full_ref(ka+kk-1,la+ll2-1,ia+ii-1,ja+jj-1) = val
               full_ref(la+ll2-1,ka+kk-1,ia+ii-1,ja+jj-1) = val
               full_ref(ka+kk-1,la+ll2-1,ja+jj-1,ia+ii-1) = val
               full_ref(la+ll2-1,ka+kk-1,ja+jj-1,ia+ii-1) = val
            end do
            end do
            end do
            end do

         end do ! lsh
      end do ! ksh
   end do ! jsh

   write(9,'(A,I0,A,I0)') "  Shell ", ish, " / ", nsh
   flush(9)
end do ! ish

deallocate(boysfn)

! ================================================================
! Compare against production classified storage
! ================================================================
write(9,*)
write(9,*) "=== 2e integral comparison: production vs reference ==="

! ================================================================
! Build the production full array from the packed store: each
! element (ij|kl) is read from the slot of its unique permutation
! ================================================================
allocate(full_prod(nb,nb,nb,nb))
do l_ao = 1, nb
   do k_ao = 1, nb
      kl = ind2(k_ao,l_ao)
      do j_ao = 1, nb
         do i_ao = 1, nb
            full_prod(i_ao,j_ao,k_ao,l_ao) = eri(ind4(ind2(i_ao,j_ao),kl))
         end do
      end do
   end do
end do

! ================================================================
! Compare full arrays: catches both wrong values and missing integrals
! ================================================================
write(9,*)
write(9,*) "=== 2e integral comparison: production vs reference ==="

maxerr_all = maxval(abs(full_ref - full_prod))
write(9,'(A,ES12.4)') " Max |ref - prod| over all elements = ", maxerr_all

! Count missing integrals: significant in reference but absent in production.
! Use a generous threshold (1e-6) to separate genuinely missing routines
! from integrals legitimately removed by Schwartz screening.
nmissing = 0
do i_ao = 1, nb
   do j_ao = 1, nb
      do k_ao = 1, nb
         do l_ao = 1, nb
            if (abs(full_ref(i_ao,j_ao,k_ao,l_ao)) > 1.e-6_dp .and. &
                abs(full_prod(i_ao,j_ao,k_ao,l_ao)) < 1.e-30_dp) then
               nmissing = nmissing + 1
            end if
         end do
      end do
   end do
end do

write(9,'(A,I0)') " Significant integrals in reference (|val|>1e-6):  ", &
   count(abs(full_ref) > 1.e-6_dp)
write(9,'(A,I0)') " Significant integrals in production (|val|>1e-6): ", &
   count(abs(full_prod) > 1.e-6_dp)
write(9,'(A,I0)') " Missing (|ref|>1e-6, prod=0):                     ", nmissing

! Report by shell-pair-pair type
write(9,*)
write(9,*) "Max error and missing count by bra|ket pair type:"
write(9,'(A6,A6,A14,A10)') " bra", " ket", " max|err|", " nmiss"
call report_by_quartet_type(full_ref, full_prod)

write(9,*)
if (maxerr_all < 1.e-10_dp .and. nmissing == 0) then
   write(9,*) "PASS: all 2e integrals agree to better than 1e-10, none missing"
else if (nmissing > 0) then
   write(9,*) "FAIL: missing integrals detected"
else if (maxerr_all < 1.e-6_dp) then
   write(9,*) "WARNING: max 2e error between 1e-10 and 1e-6"
else
   write(9,*) "FAIL: max 2e error exceeds 1e-6"
end if
flush(9)

deallocate(full_ref, full_prod)

contains

! ================================================================
! Transform D-shell Cartesian indices to spherical harmonics
! in a 4-index integral block.  Applies matharmond on each
! index that belongs to a D shell, leaving others unchanged.
! After transformation, result is stored back in cart(1:nsph_i,
! 1:nsph_j, 1:nsph_k, 1:nsph_l).
! ================================================================
subroutine transform_d_shells_4idx(c, st_i, st_j, st_k, st_l, &
      ni, nj, nk, nl, nci, ncj, nck, ncl, w1, w2)
   real(dp), intent(inout) :: c(6,6,6,6)
   integer,  intent(in)    :: st_i, st_j, st_k, st_l
   integer,  intent(in)    :: ni, nj, nk, nl
   integer,  intent(in)    :: nci, ncj, nck, ncl
   real(dp), intent(out)   :: w1(6,6,6,6), w2(6,6,6,6)
   integer :: ii, jj, kk, ll2, ic

   ! Transform 1st index (bra-left)
   if (st_i == SHTYP_D) then
      w1 = 0._dp
      do ii = 1, 5
         do ic = 1, 6
            w1(ii,1:ncj,1:nck,1:ncl) = w1(ii,1:ncj,1:nck,1:ncl) &
               + matharmond(ic,ii) * c(ic,1:ncj,1:nck,1:ncl)
         end do
      end do
   else
      w1(1:nci,1:ncj,1:nck,1:ncl) = c(1:nci,1:ncj,1:nck,1:ncl)
   end if

   ! Transform 2nd index (bra-right)
   if (st_j == SHTYP_D) then
      w2 = 0._dp
      do jj = 1, 5
         do ic = 1, 6
            w2(1:ni,jj,1:nck,1:ncl) = w2(1:ni,jj,1:nck,1:ncl) &
               + matharmond(ic,jj) * w1(1:ni,ic,1:nck,1:ncl)
         end do
      end do
   else
      w2(1:ni,1:ncj,1:nck,1:ncl) = w1(1:ni,1:ncj,1:nck,1:ncl)
   end if

   ! Transform 3rd index (ket-left)
   if (st_k == SHTYP_D) then
      w1 = 0._dp
      do kk = 1, 5
         do ic = 1, 6
            w1(1:ni,1:nj,kk,1:ncl) = w1(1:ni,1:nj,kk,1:ncl) &
               + matharmond(ic,kk) * w2(1:ni,1:nj,ic,1:ncl)
         end do
      end do
   else
      w1(1:ni,1:nj,1:nck,1:ncl) = w2(1:ni,1:nj,1:nck,1:ncl)
   end if

   ! Transform 4th index (ket-right)
   if (st_l == SHTYP_D) then
      c = 0._dp
      do ll2 = 1, 5
         do ic = 1, 6
            c(1:ni,1:nj,1:nk,ll2) = c(1:ni,1:nj,1:nk,ll2) &
               + matharmond(ic,ll2) * w1(1:ni,1:nj,1:nk,ic)
         end do
      end do
   else
      c(1:ni,1:nj,1:nk,1:ncl) = w1(1:ni,1:nj,1:nk,1:ncl)
   end if

end subroutine transform_d_shells_4idx

! ================================================================
! Report max error and missing count by bra|ket pair type
! ================================================================
subroutine report_by_quartet_type(fref, fprod)
   real(dp), intent(in) :: fref(nb,nb,nb,nb), fprod(nb,nb,nb,nb)
   integer :: ish, jsh, ksh, lsh, ii, jj, kk2, ll2, lsh_max
   integer :: iao, jao, kao, lao, pt_bra, pt_ket
   integer :: si, sj, sk, sl, nsi, nsj, nsk, nsl
   real(dp) :: merr(10,10), e
   integer  :: mcnt(10,10)
   character(len=2) :: pn(10)

   pn = [character(len=2) :: 'SS','SP','SD','SL','PP','PD','PL','DD','DL','LL']
   merr = 0._dp ; mcnt = 0

   do ish = 1, nsh
      do jsh = 1, ish
         pt_bra = pair_type_index(min(shells(ish)%shtyp,shells(jsh)%shtyp), &
                                  max(shells(ish)%shtyp,shells(jsh)%shtyp))
         nsi = nfunc_sph(shells(ish)%shtyp)
         nsj = nfunc_sph(shells(jsh)%shtyp)

         do ksh = 1, ish
            lsh_max = merge(ksh, jsh, ksh < ish)
            do lsh = 1, lsh_max
               pt_ket = pair_type_index(min(shells(ksh)%shtyp,shells(lsh)%shtyp), &
                                        max(shells(ksh)%shtyp,shells(lsh)%shtyp))
               nsk = nfunc_sph(shells(ksh)%shtyp)
               nsl = nfunc_sph(shells(lsh)%shtyp)

               do ii = 0, nsi-1
               do jj = 0, nsj-1
               do kk2 = 0, nsk-1
               do ll2 = 0, nsl-1
                  iao = shells(ish)%aosh + ii
                  jao = shells(jsh)%aosh + jj
                  kao = shells(ksh)%aosh + kk2
                  lao = shells(lsh)%aosh + ll2
                  e = abs(fref(iao,jao,kao,lao) - fprod(iao,jao,kao,lao))
                  merr(pt_bra,pt_ket) = max(merr(pt_bra,pt_ket), e)
                  if (abs(fref(iao,jao,kao,lao)) > 1.e-6_dp .and. &
                      abs(fprod(iao,jao,kao,lao)) < 1.e-30_dp) then
                     mcnt(pt_bra,pt_ket) = mcnt(pt_bra,pt_ket) + 1
                  end if
               end do
               end do
               end do
               end do

            end do
         end do
      end do
   end do

   do pt_bra = 1, 10
      do pt_ket = 1, pt_bra
         if (merr(pt_ket,pt_bra) + merr(pt_bra,pt_ket) > 0._dp .or. &
             mcnt(pt_ket,pt_bra) + mcnt(pt_bra,pt_ket) > 0) then
            e = max(merr(pt_bra,pt_ket), merr(pt_ket,pt_bra))
            kk2 = mcnt(pt_bra,pt_ket) + mcnt(pt_ket,pt_bra)
            write(9,'(A3,A1,A3,ES14.4,I10)') pn(pt_ket),'|',pn(pt_bra), e, kk2
         end if
      end do
   end do
end subroutine report_by_quartet_type

end subroutine cmpt2e_simple
