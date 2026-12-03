
! ================================================================
! Main subroutine: compute reference 1e integrals and compare
! against the production s1e, t1e, v1e matrices.
! ================================================================
subroutine cmpt1e_simple()
use constants
use molprops
use shell_details
use boys,                only: boys_n
use simple_ints_helpers
implicit none

integer  :: ish, jsh, ic, jc, ip, jp, nuc
integer  :: ncart_i, ncart_j, nsph_i, nsph_j
integer  :: li, mi, ni, lj, mj, nj, max_bn
integer  :: lmn_i(3,6), lmn_j(3,6)
integer  :: ia, ja, ii, jj, ptyp, ti, tj
real(dp) :: alpha, beta, p, RA(3), RB(3), RAB(3), Px(3), PC(3), RPC2
real(dp) :: da, db, Sval, Tval, Vval
real(dp), allocatable :: boysfn(:)

real(dp) :: cart_s(6,6), cart_t(6,6), cart_v(6,6)
real(dp) :: half_s(6,6), half_t(6,6), half_v(6,6)
real(dp), allocatable :: s_ref(:,:), t_ref(:,:), v_ref(:,:)

real(dp) :: maxerr_s, maxerr_t, maxerr_v
real(dp) :: etyp_s(10), etyp_t(10), etyp_v(10)
character(len=2) :: pnames(10)

pnames = [character(len=2) :: 'SS','SP','SD','SL','PP','PD','PL','DD','DL','LL']

allocate(s_ref(nb,nb), t_ref(nb,nb), v_ref(nb,nb))
s_ref = 0._dp ;  t_ref = 0._dp ;  v_ref = 0._dp

write(9,*)
write(9,*) "=== McMurchie-Davidson reference 1e integrals ==="
write(9,'(A,I0,A,I0)') " Shells: ", nsh, "   Basis functions: ", nb
flush(9)

do ish = 1, nsh
   do jsh = 1, ish

      RA  = shells(ish)%xsh
      RB  = shells(jsh)%xsh
      RAB = RA - RB

      call shell_cart_info(shells(ish)%shtyp, nsph_i, ncart_i, lmn_i)
      call shell_cart_info(shells(jsh)%shtyp, nsph_j, ncart_j, lmn_j)

      max_bn = ang_mom_max(shells(ish)%shtyp) + ang_mom_max(shells(jsh)%shtyp)
      allocate(boysfn(0:max_bn))

      cart_s = 0._dp ;  cart_t = 0._dp ;  cart_v = 0._dp

      do ip = 1, shells(ish)%nzet
         do jp = 1, shells(jsh)%nzet

            alpha = shells(ish)%zeta(ip)
            beta  = shells(jsh)%zeta(jp)
            p     = alpha + beta
            Px    = (alpha * RA + beta * RB) / p

            do ic = 1, ncart_i
               li = lmn_i(1,ic) ;  mi = lmn_i(2,ic) ;  ni = lmn_i(3,ic)
               da = shells(ish)%djk(ip)
               if (shells(ish)%shtyp == SHTYP_L .and. ic > 1) da = da * shells(ish)%djkl(ip)

               do jc = 1, ncart_j
                  lj = lmn_j(1,jc) ;  mj = lmn_j(2,jc) ;  nj = lmn_j(3,jc)
                  db = shells(jsh)%djk(jp)
                  if (shells(jsh)%shtyp == SHTYP_L .and. jc > 1) db = db * shells(jsh)%djkl(jp)

                  Sval = overlap_prim(alpha,li,mi,ni,beta,lj,mj,nj,RAB) * da * db
                  Tval = kinetic_prim(alpha,li,mi,ni,beta,lj,mj,nj,RAB) * da * db

                  Vval = 0._dp
                  do nuc = 1, natom
                     PC   = Px - atcoords(nuc,:)
                     RPC2 = PC(1)**2 + PC(2)**2 + PC(3)**2
                     call boys_n(li+lj+mi+mj+ni+nj, p*RPC2, boysfn)
                     Vval = Vval - nuccharges(nuc) * &
                            nuclear_prim(li,mi,ni,lj,mj,nj,alpha,beta,RAB,p,PC,boysfn)
                  end do
                  Vval = Vval * da * db

                  cart_s(ic,jc) = cart_s(ic,jc) + Sval
                  cart_t(ic,jc) = cart_t(ic,jc) + Tval
                  cart_v(ic,jc) = cart_v(ic,jc) + Vval
               end do
            end do

         end do
      end do

      deallocate(boysfn)

      ! --------------------------------------------------------
      ! Spherical harmonic transformation for D shells.
      ! matharmond(ic, is):  ic = 1..6 Cartesian,  is = 1..5 spherical.
      ! sph(is) = sum_{ic} cart(ic) * matharmond(ic, is)
      ! In Fortran: sph(is) = sum( cart(1:6) * matharmond(:, is) )
      ! --------------------------------------------------------

      ! Transform bra (first index)
      half_s = 0._dp ; half_t = 0._dp ; half_v = 0._dp
      if (shells(ish)%shtyp == SHTYP_D) then
         do ii = 1, 5
            do jc = 1, ncart_j
               half_s(ii,jc) = sum(cart_s(1:6,jc) * matharmond(:,ii))
               half_t(ii,jc) = sum(cart_t(1:6,jc) * matharmond(:,ii))
               half_v(ii,jc) = sum(cart_v(1:6,jc) * matharmond(:,ii))
            end do
         end do
      else
         half_s(1:ncart_i,1:ncart_j) = cart_s(1:ncart_i,1:ncart_j)
         half_t(1:ncart_i,1:ncart_j) = cart_t(1:ncart_i,1:ncart_j)
         half_v(1:ncart_i,1:ncart_j) = cart_v(1:ncart_i,1:ncart_j)
      end if

      ! Transform ket (second index) and store
      ia = shells(ish)%aosh
      ja = shells(jsh)%aosh

      if (shells(jsh)%shtyp == SHTYP_D) then
         do ii = 1, nsph_i
            do jj = 1, 5
               s_ref(ia+ii-1,ja+jj-1) = sum(half_s(ii,1:6) * matharmond(:,jj))
               t_ref(ia+ii-1,ja+jj-1) = sum(half_t(ii,1:6) * matharmond(:,jj))
               v_ref(ia+ii-1,ja+jj-1) = sum(half_v(ii,1:6) * matharmond(:,jj))
            end do
         end do
      else
         do ii = 1, nsph_i
            do jj = 1, nsph_j
               s_ref(ia+ii-1,ja+jj-1) = half_s(ii,jj)
               t_ref(ia+ii-1,ja+jj-1) = half_t(ii,jj)
               v_ref(ia+ii-1,ja+jj-1) = half_v(ii,jj)
            end do
         end do
      end if

      ! Symmetrise
      if (ish /= jsh) then
         do ii = 1, nsph_i
            do jj = 1, nsph_j
               s_ref(ja+jj-1,ia+ii-1) = s_ref(ia+ii-1,ja+jj-1)
               t_ref(ja+jj-1,ia+ii-1) = t_ref(ia+ii-1,ja+jj-1)
               v_ref(ja+jj-1,ia+ii-1) = v_ref(ia+ii-1,ja+jj-1)
            end do
         end do
      end if

   end do
end do

! ================================================================
! Comparison
! ================================================================
write(9,*)
write(9,*) "=== 1e integral comparison: production vs reference ==="

maxerr_s = maxval(abs(s1e - s_ref))
maxerr_t = maxval(abs(t1e - t_ref))
maxerr_v = maxval(abs(v1e - v_ref))

write(9,'(A,ES12.4)') " Max |dS| = ", maxerr_s
write(9,'(A,ES12.4)') " Max |dT| = ", maxerr_t
write(9,'(A,ES12.4)') " Max |dV| = ", maxerr_v

! Breakdown by shell-pair type
etyp_s = 0._dp ;  etyp_t = 0._dp ;  etyp_v = 0._dp

do ish = 1, nsh
   do jsh = 1, ish
      ti = min(shells(ish)%shtyp, shells(jsh)%shtyp)
      tj = max(shells(ish)%shtyp, shells(jsh)%shtyp)
      ptyp = pair_type_index(ti,tj)
      ia = shells(ish)%aosh ;  ja = shells(jsh)%aosh
      nsph_i = nfunc_sph(shells(ish)%shtyp)
      nsph_j = nfunc_sph(shells(jsh)%shtyp)
      do ii = 0, nsph_i-1
         do jj = 0, nsph_j-1
            etyp_s(ptyp) = max(etyp_s(ptyp), abs(s1e(ia+ii,ja+jj) - s_ref(ia+ii,ja+jj)))
            etyp_t(ptyp) = max(etyp_t(ptyp), abs(t1e(ia+ii,ja+jj) - t_ref(ia+ii,ja+jj)))
            etyp_v(ptyp) = max(etyp_v(ptyp), abs(v1e(ia+ii,ja+jj) - v_ref(ia+ii,ja+jj)))
         end do
      end do
   end do
end do

write(9,*)
write(9,'(A4,3A14)') "Type", "max|dS|", "max|dT|", "max|dV|"
do ii = 1, 10
   if (etyp_s(ii)+etyp_t(ii)+etyp_v(ii) > 0._dp) &
      write(9,'(A4,3ES14.4)') pnames(ii), etyp_s(ii), etyp_t(ii), etyp_v(ii)
end do

write(9,*)
if (max(maxerr_s, maxerr_t, maxerr_v) < 1.e-10_dp) then
   write(9,*) "PASS: all 1e integrals agree to better than 1e-10"
else if (max(maxerr_s, maxerr_t, maxerr_v) < 1.e-6_dp) then
   write(9,*) "WARNING: max 1e error between 1e-10 and 1e-6"
else
   write(9,*) "FAIL: max 1e error exceeds 1e-6"
end if
flush(9)

deallocate(s_ref, t_ref, v_ref)

end subroutine cmpt1e_simple
