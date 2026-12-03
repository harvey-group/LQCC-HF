subroutine cmpt1e()
! Driver for computing all one-electron integrals: overlap (S),
! kinetic energy (T), and nuclear attraction (V).
!
! Loops over ALL shell pairs in shprs_tmp (primitive-pair-screened but
! not yet Schwartz-screened), ensuring no shell pair is missed. This
! routine must be called after precalcs_kabs() and before cmpt2e_diag()
! deallocates shprs_tmp/pprs_tmp.
!
! Results are scattered into the full nb x nb matrices s1e, t1e, v1e
! with both triangles filled by symmetry.
use constants
use molprops
use shell_details
use shell_pairs
use one_electron_terms
implicit none

integer :: ab, ao1, ao2, i, ii, jj, t
real(dp) :: maxdev

! Integral buffers sized for the largest shell-pair output
real(dp) :: sss, tss, vss
real(dp) :: ssp(3),  tsp(3),  vsp(3)
real(dp) :: ssd(5),  tsd(5),  vsd(5)
real(dp) :: ssl(4),  tsl(4),  vsl(4)
real(dp) :: spp(3,3),tpp(3,3),vpp(3,3)
real(dp) :: spd(3,5),tpd(3,5),vpd(3,5)
real(dp) :: spl(3,4),tpl(3,4),vpl(3,4)
real(dp) :: sdd(5,5),tdd(5,5),vdd(5,5)
real(dp) :: sdl(5,4),tdl(5,4),vdl(5,4)
real(dp) :: sll(4,4),tll(4,4),vll(4,4)

allocate(s1e(nb,nb), t1e(nb,nb), v1e(nb,nb))
s1e = 0._dp
t1e = 0._dp
v1e = 0._dp

do ab = 1, size(shprs_tmp)
   t   = shprs_tmp(ab)%typ
   ao1 = shprs_tmp(ab)%aosh1
   ao2 = shprs_tmp(ab)%aosh2

      select case (t)

      case (TYP_SS)
         call s_s_1e_terms(ab, sss, tss, vss)
         s1e(ao1,ao2) = sss ;  s1e(ao2,ao1) = sss
         t1e(ao1,ao2) = tss ;  t1e(ao2,ao1) = tss
         v1e(ao1,ao2) = vss ;  v1e(ao2,ao1) = vss

      case (TYP_SP)
         call s_p_1e_terms(ab, ssp, tsp, vsp)
         do ii = 1, 3
            s1e(ao1, ao2+ii-1) = ssp(ii) ;  s1e(ao2+ii-1, ao1) = ssp(ii)
            t1e(ao1, ao2+ii-1) = tsp(ii) ;  t1e(ao2+ii-1, ao1) = tsp(ii)
            v1e(ao1, ao2+ii-1) = vsp(ii) ;  v1e(ao2+ii-1, ao1) = vsp(ii)
         end do

      case (TYP_SD)
         call s_d_1e_terms(ab, ssd, tsd, vsd)
         do ii = 1, 5
            s1e(ao1, ao2+ii-1) = ssd(ii) ;  s1e(ao2+ii-1, ao1) = ssd(ii)
            t1e(ao1, ao2+ii-1) = tsd(ii) ;  t1e(ao2+ii-1, ao1) = tsd(ii)
            v1e(ao1, ao2+ii-1) = vsd(ii) ;  v1e(ao2+ii-1, ao1) = vsd(ii)
         end do

      case (TYP_SL)
         call s_l_1e_terms(ab, ssl, tsl, vsl)
         do ii = 1, 4
            s1e(ao1, ao2+ii-1) = ssl(ii) ;  s1e(ao2+ii-1, ao1) = ssl(ii)
            t1e(ao1, ao2+ii-1) = tsl(ii) ;  t1e(ao2+ii-1, ao1) = tsl(ii)
            v1e(ao1, ao2+ii-1) = vsl(ii) ;  v1e(ao2+ii-1, ao1) = vsl(ii)
         end do

      case (TYP_PP)
         call p_p_1e_terms(ab, spp, tpp, vpp)
         do ii = 1, 3
            do jj = 1, 3
               s1e(ao1+ii-1, ao2+jj-1) = spp(ii,jj)
               s1e(ao2+jj-1, ao1+ii-1) = spp(ii,jj)
               t1e(ao1+ii-1, ao2+jj-1) = tpp(ii,jj)
               t1e(ao2+jj-1, ao1+ii-1) = tpp(ii,jj)
               v1e(ao1+ii-1, ao2+jj-1) = vpp(ii,jj)
               v1e(ao2+jj-1, ao1+ii-1) = vpp(ii,jj)
            end do
         end do

      case (TYP_PD)
         call p_d_1e_terms(ab, spd, tpd, vpd)
         do ii = 1, 3
            do jj = 1, 5
               s1e(ao1+ii-1, ao2+jj-1) = spd(ii,jj)
               s1e(ao2+jj-1, ao1+ii-1) = spd(ii,jj)
               t1e(ao1+ii-1, ao2+jj-1) = tpd(ii,jj)
               t1e(ao2+jj-1, ao1+ii-1) = tpd(ii,jj)
               v1e(ao1+ii-1, ao2+jj-1) = vpd(ii,jj)
               v1e(ao2+jj-1, ao1+ii-1) = vpd(ii,jj)
            end do
         end do

      case (TYP_PL)
         call p_l_1e_terms(ab, spl, tpl, vpl)
         do ii = 1, 3
            do jj = 1, 4
               s1e(ao1+ii-1, ao2+jj-1) = spl(ii,jj)
               s1e(ao2+jj-1, ao1+ii-1) = spl(ii,jj)
               t1e(ao1+ii-1, ao2+jj-1) = tpl(ii,jj)
               t1e(ao2+jj-1, ao1+ii-1) = tpl(ii,jj)
               v1e(ao1+ii-1, ao2+jj-1) = vpl(ii,jj)
               v1e(ao2+jj-1, ao1+ii-1) = vpl(ii,jj)
            end do
         end do

      case (TYP_DD)
         call d_d_1e_terms(ab, sdd, tdd, vdd)
         do ii = 1, 5
            do jj = 1, 5
               s1e(ao1+ii-1, ao2+jj-1) = sdd(ii,jj)
               s1e(ao2+jj-1, ao1+ii-1) = sdd(ii,jj)
               t1e(ao1+ii-1, ao2+jj-1) = tdd(ii,jj)
               t1e(ao2+jj-1, ao1+ii-1) = tdd(ii,jj)
               v1e(ao1+ii-1, ao2+jj-1) = vdd(ii,jj)
               v1e(ao2+jj-1, ao1+ii-1) = vdd(ii,jj)
            end do
         end do

      case (TYP_DL)
         call d_l_1e_terms(ab, sdl, tdl, vdl)
         do ii = 1, 5
            do jj = 1, 4
               s1e(ao1+ii-1, ao2+jj-1) = sdl(ii,jj)
               s1e(ao2+jj-1, ao1+ii-1) = sdl(ii,jj)
               t1e(ao1+ii-1, ao2+jj-1) = tdl(ii,jj)
               t1e(ao2+jj-1, ao1+ii-1) = tdl(ii,jj)
               v1e(ao1+ii-1, ao2+jj-1) = vdl(ii,jj)
               v1e(ao2+jj-1, ao1+ii-1) = vdl(ii,jj)
            end do
         end do

      case (TYP_LL)
         call l_l_1e_terms(ab, sll, tll, vll)
         do ii = 1, 4
            do jj = 1, 4
               s1e(ao1+ii-1, ao2+jj-1) = sll(ii,jj)
               s1e(ao2+jj-1, ao1+ii-1) = sll(ii,jj)
               t1e(ao1+ii-1, ao2+jj-1) = tll(ii,jj)
               t1e(ao2+jj-1, ao1+ii-1) = tll(ii,jj)
               v1e(ao1+ii-1, ao2+jj-1) = vll(ii,jj)
               v1e(ao2+jj-1, ao1+ii-1) = vll(ii,jj)
            end do
         end do

      end select
end do

! Every basis function must be normalised: S(i,i) = 1. A normalisation
! convention that does not match matharmon (see buildharmon and normalize)
! shows up here, and not in the energy, which is invariant to the scaling of
! the basis functions.
maxdev = 0._dp
do i = 1, nb
   maxdev = max(maxdev, abs(s1e(i,i) - 1._dp))
end do
if (maxdev > 1.e-10_dp) then
   write(9,'(A,ES10.2)') " ERROR: basis functions not normalised, max|S(i,i)-1| =", maxdev
   stop "cmpt1e: basis functions not normalised"
end if

! --- Diagnostic output ---
if (prtlevl >= 3) then
   write(9,*)
   write(9,*) "One-electron matrix elements:"
   write(9,*) "Overlap:"
   do i = 1, nb
      if (nb <= 10) then
         write(9,'(I4,10F13.7)') i, s1e(i,:)
      else
         write(9,'(I4,10F13.7)') i, s1e(i,1:10)
         write(9,'(4X,10F13.7)')    s1e(i,11:)
      end if
   end do
   write(9,*) "Kinetic energy:"
   do i = 1, nb
      if (nb <= 10) then
         write(9,'(I4,10F13.7)') i, t1e(i,:)
      else
         write(9,'(I4,10F13.7)') i, t1e(i,1:10)
         write(9,'(4X,10F13.7)')    t1e(i,11:)
      end if
   end do
   write(9,*) "Nuclear attraction:"
   do i = 1, nb
      if (nb <= 10) then
         write(9,'(I4,10F13.7)') i, v1e(i,:)
      else
         write(9,'(I4,10F13.7)') i, v1e(i,1:10)
         write(9,'(4X,10F13.7)')    v1e(i,11:)
      end if
   end do
   write(9,*) "End of one-electron matrix elements"
end if

end subroutine cmpt1e
