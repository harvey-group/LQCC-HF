subroutine df_rhf_gradient()
! ================================================================
! Nuclear gradient of the density-fitted RHF energy (GRADIENT Y after
! DENSITYFIT Y): the exact derivative of the energy LQCC computes, with
! J and K fitted in the Coulomb metric (Weigend, PCCP 4, 4285 (2002)),
! including the response of the auxiliary basis (it moves with the atoms).
!
! With D = 2 C_occ C_occ^T and the energy-weighted density
! W = 2 sum_i e_i c_i c_i^T (canonical orbitals), the five terms are
!   nuc    nuclear repulsion
!   hcore  sum_mu nu D_mu nu (T' + V')_mu nu, where V' includes the
!          derivative of the attraction operator with respect to each
!          nucleus (via -(dA + dB), see module oe_integrals)
!   pulay  -sum_mu nu W_mu nu S'_mu nu
!   J      E_J = 1/2 d^T V^-1 d, d_P = sum D_mu nu (mu nu|P), V = (P|Q):
!             dE_J = sum_P c_P sum_mu nu D_mu nu (mu nu|P)'
!                    - 1/2 sum_PQ c_P c_Q (P|Q)',          c = V^-1 d
!   K      E_K = -sum_ij (ij|ij)_DF = -sum_ij sum_PQ (ij|P) [V^-1]_PQ (Q|ij):
!             dE_K = -2 sum_Q sum_mu nu Gam^Q_mu nu (mu nu|Q)'
!                    + sum_PQ [sum_ij c^P_ij c^Q_ij] (P|Q)'
!          with c^Q_ij = sum_P [V^-1]_QP (P|ij) and
!          Gam^Q = C_occ c^Q C_occ^T (an AO matrix for every Q).
! The derivative MO coefficients do not appear: the orbitals are
! variational, and the orthonormality constraint gives the Pulay term.
!
! The fitted integrals B = T L^-T (df_setup, V = L L^T) give everything
! without recomputing (mu nu|P):
!   B^T D = L^-1 d        ->  c = L^-T (B^T D)
!   B L^-1 = T V^-1       ->  its MO transform is c^Q_ij
! B L^-1 overwrites bdf (B is no longer needed after the SCF; correlated
! methods rebuild bdf with their own auxiliary basis).
!
! The derivative integrals come from df3_deriv_block and df2_deriv_block
! (module df_integrals) and oe_cart_deriv (module oe_integrals). The three-
! centre loop runs over the same screened shell-pair list (shprs) as the
! energy, so the gradient is that of the energy as computed. Each
! derivative is assigned to the atoms carrying the shells; the auxiliary
! centre gets -(dA + dB) (translational invariance).
!
! Output: the gradient in Eh/bohr per atom; with PRINT >= 2 also the five
! terms (for comparison with tests/dfrhf_grad_reference_pyscf.out); and the
! sum over atoms, which must vanish (translational invariance).
! ================================================================
use constants
use molprops
use shell_details
use shell_pairs
use aux_basis_set
use df_integrals
use oe_integrals
use timing_mod
implicit none

integer  :: a, b, i, q, info, mu, nu
real(dp) :: r(3), rr
real(dp) :: gnuc(3,natom), ghc(3,natom), gpul(3,natom), gj(3,natom), gk(3,natom), gtot(3,natom)
real(dp), allocatable :: dmat(:,:), wmat(:,:), cocc(:,:), dpk(:), cfit(:), zocc(:,:), mk(:,:)
real(dp), allocatable :: bq(:,:), xq(:,:), yq(:,:), zq(:,:), gq(:,:)
character(len=6), parameter :: tname(5) = (/ 'nuc   ', 'hcore ', 'pulay ', 'J     ', 'K     ' /)

write(9,*)
write(9,'(A)') " DF-RHF nuclear gradient"
flush(9)

! ---------------- densities ----------------
allocate(dmat(nb,nb), wmat(nb,nb), cocc(nb,nocc))
cocc = cij(:,1:nocc)
call dgemm('N', 'T', nb, nb, nocc, 2._dp, cocc, nb, cocc, nb, 0._dp, dmat, nb)
allocate(xq(nb,nocc))
do i = 1, nocc
   xq(:,i) = moen(i) * cocc(:,i)                 ! e_i c_i
end do
call dgemm('N', 'T', nb, nb, nocc, 2._dp, xq, nb, cocc, nb, 0._dp, wmat, nb)
deallocate(xq)

! ---------------- nuclear repulsion ----------------
gnuc = 0._dp
do a = 1, natom
   do b = 1, natom
      if (b == a) cycle
      r  = atcoords(a,:) - atcoords(b,:)
      rr = sqrt(sum(r**2))
      gnuc(:,a) = gnuc(:,a) - nuccharges(a) * nuccharges(b) * r / rr**3
   end do
end do

! ---------------- one-electron terms: hcore and pulay ----------------
call oe_grad_terms(dmat, wmat, ghc, gpul)
call time_checker(-1, "Gradient, one-electron terms:")

! ---------------- fitting coefficients ----------------
! Metric and its Cholesky factor again (df_setup does not keep it)
call cmpt_df_metric()
call dpotrf('L', naux, vmetric, naux, info)
if (info /= 0) stop "df_rhf_gradient: (P|Q) not positive definite"

! J: c = L^-T (B^T D), with D packed (off-diagonal pairs twice)
allocate(dpk(nb2), cfit(naux))
do mu = 1, nb
   do nu = 1, mu
      dpk(ind2(mu,nu)) = dmat(mu,nu)
      if (nu /= mu) dpk(ind2(mu,nu)) = 2._dp * dmat(mu,nu)
   end do
end do
call dgemv_t_omp(nb2, naux, bdf, nb2, dpk, cfit)          ! OpenMP blocks (blas_omp.f90)
call dtrsv('L', 'T', 'N', naux, vmetric, naux, cfit, 1)
deallocate(dpk)

! K: bdf <- B L^-1 (= T V^-1); then per Q the MO block c^Q_ij (kept in
! zocc for the metric term) and Gam^Q, packed back into column Q of bdf
call dtrsm('R', 'L', 'N', 'N', nb2, naux, 1._dp, vmetric, naux, bdf, nb2)
allocate(zocc(nocc*nocc, naux))
!$OMP PARALLEL DEFAULT(SHARED) PRIVATE(q, mu, nu, bq, xq, yq, zq, gq)
allocate(bq(nb,nb), xq(nb,nocc), yq(nb,nocc), zq(nocc,nocc), gq(nb,nb))
!$OMP DO SCHEDULE(DYNAMIC)
do q = 1, naux
   do mu = 1, nb
      do nu = 1, mu
         bq(mu,nu) = bdf(ind2(mu,nu), q)
         bq(nu,mu) = bq(mu,nu)
      end do
   end do
   call dgemm('N', 'N', nb, nocc, nb, 1._dp, bq, nb, cocc, nb, 0._dp, xq, nb)
   call dgemm('T', 'N', nocc, nocc, nb, 1._dp, cocc, nb, xq, nb, 0._dp, zq, nocc)   ! c^Q_ij
   zocc(:,q) = reshape(zq, (/ nocc*nocc /))
   call dgemm('N', 'N', nb, nocc, nocc, 1._dp, cocc, nb, zq, nocc, 0._dp, yq, nb)
   call dgemm('N', 'T', nb, nb, nocc, 1._dp, yq, nb, cocc, nb, 0._dp, gq, nb)     ! Gam^Q
   do mu = 1, nb
      do nu = 1, mu
         bdf(ind2(mu,nu), q) = gq(mu,nu)
      end do
   end do
end do
!$OMP END DO
deallocate(bq, xq, yq, zq, gq)
!$OMP END PARALLEL
deallocate(vmetric)

! Metric-term coefficients of K: mk(P,Q) = sum_ij c^P_ij c^Q_ij
allocate(mk(naux,naux))
call dgemm_tn_omp(naux, naux, nocc*nocc, zocc, nocc*nocc, zocc, nocc*nocc, mk, naux)
deallocate(zocc)
call time_checker(-1, "Gradient, fitting coefficients:")

! ---------------- two-electron terms: J and K ----------------
call df3_gradient(dmat, cfit, gj, gk)
call time_checker(-1, "Gradient, three-centre derivative integrals:")
call df2_gradient(cfit, mk, gj, gk)
call time_checker(-1, "Gradient, metric derivative integrals:")

! ---------------- output ----------------
gtot = gnuc + ghc + gpul + gj + gk
write(9,'(A)') " DF-RHF gradient (Eh/bohr)"
write(9,'(A)') "  atom              x                 y                 z"
do a = 1, natom
   write(9,'(I5,1X,A3,3F18.10)') a, atlabels(a), gtot(:,a)
end do
write(9,'(A,3ES10.1)') " Sum over atoms (translational invariance, must vanish):", &
     sum(gtot(1,:)), sum(gtot(2,:)), sum(gtot(3,:))
if (prtlevl >= 2) then
   do i = 1, 5
      write(9,'(A,A)') " Gradient term ", trim(tname(i))
      do a = 1, natom
         select case (i)
         case (1) ; r = gnuc(:,a)
         case (2) ; r = ghc(:,a)
         case (3) ; r = gpul(:,a)
         case (4) ; r = gj(:,a)
         case (5) ; r = gk(:,a)
         end select
         write(9,'(I5,1X,A3,3F18.10)') a, atlabels(a), r
      end do
   end do
end if
flush(9)

deallocate(dmat, wmat, cocc, cfit, mk)

contains




subroutine df3_gradient(dm, cf, gjj, gkk)
! J and K three-centre terms: sum over the screened shell pairs (shprs, as
! in df_setup; factor 2 for sh1 /= sh2) and all auxiliary shells of
!    J: c_Q sum D_mu nu (mu nu|Q)'      K: -2 sum Gam^Q_mu nu (mu nu|Q)'
! with Gam^Q read from bdf (packed, see above).
real(dp), intent(in)    :: dm(nb,nb), cf(naux)
real(dp), intent(out)   :: gjj(3,natom), gkk(3,natom)
integer  :: abp, ka, n1, n2, nc, a1, a2, aa, ata, atb, atc, ii, jj, cc, xx, ce
real(dp) :: fac, vj(3,2), vk(3,2)
real(dp) :: d3(5,5,9,3,2), gam(5,5)

gjj = 0._dp ; gkk = 0._dp
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) DEFAULT(SHARED) &
!$OMP    PRIVATE(ka, n1, n2, nc, a1, a2, aa, ata, atb, atc, ii, jj, cc, xx, ce, fac, vj, vk, d3, gam) &
!$OMP    REDUCTION(+:gjj, gkk)
do abp = 1, nshellpairs
   n1 = 2*shprs(abp)%l1 + 1 ; a1 = shprs(abp)%aosh1
   n2 = 2*shprs(abp)%l2 + 1 ; a2 = shprs(abp)%aosh2
   ata = shells(shprs(abp)%sh1)%atsh ; atb = shells(shprs(abp)%sh2)%atsh
   fac = 2._dp
   if (shprs(abp)%samesh) fac = 1._dp
   do ka = 1, nauxsh
      nc = 2*auxshells(ka)%l + 1 ; aa = auxshells(ka)%aofirst
      atc = auxshells(ka)%atsh
      call df3_deriv_block(abp, ka, d3(1:n1,1:n2,1:nc,:,:))
      vj = 0._dp ; vk = 0._dp
      do cc = 1, nc
         do jj = 1, n2
            do ii = 1, n1
               gam(ii,jj) = bdf(ind2(a1+ii-1, a2+jj-1), aa+cc-1)
            end do
         end do
         do ce = 1, 2
            do xx = 1, 3
               do jj = 1, n2
                  do ii = 1, n1
                     vj(xx,ce) = vj(xx,ce) + cf(aa+cc-1) * dm(a1+ii-1, a2+jj-1) * d3(ii,jj,cc,xx,ce)
                     vk(xx,ce) = vk(xx,ce) - 2._dp * gam(ii,jj) * d3(ii,jj,cc,xx,ce)
                  end do
               end do
            end do
         end do
      end do
      gjj(:,ata) = gjj(:,ata) + fac * vj(:,1)
      gjj(:,atb) = gjj(:,atb) + fac * vj(:,2)
      gjj(:,atc) = gjj(:,atc) - fac * (vj(:,1) + vj(:,2))
      gkk(:,ata) = gkk(:,ata) + fac * vk(:,1)
      gkk(:,atb) = gkk(:,atb) + fac * vk(:,2)
      gkk(:,atc) = gkk(:,atc) - fac * (vk(:,1) + vk(:,2))
   end do
end do
!$OMP END PARALLEL DO
end subroutine df3_gradient


subroutine df2_gradient(cf, mkk, gjj, gkk)
! J and K metric terms: sum_PQ M_PQ (P|Q)' with M_J = -1/2 c c^T and
! M_K = mkk; d/dP (P|Q) from df2_deriv_block, d/dQ = -d/dP. Pairs of shells
! on the same atom give nothing (the two contributions cancel); the other
! pairs are taken once with a factor 2 (M and (P|Q) are symmetric).
real(dp), intent(in)    :: cf(naux), mkk(naux,naux)
real(dp), intent(inout) :: gjj(3,natom), gkk(3,natom)
integer  :: k1, k2, n1, n2, p1, p2, at1, at2, ii, jj, xx
real(dp) :: vj(3), vk(3)
real(dp) :: d2(9,9,3)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC) DEFAULT(SHARED) &
!$OMP    PRIVATE(k2, n1, n2, p1, p2, at1, at2, ii, jj, xx, vj, vk, d2) REDUCTION(+:gjj, gkk)
do k1 = 1, nauxsh
   do k2 = 1, k1 - 1
      at1 = auxshells(k1)%atsh ; at2 = auxshells(k2)%atsh
      if (at1 == at2) cycle
      n1 = 2*auxshells(k1)%l + 1 ; p1 = auxshells(k1)%aofirst
      n2 = 2*auxshells(k2)%l + 1 ; p2 = auxshells(k2)%aofirst
      call df2_deriv_block(k1, k2, d2(1:n1,1:n2,:))
      vj = 0._dp ; vk = 0._dp
      do xx = 1, 3
         do jj = 1, n2
            do ii = 1, n1
               vj(xx) = vj(xx) - 0.5_dp * cf(p1+ii-1) * cf(p2+jj-1) * d2(ii,jj,xx)
               vk(xx) = vk(xx) + mkk(p1+ii-1, p2+jj-1) * d2(ii,jj,xx)
            end do
         end do
      end do
      gjj(:,at1) = gjj(:,at1) + 2._dp * vj
      gjj(:,at2) = gjj(:,at2) - 2._dp * vj
      gkk(:,at1) = gkk(:,at1) + 2._dp * vk
      gkk(:,at2) = gkk(:,at2) - 2._dp * vk
   end do
end do
!$OMP END PARALLEL DO
end subroutine df2_gradient


integer function lof(s)
! Angular momentum of orbital shell s (S, P, D; no L shells with DF)
integer, intent(in) :: s
select case (shells(s)%shtyp)
case (SHTYP_P) ; lof = 1
case (SHTYP_D) ; lof = 2
case default   ; lof = 0
end select
end function lof

end subroutine df_rhf_gradient


subroutine oe_grad_terms(dm, wm, ghcore, gpulay)
! One-electron gradient terms for an AO density dm and energy-weighted
! density wm (DF-RHF and correlated gradients):
!    ghcore = sum dm (T' + V'),  gpulay = - sum wm S'
! over all orbital shell pairs (s1 >= s2; the pair
! (s2, s1) gives the same contribution, hence the factor 2), with every
! nucleus for the attraction operator. Pairs whose primitive prefactors
! are all below 1e-15 are skipped (their integrals are negligible).
use constants ; use molprops ; use shell_details ; use oe_integrals ; use df_integrals, only: df3_spherical
implicit none
real(dp), intent(in)  :: dm(nb,nb), wm(nb,nb)
real(dp), intent(out) :: ghcore(3,natom), gpulay(3,natom)
integer  :: s1, s2, la, lb, n1, n2, nca, ncb, a1, a2, ata, atb, n, c, xx, ce
real(dp) :: fac, xa(3), xb(3), dA(3), dB(3)
real(dp) :: bp(maxoe), bpx(3,maxoe), bpa(3,maxoe), sk(maxoe), vk(maxoe), al(maxoe), be(maxoe)
real(dp), allocatable :: dcart(:,:,:,:), dsph(:,:,:), dblk(:,:), wblk(:,:)

ghcore = 0._dp ; gpulay = 0._dp
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) DEFAULT(SHARED) &
!$OMP    PRIVATE(s2, la, lb, n1, n2, nca, ncb, a1, a2, ata, atb, n, c, xx, ce, fac, xa, xb, dA, dB, &
!$OMP            bp, bpx, bpa, sk, vk, al, be, dcart, dsph, dblk, wblk) &
!$OMP    REDUCTION(+:ghcore, gpulay)
do s1 = 1, nsh
   do s2 = 1, s1
      la = lof(s1) ; lb = lof(s2)
      n1 = 2*la + 1 ; n2 = 2*lb + 1
      nca = (la+1)*(la+2)/2 ; ncb = (lb+1)*(lb+2)/2
      a1 = shells(s1)%aosh ; a2 = shells(s2)%aosh
      ata = shells(s1)%atsh ; atb = shells(s2)%atsh
      xa = shells(s1)%xsh ; xb = shells(s2)%xsh
      call oe_pair_prims(s1, s2, xa, xb, n, bp, bpx, bpa, sk, vk, al, be)
      if (maxval(abs(sk(1:n))) < 1.e-15_dp) cycle
      fac = 2._dp
      if (s1 == s2) fac = 1._dp
      allocate(dcart(nca,ncb,3,2), dsph(n1,n2,1), dblk(n1,n2), wblk(n1,n2))
      dblk = fac * dm(a1:a1+n1-1, a2:a2+n2-1)
      wblk = fac * wm(a1:a1+n1-1, a2:a2+n2-1)

      ! overlap -> pulay
      call oe_cart_deriv(OE_S, n, bp(1:n), bpx(:,1:n), bpa(:,1:n), sk(1:n), al(1:n), be(1:n), &
                         la, lb, xa - xb, xa, dcart)
      do ce = 1, 2
         do xx = 1, 3
            call df3_spherical(la, lb, 0, dcart(:,:,xx:xx,ce), dsph)
            if (ce == 1) gpulay(xx,ata) = gpulay(xx,ata) - sum(wblk * dsph(:,:,1))
            if (ce == 2) gpulay(xx,atb) = gpulay(xx,atb) - sum(wblk * dsph(:,:,1))
         end do
      end do
      ! kinetic -> hcore
      call oe_cart_deriv(OE_T, n, bp(1:n), bpx(:,1:n), bpa(:,1:n), sk(1:n), al(1:n), be(1:n), &
                         la, lb, xa - xb, xa, dcart)
      do ce = 1, 2
         do xx = 1, 3
            call df3_spherical(la, lb, 0, dcart(:,:,xx:xx,ce), dsph)
            if (ce == 1) ghcore(xx,ata) = ghcore(xx,ata) + sum(dblk * dsph(:,:,1))
            if (ce == 2) ghcore(xx,atb) = ghcore(xx,atb) + sum(dblk * dsph(:,:,1))
         end do
      end do
      ! nuclear attraction, one nucleus c at a time: -Z_c times the unit-charge
      ! integrals; the nucleus itself gets -(dA + dB)
      do c = 1, natom
         call oe_cart_deriv(OE_V, n, bp(1:n), bpx(:,1:n), bpa(:,1:n), vk(1:n), al(1:n), be(1:n), &
                            la, lb, xa - xb, atcoords(c,:), dcart)
         do xx = 1, 3
            call df3_spherical(la, lb, 0, dcart(:,:,xx:xx,1), dsph)
            dA(xx) = -nuccharges(c) * sum(dblk * dsph(:,:,1))
            call df3_spherical(la, lb, 0, dcart(:,:,xx:xx,2), dsph)
            dB(xx) = -nuccharges(c) * sum(dblk * dsph(:,:,1))
         end do
         ghcore(:,ata) = ghcore(:,ata) + dA
         ghcore(:,atb) = ghcore(:,atb) + dB
         ghcore(:,c)   = ghcore(:,c) - dA - dB
      end do
      deallocate(dcart, dsph, dblk, wblk)
   end do
end do
!$OMP END PARALLEL DO
contains

integer function lof(s)
integer, intent(in) :: s
select case (shells(s)%shtyp)
case (SHTYP_P) ; lof = 1
case (SHTYP_D) ; lof = 2
case default   ; lof = 0
end select
end function lof

end subroutine oe_grad_terms
