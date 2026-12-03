subroutine u_fock_build_incore(fa, fb, pa, pb, pj)
! Adds the two-electron parts to the alpha (fa) and beta (fb) Fock matrices
! of an unrestricted HF calculation (both hold Hcore on entry), using the
! eightfold-packed integral store eri:
!    G_a(mu,nu) = sum_{lam,sig} [ Pj(lam,sig) (mu nu|lam sig) - Pa(lam,sig) (mu lam|nu sig) ]
! and likewise G_b with Pb, where Pj = Pa + Pb is the total density.
!
! The loop structure, the degeneracy halving, the local sums and the OpenMP
! scheme are those of fock_build_incore (see there). The only differences:
! the exchange uses the spin density with factor 2 (instead of the total
! density with factor 1 in the RHF build), separately for each spin; the
! Coulomb part is common to both spins.
use constants
use molprops
implicit none

real(dp), intent(in)    :: pa(nb,nb), pb(nb,nb), pj(nb,nb)
real(dp), intent(inout) :: fa(nb,nb), fb(nb,nb)

integer :: i, j, k, l, lmax
integer(i8b) :: ijkl
real(dp) :: v, pij, paik, pajk, pbik, pbjk, gij, gaik, gajk, gbik, gbjk
real(dp), allocatable :: gj(:,:), ga(:,:), gb(:,:)

!$OMP PARALLEL default(private) shared(fa, fb, pa, pb, pj, eri, ind2, nb)
allocate(gj(nb,nb), ga(nb,nb), gb(nb,nb))
gj = 0._dp ; ga = 0._dp ; gb = 0._dp

!$OMP DO SCHEDULE(DYNAMIC)
do i = nb, 1, -1
   do j = 1, i
      ijkl = ind4(ind2(i,j), 1) - 1     ! position before (ij|11)
      pij = pj(j,i) ; gij = 0._dp
      do k = 1, i
         lmax = k
         if (k == i) lmax = j            ! only kl <= ij
         paik = pa(k,i) ; pajk = pa(k,j) ; gaik = 0._dp ; gajk = 0._dp
         pbik = pb(k,i) ; pbjk = pb(k,j) ; gbik = 0._dp ; gbjk = 0._dp
         do l = 1, lmax
            ijkl = ijkl + 1
            v = eri(ijkl)
            if (v == 0._dp) cycle         ! screened integral
            if (i == j) v = .5_dp * v
            if (k == l) v = .5_dp * v
            if (k == i .and. l == j) v = .5_dp * v
            ! Coulomb (both spins)
            gij     = gij     + 4._dp * pj(l,k) * v
            gj(l,k) = gj(l,k) + 4._dp * pij * v
            ! Exchange, alpha
            gaik    = gaik    - 2._dp * pa(l,j) * v
            ga(l,i) = ga(l,i) - 2._dp * pajk * v
            gajk    = gajk    - 2._dp * pa(l,i) * v
            ga(l,j) = ga(l,j) - 2._dp * paik * v
            ! Exchange, beta
            gbik    = gbik    - 2._dp * pb(l,j) * v
            gb(l,i) = gb(l,i) - 2._dp * pbjk * v
            gbjk    = gbjk    - 2._dp * pb(l,i) * v
            gb(l,j) = gb(l,j) - 2._dp * pbik * v
         end do
         ga(k,i) = ga(k,i) + gaik ; ga(k,j) = ga(k,j) + gajk
         gb(k,i) = gb(k,i) + gbik ; gb(k,j) = gb(k,j) + gbjk
      end do
      gj(j,i) = gj(j,i) + gij
   end do
end do
!$OMP END DO

ga = ga + gj
gb = gb + gj
!$OMP CRITICAL
fa = fa + .5_dp * (ga + transpose(ga))
fb = fb + .5_dp * (gb + transpose(gb))
!$OMP END CRITICAL
deallocate(gj, ga, gb)
!$OMP END PARALLEL

end subroutine u_fock_build_incore
