subroutine fock_build_incore(f,p)
! Adds the two-electron part G(P) to f (which holds Hcore on entry), using
! the eightfold-packed integral store eri:
!    G(mu,nu) = sum_{lam,sig} P(lam,sig) [ (mu nu|lam sig) - 1/2 (mu lam|nu sig) ]
! with P the total (alpha + beta) density.
!
! Each stored integral v = (ij|kl), with i>=j, k>=l and ij>=kl, stands for
! up to eight equal integrals (its index permutations). Halving v for each
! coincidence (i=j, k=l, ij=kl) makes every stored integral stand for
! exactly eight, so the same six updates serve all of them, with no tests
! on the indices:
!    G(i,j) += 4 P(k,l) v     G(k,l) += 4 P(i,j) v          (Coulomb)
!    G(i,k) -=   P(j,l) v     G(i,l) -=   P(j,k) v          (exchange)
!    G(j,k) -=   P(i,l) v     G(j,l) -=   P(i,k) v
! Each update adds the contribution to an element and to its transpose
! into one of the two (either will do); G is symmetrised at the end.
!
! The loops run over the unique quartets in the order in which they are
! stored: for a given (i,j) the kl run from 1 to ij, so the position in eri
! is a counter started at ind4(ij,1) - 1. In the innermost loop (over l)
! three of the six target elements, G(i,j), G(i,k) and G(j,k), do not
! change: they are summed in local variables (gij, gik, gjk) and added into
! G once, outside the loop, as are the three density elements that do not
! change (pij, pik, pjk). This halves the time. The other three updates run
! down columns of G and P (G and P are symmetric, so G(l,k) can stand for
! G(k,l), etc.).
!
! OpenMP: the threads share out the values of i. Each thread sums into its
! own G, and the threads' contributions are added into f one at a time at
! the end, as in the direct build. Row i holds about i**3/2 integrals, so i
! runs downwards: the largest pieces of work are handed out first.
use constants; use molprops
implicit none

real(dp), intent(in) :: p(nb,nb)
real(dp), intent(inout) :: f(nb,nb)

integer :: i, j, k, l, lmax
integer(i8b) :: ijkl
real(dp) :: v, pij, pik, pjk, gij, gik, gjk
real(dp), allocatable :: g(:,:)

!$OMP PARALLEL default(private) shared(f, p, eri, ind2, nb)
allocate(g(nb,nb))
g = 0._dp

!$OMP DO SCHEDULE(DYNAMIC)
do i = nb, 1, -1
   do j = 1, i
      ijkl = ind4(ind2(i,j), 1) - 1     ! position before (ij|11)
      pij = p(j,i) ; gij = 0._dp
      do k = 1, i
         lmax = k
         if (k == i) lmax = j            ! only kl <= ij
         pik = p(k,i) ; pjk = p(k,j) ; gik = 0._dp ; gjk = 0._dp
         do l = 1, lmax
            ijkl = ijkl + 1
            v = eri(ijkl)
            if (v == 0._dp) cycle         ! screened integral
            if (i == j) v = .5_dp * v
            if (k == l) v = .5_dp * v
            if (k == i .and. l == j) v = .5_dp * v
            ! Coulomb
            gij    = gij    + 4._dp * p(l,k) * v
            g(l,k) = g(l,k) + 4._dp * pij * v
            ! Exchange
            gik    = gik    - p(l,j) * v
            g(l,i) = g(l,i) - pjk * v
            gjk    = gjk    - p(l,i) * v
            g(l,j) = g(l,j) - pik * v
         end do
         g(k,i) = g(k,i) + gik
         g(k,j) = g(k,j) + gjk
      end do
      g(j,i) = g(j,i) + gij
   end do
end do
!$OMP END DO

!$OMP CRITICAL
f = f + .5_dp * (g + transpose(g))
!$OMP END CRITICAL
deallocate(g)
!$OMP END PARALLEL

end subroutine fock_build_incore
