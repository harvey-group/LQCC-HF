subroutine fock_build_df(f, p)
! Adds the two-electron part G(P) = J - K/2 to f (which holds Hcore on
! entry) with density-fitted integrals,
!    (mu nu|lam sig) ~ sum_Q B(mu nu,Q) B(lam sig,Q)     (bdf, see df_setup)
! Same interface as fock_build_incore: only the density P is needed.
!
! Coulomb:   g(Q) = sum_{lam sig} B(lam sig,Q) P(lam,sig)
!            J(mu,nu) = sum_Q B(mu nu,Q) g(Q)
!   two matrix-vector products on the packed B (mu >= nu), with P packed
!   the same way and its off-diagonal elements doubled.
! Exchange:  K(mu,nu) = sum_{lam sig} P(lam,sig) (mu lam|nu sig)
!                     = sum_Q sum_i Y^Q(mu,i) Y^Q(nu,i),   Y^Q = B^Q X
!   with P = X X^T. X is obtained from the eigenvectors of P,
!   X(:,i) = sqrt(n_i) c_i for the eigenvalues n_i > 0 (in the SCF these
!   are the occupied orbitals, n_i = 2; for the atomic-density guess, any
!   positive semidefinite P works). For a batch of auxiliary functions the
!   matrices Y^Q are put side by side and added to K by one dsyrk.
!   OpenMP: the threads share out the batches, each with its own K, added
!   into f at the end. The BLAS calls inside should run serially; Apple's
!   Accelerate does so here, with OpenBLAS set OPENBLAS_NUM_THREADS=1.
use constants ; use molprops ; use aux_basis_set ; use omp_lib
implicit none

real(dp), intent(in)    :: p(nb,nb)
real(dp), intent(inout) :: f(nb,nb)

integer, parameter :: nbatch = 16          ! auxiliary functions per dsyrk
integer  :: i, j, ij, nx, q, q0, nq, iq
real(dp) :: t0, negmin
real(dp), allocatable :: pw(:), g(:), jp(:), occ(:), vec(:,:), x(:,:)
real(dp), allocatable :: kmat(:,:), kloc(:,:), bq(:,:), y(:,:)

! --- Coulomb ---
t0 = omp_get_wtime()
allocate(pw(nb2), g(naux), jp(nb2))
do i = 1, nb
   do j = 1, i
      pw(ind2(i,j)) = 2._dp * p(i,j)
   end do
   pw(ind2(i,i)) = p(i,i)
end do
call dgemv_t_omp(nb2, naux, bdf, nb2, pw, g)        ! g = B^T P  (blas_omp.f90:
call dgemv_n_omp(nb2, naux, bdf, nb2, g, jp)        ! J = B g     OpenMP over blocks)
do i = 1, nb
   do j = 1, i
      f(i,j) = f(i,j) + jp(ind2(i,j))
      if (i /= j) f(j,i) = f(j,i) + jp(ind2(i,j))
   end do
end do
deallocate(pw, g, jp)
tdf_j = tdf_j + omp_get_wtime() - t0

! --- Exchange ---
t0 = omp_get_wtime()
allocate(occ(nb), vec(nb,nb))
call wrapper_dsyev(nb, p, occ, vec)
negmin = minval(occ)
if (negmin < -1.e-6_dp) write(9,'(A,ES10.2)') " fock_build_df: negative eigenvalue of P ignored:", negmin
nx = count(occ > 1.e-10_dp)
allocate(x(nb,nx))
nx = 0
do i = 1, nb
   if (occ(i) > 1.e-10_dp) then
      nx = nx + 1
      x(:,nx) = sqrt(occ(i)) * vec(:,i)
   end if
end do
deallocate(occ, vec)

allocate(kmat(nb,nb))
kmat = 0._dp
!$OMP PARALLEL DEFAULT(SHARED) PRIVATE(kloc, bq, y, q0, nq, iq, q, i, j, ij)
allocate(kloc(nb,nb), bq(nb,nb), y(nb, nx*nbatch))
kloc = 0._dp
!$OMP DO SCHEDULE(DYNAMIC)
do q0 = 1, naux, nbatch
   nq = min(nbatch, naux - q0 + 1)
   do iq = 1, nq
      q = q0 + iq - 1
      ij = 0
      do i = 1, nb                       ! unpack B^Q
         do j = 1, i
            ij = ij + 1
            bq(i,j) = bdf(ij,q)
            bq(j,i) = bdf(ij,q)
         end do
      end do
      call dgemm('N', 'N', nb, nx, nb, 1._dp, bq, nb, x, nb, 0._dp, y(1,(iq-1)*nx+1), nb)
   end do
   call dsyrk('U', 'N', nb, nq*nx, 1._dp, y, nb, 1._dp, kloc, nb)
end do
!$OMP END DO
!$OMP CRITICAL
kmat = kmat + kloc
!$OMP END CRITICAL
deallocate(kloc, bq, y)
!$OMP END PARALLEL

! F = Hcore + J - K/2 (K holds its upper triangle)
do j = 1, nb
   do i = 1, j
      f(i,j) = f(i,j) - 0.5_dp * kmat(i,j)
      if (i /= j) f(j,i) = f(j,i) - 0.5_dp * kmat(i,j)
   end do
end do
deallocate(x, kmat)
tdf_k = tdf_k + omp_get_wtime() - t0

end subroutine fock_build_df
