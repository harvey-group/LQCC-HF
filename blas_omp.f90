! ============================================================
! OpenMP-parallel versions of three large BLAS products.
!
! LQCC calls BLAS inside its own OpenMP loops, so it runs with a
! single-threaded BLAS (OPENBLAS_NUM_THREADS=1 on Linux; Apple's Accelerate
! threads itself). A big product called OUTSIDE an OpenMP region then runs
! on one core. These routines split such a product into one block per
! thread, each block a plain BLAS call:
!    dgemv_t_omp:  y = A^T x   (A m x n; blocks of the n columns)
!    dgemv_n_omp:  y = A x     (A m x n; blocks of the m rows)
!    dgemm_tn_omp: C = A^T B   (A k x m, B k x n; blocks of the n columns of C)
! Used where A is the fitted three-index tensor (nb2 x naux, ~0.1-1 GB),
! whose single-core sweep is limited by memory bandwidth: the Coulomb
! parts of the DF Fock builds (SCF, Z-vector) and the metric terms of the
! gradients. Same results as the single BLAS call up to rounding.
! ============================================================

subroutine omp_block(n, i1, i2)
! This thread's block i1..i2 of 1..n (empty if i1 > i2)
use omp_lib
implicit none
integer, intent(in)  :: n
integer, intent(out) :: i1, i2
integer :: nt, it, nper
nt = omp_get_num_threads()
it = omp_get_thread_num()
nper = (n + nt - 1) / nt
i1 = it * nper + 1
i2 = min(n, i1 + nper - 1)
end subroutine omp_block


subroutine dgemv_t_omp(m, n, a, lda, x, y)
! y = A^T x
use constants
implicit none
integer,  intent(in)  :: m, n, lda
real(dp), intent(in)  :: a(lda,n), x(m)
real(dp), intent(out) :: y(n)
integer :: j1, j2
!$OMP PARALLEL DEFAULT(SHARED) PRIVATE(j1, j2)
call omp_block(n, j1, j2)
if (j2 >= j1) call dgemv('T', m, j2-j1+1, 1._dp, a(1,j1), lda, x, 1, 0._dp, y(j1), 1)
!$OMP END PARALLEL
end subroutine dgemv_t_omp


subroutine dgemv_n_omp(m, n, a, lda, x, y)
! y = A x
use constants
implicit none
integer,  intent(in)  :: m, n, lda
real(dp), intent(in)  :: a(lda,n), x(n)
real(dp), intent(out) :: y(m)
integer :: i1, i2
!$OMP PARALLEL DEFAULT(SHARED) PRIVATE(i1, i2)
call omp_block(m, i1, i2)
if (i2 >= i1) call dgemv('N', i2-i1+1, n, 1._dp, a(i1,1), lda, x, 1, 0._dp, y(i1), 1)
!$OMP END PARALLEL
end subroutine dgemv_n_omp


subroutine dgemm_tn_omp(m, n, k, a, lda, b, ldb, c, ldc)
! C = A^T B,  A(k,m), B(k,n), C(m,n)
use constants
implicit none
integer,  intent(in)  :: m, n, k, lda, ldb, ldc
real(dp), intent(in)  :: a(lda,m), b(ldb,n)
real(dp), intent(out) :: c(ldc,n)
integer :: j1, j2
!$OMP PARALLEL DEFAULT(SHARED) PRIVATE(j1, j2)
call omp_block(n, j1, j2)
if (j2 >= j1) call dgemm('T', 'N', m, j2-j1+1, k, 1._dp, a, lda, b(1,j1), ldb, 0._dp, c(1,j1), ldc)
!$OMP END PARALLEL
end subroutine dgemm_tn_omp
