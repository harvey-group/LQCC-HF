subroutine wrapper_dsygv(n,a,b,eigs,eigv)
use constants
implicit none

integer(i4b), intent(in) :: n
real(dp), intent(in) :: a(n,n), b(n,n)
real(dp), intent(out) :: eigs(n),eigv(n,n)

integer(i4b) :: itype, lda, lwork, info
character(len=1) :: jobz,uplo
real(dp) :: mat1(n,n), mat2(n,n), work(n*8)

itype=1   ! Solve generalized problem AX = lBX
jobz='V'  ! get eigenvectors
uplo='U'  ! upper triangle given on input (actually both are...)
lwork=8*n 
mat1=a
mat2=b
lda=n

call dsygv(itype,jobz,uplo,n,mat1,lda,mat2,lda,eigs,work,lwork,info)
eigv=mat1

return

end subroutine wrapper_dsygv


subroutine wrapper_dsyev(n,a,eigs,eigv)
! All eigenvalues and eigenvectors of the real symmetric matrix a.
! Uses LAPACK dsyevd (divide and conquer): same result as dsyev up to the
! sign of each eigenvector (and the choice of basis within degenerate
! eigenspaces), but much faster for large n (about 8x at n = 4000 with
! Accelerate). The workspace sizes come from a workspace query (lwork =
! liwork = -1), as dsyevd needs far more than dsyev.
use constants
implicit none

integer(i4b), intent(in) :: n
real(dp), intent(in) :: a(n,n)
real(dp), intent(out) :: eigs(n),eigv(n,n)

integer(i4b) :: lwork, liwork, info, iwork_query(1)
real(dp) :: work_query(1)
real(dp), allocatable :: work(:)
integer(i4b), allocatable :: iwork(:)

eigv=a      ! dsyevd overwrites its matrix with the eigenvectors

! Workspace query, then the actual call ('V': eigenvectors too; 'U': upper triangle used)
call dsyevd('V','U',n,eigv,n,eigs,work_query,-1,iwork_query,-1,info)
lwork=int(work_query(1)) ;  liwork=iwork_query(1)
allocate(work(lwork), iwork(liwork))
call dsyevd('V','U',n,eigv,n,eigs,work,lwork,iwork,liwork,info)
if (info.ne.0) then
   write(*,*) "wrapper_dsyev: dsyevd failed, info =", info
   write(9,*) "wrapper_dsyev: dsyevd failed, info =", info
   stop
end if
deallocate(work, iwork)

end subroutine wrapper_dsyev


subroutine wrapper_dsysv(n,a,b,x)
use constants
implicit none

integer(i4b), intent(in) :: n
real(dp), intent(in) :: a(n,n), b(n)
real(dp), intent(out) :: x(n)

integer(i4b) :: lda, lwork, info, ipiv(n)
character(len=1) :: uplo
real(dp) :: mat(n,n), bmat(n,1), work(8*n)

uplo='U'  ! upper triangle given on input (actually both are...)
lwork=8*n 
mat=a
lda=n
bmat(:,1)=b

call dsysv(uplo,n,1,mat,lda,ipiv,bmat,n,work,lwork,info)
x=bmat(:,1)

return

end subroutine wrapper_dsysv


