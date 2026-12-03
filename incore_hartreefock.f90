subroutine incore_hartreefock()
! In-core RHF. DIIS (from the first cycle, no damping) and the convergence
! test are the same as in direct_hartreefock (shared module diis_mod); only
! the Fock build differs.
! With DENSITYFIT the Fock matrix is built from the fitted integrals
! (fock_build_df) instead of the packed four-index store.
use constants; use molprops ; use shell_details ; use atomic_basis_set
use diis_mod
implicit none

real(dp) :: f(nb,nb),fprim(nb,nb), cmat(nb,nb), p(nb,nb), pold(nb,nb)
real(dp) :: hcore(nb,nb), sminhalf(nb,nb), pinit(nb,nb), tmat(nb,nb)
real(dp) :: resmax,resid(nb,nb)
real(dp) :: eigs(nb), eeold, deltae, deltap, trt, trv
integer :: i, k, mu, nu, nused
logical(lgt) :: converged

! First assign the core matrix
hcore=t1e+v1e
!trt=0._dp ; trv=0._dp
!do i=1,nb
!  trt=trt+t1e(i,i) ; trv=trv+v1e(i,i)
!end do
!Write (*,*) "Core Hamiltonian, and trace of T, V and Hcore:"
!write (*,'(13F10.4)') hcore
!write (*,'(3F12.5)') trt,trv,trt+trv
! Then obtain the matrix S^-1/2 that orthogonalizes the basis
call wrapper_dsyev(nb,s1e,eigs,p)
tmat = 0._dp
do i=1,nb
  call daxpy(nb,1._dp/sqrt(eigs(i)),p(:,i),1,tmat(:,i),1)
end do
call dgemm ("N","T",nb,nb,nb,1._dp,p,nb,tmat,nb,0._dp,sminhalf,nb)

! Build the guess for the Fock matrix - either core hamiltonian or Huckel
if (densup) then
  p=0._dp
  k=0
  do i=1,natom
     p(k+1:k+nbfsat(i),k+1:k+nbfsat(i)) = basdmat(1:nbfsat(i),1:nbfsat(i),bsref(i))
     k=k+nbfsat(i)
  end do
  write (9,*) "Built a guess density matrix by superimposing atom densities."
  pinit=p
  pold=p
else
  !call dsymm("L","U",nb,nb,1._dp,hcore,nb,sminhalf,nb,0._dp,tmat,nb)
  call dgemm("N","N",nb,nb,nb,1._dp,hcore,nb,sminhalf,nb,0._dp,tmat,nb)
  call dgemm("T","N",nb,nb,nb,1._dp,sminhalf,nb,tmat,nb,0._dp,fprim,nb)
!  f=matmul(sminhalf,matmul(hcore,transpose(sminhalf)))
  call wrapper_dsyev(nb,fprim,eigs,tmat)
  call dgemm("N","N",nb,nb,nb,1._dp,sminhalf,nb,tmat,nb,0._dp,cmat,nb)
  if (prtlevl.ge.2) then
    write (9,*) ""
    write (9,*) "Eigenvalues for core or Huckel Hamiltonian:"
    write (9,'(5F12.5)') eigs
  end if
  if (prtlevl.ge.3) then
    write (9,*) "Eigenvectors for core or Huckel Hamiltonian:"
    do i=1,nb
      if (nb.le.7) then
        write (9,'(i3,7F12.6)') i,cmat(:,i)
      else
        write (9,'(i3,7F12.6)') i,cmat(1:7,i)
        write (9,'(3x,7F12.6)') cmat(8:,i)
      end if
    end do
  end if
  ! P = 2 C_occ C_occ^T (BLAS dgemm; the intrinsic matmul is serial and slow for large nb)
  call dgemm("N","T",nb,nb,nocc,2._dp,cmat,nb,cmat,nb,0._dp,p,nb)
  pold=p
end if


eelec=0._dp

! Set up some things for DIIS
call diis_init(nb, 1)
converged=.false.

write (9,*) ""
write (9,*) "Starting HF cycles: cycle, etot, deltae, deltap, max|FPS-SPF|, nDIIS"
do i = 1, maxscfiter
  f = hcore
  if (densityfit) then
     call fock_build_df(f,p)
  else
     call fock_build_incore(f,p)
  end if
  call dgemm ("N","N",nb,nb,nb,1._dp,f,nb,sminhalf,nb,0._dp,tmat,nb)
  call dgemm ("T","N",nb,nb,nb,1._dp,sminhalf,nb,tmat,nb,0._dp,fprim,nb)
  eeold=eelec
  call calc_resid(nb,f,s1e,sminhalf,p,resid)
  resmax=maxval(abs(resid))

  ! DIIS: store this (F', e) pair and replace F' by the extrapolated Fock
  ! matrix before diagonalising (in the first cycle, with one stored pair,
  ! that is F' itself).
  call diis_add(fprim, resid)
  call diis_extrapolate(fprim, nused)

  call wrapper_dsyev(nb,fprim,eigs,tmat)
  call dgemm("N","N",nb,nb,nb,1._dp,sminhalf,nb,tmat,nb,0._dp,cmat,nb)

  eelec=0._dp
  do nu = 1, nb
      do mu = 1, nb
          eelec=eelec+p(nu,mu)*(hcore(mu,nu)+F(mu,nu))
      end do
  end do
  eelec=eelec/2._dp
  deltae=eelec-eeold
  deltap=maxval(abs(p-pold))
  etot=eelec+unuc
  write (9,'(I3,4F20.10,I4)') i,etot,deltae,deltap,resmax,nused
  if ((abs(deltae).lt.econvthresh).and.(resmax.lt.pconvthresh).and.(i.gt.1)) then
     converged=.true.
     write (9,*) "SCF Converged"
     ! Canonical orbitals of the final Fock matrix F(P) (not of the DIIS-
     ! extrapolated one diagonalised above), as written to the Molden file.
     ! fprim still holds the extrapolated matrix: rebuild S^-1/2 F S^-1/2.
     call dgemm ("N","N",nb,nb,nb,1._dp,f,nb,sminhalf,nb,0._dp,tmat,nb)
     call dgemm ("T","N",nb,nb,nb,1._dp,sminhalf,nb,tmat,nb,0._dp,fprim,nb)
     call wrapper_dsyev(nb,fprim,eigs,tmat)
     call dgemm("N","N",nb,nb,nb,1._dp,sminhalf,nb,tmat,nb,0._dp,cmat,nb)
     exit
  end if

  ! New density
  pold=p
  ! P = 2 C_occ C_occ^T (BLAS dgemm; the intrinsic matmul is serial and slow for large nb)
  call dgemm("N","T",nb,nb,nocc,2._dp,cmat,nb,cmat,nb,0._dp,p,nb)
end do
call diis_free()
if (.not.converged) call warn_not_converged(maxscfiter)
write (9,*) "Final Eigenvalues:"
write (9,'(5F12.5)') eigs
if (prtlevl.ge.3) then
  write (9,*) "Final Eigenvectors: (Energy, then coefficients)"
  do i=1,nb
    write (9,'(I4,F12.5)') i, eigs(i)
    write (9,'(10F10.5)') cmat(:,i)
  end do
end if
! MO coefficients and energies for later steps: cij(mu,i), AO first, as in UHF
if (allocated(cij))  deallocate(cij)
if (allocated(moen)) deallocate(moen)
allocate(cij(nb,nb), moen(nb))
cij  = cmat
moen = eigs
!write (9,*) "Final Density matrix:"
!do i=1,nb
!  write (9,'(10F12.5)') p(i,:)
!end do
!write (9,*) "Difference Guess and Final Density matrix:"
!do i=1,nb
!  write (9,'(10F12.5)') p(i,:)-pinit(i,:)
!end do
return

end subroutine incore_hartreefock


subroutine calc_resid(n,f,s,smh,p,resid)
use constants
implicit none

integer, intent(in) :: n
real(dp), intent(in) :: f(n,n), s(n,n), smh(n,n), p(n,n)
real(dp), intent(out) :: resid(n,n)

real(dp) :: tmat1(n,n), tmat2(n,n)

call dsymm("L","U",n,n,1._dp,p,n,f,n,0._dp,tmat1,n)
call dgemm("N","N",n,n,n,1._dp,s,n,tmat1,n,0._dp,tmat2,n)
tmat1=tmat2-transpose(tmat2)
call dgemm ("N","N",n,n,n,1._dp,tmat1,n,smh,n,0._dp,tmat2,n)
call dgemm ("T","N",n,n,n,1._dp,smh,n,tmat2,n,0._dp,resid,n)

return

end subroutine calc_resid
