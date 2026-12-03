subroutine incore_uhartreefock()
! Unrestricted Hartree-Fock using stored in-core integrals.
! Separate alpha and beta Fock matrices are built each cycle.
! DIIS (from the first cycle, no damping) and the convergence test are shared
! with the RHF drivers (module diis_mod): alpha and beta are extrapolated
! together, with the
! same coefficients. Converged when |deltaE| < econvthresh and the largest
! DIIS error element of either spin is below pconvthresh.
use constants
use molprops
use shell_details
use atomic_basis_set
use diis_mod
implicit none

real(dp) :: fa(nb,nb), fb(nb,nb), fprima(nb,nb), fprimb(nb,nb)
real(dp) :: cmata(nb,nb), cmatb(nb,nb)
real(dp) :: pa(nb,nb), pb(nb,nb), pj(nb,nb), polda(nb,nb), poldb(nb,nb)
real(dp) :: hcore(nb,nb), sminhalf(nb,nb), tmat(nb,nb), invseigs(nb,nb)
real(dp) :: fpr(nb,nb,2), err(nb,nb,2)     ! F' and DIIS error, (:,:,1)=alpha, (:,:,2)=beta
real(dp) :: eigsa(nb), eigsb(nb), eeold, deltae, deltapa, deltapb, trace, resmax
integer  :: i, j, mu, nu, nused
logical(lgt) :: converged

hcore = t1e + v1e

! Build S^-1/2 via diagonalisation of the overlap matrix
call wrapper_dsyev(nb, s1e, eigsa, pa)
invseigs = 0._dp
do i = 1, nb
   invseigs(i,i) = 1._dp / sqrt(eigsa(i))
end do
call dgemm('N','N', nb,nb,nb, 1._dp, pa,      nb, invseigs, nb, 0._dp, tmat,     nb)
call dgemm('N','T', nb,nb,nb, 1._dp, tmat,    nb, pa,       nb, 0._dp, sminhalf, nb)

! Initial guess: core Hamiltonian
if (densup) then
   write(9,*) "Density superposition initial guess not yet implemented for UHF."
   stop
end if

call dgemm('N','N', nb,nb,nb, 1._dp, hcore,    nb, sminhalf, nb, 0._dp, tmat,    nb)
call dgemm('T','N', nb,nb,nb, 1._dp, sminhalf, nb, tmat,     nb, 0._dp, fprima,  nb)
call wrapper_dsyev(nb, fprima, eigsa, tmat)
call dgemm('N','N', nb,nb,nb, 1._dp, sminhalf, nb, tmat,     nb, 0._dp, cmata,   nb)
cmatb = cmata

if (prtlevl >= 2) then
   write(9,*)
   write(9,*) "Eigenvalues for core Hamiltonian (UHF initial guess):"
   write(9,'(5F12.5)') eigsa
end if

pa = 0._dp ;  pb = 0._dp
do i = 1, nocca
   do mu = 1, nb
      do nu = 1, nb
         pa(mu,nu) = pa(mu,nu) + cmata(mu,i) * cmata(nu,i)
      end do
   end do
end do
do i = 1, noccb
   do mu = 1, nb
      do nu = 1, nb
         pb(mu,nu) = pb(mu,nu) + cmatb(mu,i) * cmatb(nu,i)
      end do
   end do
end do
pj = pa + pb

eelec     = 0._dp
call diis_init(nb, 2)
converged = .false.
polda     = pa
poldb     = pb

write(9,*)
write(9,*) "Starting UHF cycles: cycle, etot, deltae, deltapa, deltapb, max|FPS-SPF|, nDIIS"

do i = 1, maxscfiter
   eeold = eelec

   pj = pa + pb

   fa = hcore
   fb = hcore
   call u_fock_build_incore(fa, fb, pa, pb, pj)

   ! DIIS residuals: e = S^{-1/2} (F*P*S - S*P*F) S^{-1/2}
   ! Matches calc_resid convention used in RHF.
   call calc_resid(nb, fa, s1e, sminhalf, pa, err(:,:,1))
   call calc_resid(nb, fb, s1e, sminhalf, pb, err(:,:,2))
   resmax = maxval(abs(err))

   ! Orthogonal-basis Fock matrices F' = S^-1/2 F S^-1/2
   call dgemm('T','N', nb,nb,nb, 1._dp, sminhalf, nb, fa, nb, 0._dp, tmat,       nb)
   call dgemm('N','N', nb,nb,nb, 1._dp, tmat,     nb, sminhalf,nb, 0._dp, fpr(:,:,1), nb)
   call dgemm('T','N', nb,nb,nb, 1._dp, sminhalf, nb, fb, nb, 0._dp, tmat,       nb)
   call dgemm('N','N', nb,nb,nb, 1._dp, tmat,     nb, sminhalf,nb, 0._dp, fpr(:,:,2), nb)

   ! DIIS: store this (F', e) pair for both spins and replace F' by the
   ! extrapolated Fock matrices before diagonalising.
   call diis_add(fpr, err)
   call diis_extrapolate(fpr, nused)
   fprima = fpr(:,:,1)
   fprimb = fpr(:,:,2)

   call wrapper_dsyev(nb, fprima, eigsa, tmat)
   if (levshft) eigsa(nocca+1:nb) = eigsa(nocca+1:nb) + lshft
   call dgemm('N','N', nb,nb,nb, 1._dp, sminhalf, nb, tmat, nb, 0._dp, cmata, nb)
   call wrapper_dsyev(nb, fprimb, eigsb, tmat)
   if (levshft) eigsb(noccb+1:nb) = eigsb(noccb+1:nb) + lshft
   call dgemm('N','N', nb,nb,nb, 1._dp, sminhalf, nb, tmat, nb, 0._dp, cmatb, nb)

   eelec = 0._dp
   do nu = 1, nb
      do mu = 1, nb
         eelec = eelec + pa(nu,mu)*(hcore(mu,nu) + fa(mu,nu)) &
                       + pb(nu,mu)*(hcore(mu,nu) + fb(mu,nu))
      end do
   end do
   eelec  = eelec / 2._dp
   deltae = eelec - eeold
   deltapa = maxval(abs(pa - polda))
   deltapb = maxval(abs(pb - poldb))
   etot   = eelec + unuc

   write(9,'(I3,5F20.10,I4)') i, etot, deltae, deltapa, deltapb, resmax, nused

   if ((abs(deltae) < econvthresh) .and. (resmax < pconvthresh) .and. (i > 1)) then
      converged = .true.
      write(9,*) "SCF Converged"
      exit
   end if

   ! Rebuild density matrices from new MO coefficients
   polda = pa ;  poldb = pb
   pa = 0._dp ;  pb = 0._dp
   do j = 1, nocca
      do mu = 1, nb
         do nu = 1, nb
            pa(mu,nu) = pa(mu,nu) + cmata(mu,j) * cmata(nu,j)
         end do
      end do
   end do
   do j = 1, noccb
      do mu = 1, nb
         do nu = 1, nb
            pb(mu,nu) = pb(mu,nu) + cmatb(mu,j) * cmatb(nu,j)
         end do
      end do
   end do


end do
call diis_free()
if (.not.converged) call warn_not_converged(maxscfiter)

write(9,*) "Final Alpha Eigenvalues:"
write(9,'(5F12.5)') eigsa
write(9,*) "Final Beta  Eigenvalues:"
write(9,'(5F12.5)') eigsb

if (prtlevl >= 3) then
   write(9,*) "Final Alpha Eigenvectors:"
   do i = 1, nb
      write(9,'(7F12.6)') cmata(i,:)
   end do
   write(9,*) "Final Beta  Eigenvectors:"
   do i = 1, nb
      write(9,'(7F12.6)') cmatb(i,:)
   end do
end if

if (prtlevl >= 4) then
   write(9,*) "Final Alpha Density Matrix:"
   trace = 0._dp
   do i = 1, nb
      write(9,'(7F12.6)') pa(i,:)
      trace = trace + pa(i,i)
   end do
   write(9,'(A,F10.5)') "  Trace (should equal nocca):", trace
   write(9,*) "Final Beta  Density Matrix:"
   trace = 0._dp
   do i = 1, nb
      write(9,'(7F12.6)') pb(i,:)
      trace = trace + pb(i,i)
   end do
   write(9,'(A,F10.5)') "  Trace (should equal noccb):", trace
end if

allocate(cij(nb,nb))
cij = cmata

end subroutine incore_uhartreefock
