subroutine incore_uhartreefock_atom()
! Unrestricted Hartree-Fock for a single atom, with two additions over
! the general UHF driver:
!
!   1. Symmetry-blocked initial guess: the core Hamiltonian is diagonalised
!      separately within each angular-momentum block (S, P, D).  Electrons
!      are assigned per block according to atm_l_nocca / atm_l_noccb set by
!      aufbau_config.  This prevents the standard full-matrix diagonalisation
!      from mixing s and p functions in the guess.
!
!   2. Symmetry projection after each Fock build: all off-diagonal l-blocks
!      of the orthogonalised Fock matrices F'_a and F'_b are zeroed before
!      diagonalisation, so the SCF cannot drift into a broken-symmetry
!      solution due to numerical noise.
!
! Everything else (DIIS, damping, convergence test) is identical to
! incore_uhartreefock: both use the shared module diis_mod. The symmetry
! projection is applied AFTER the DIIS extrapolation.
!
use constants
use molprops
use shell_details
use diis_mod
implicit none

real(dp) :: fa(nb,nb), fb(nb,nb), fprima(nb,nb), fprimb(nb,nb)
real(dp) :: cmata(nb,nb), cmatb(nb,nb)
real(dp) :: pa(nb,nb), pb(nb,nb), pj(nb,nb), polda(nb,nb), poldb(nb,nb)
real(dp) :: hcore(nb,nb), sminhalf(nb,nb), tmat(nb,nb), invseigs(nb,nb)
real(dp) :: fpr(nb,nb,2), err(nb,nb,2)     ! F' and DIIS error, (:,:,1)=alpha, (:,:,2)=beta
real(dp) :: eigsa(nb), eigsb(nb), eeold, deltae, deltapa, deltapb, trace, resmax
integer  :: i, j, mu, nu, nused
logical(lgt) :: diis, converged

hcore = t1e + v1e

! Build S^-1/2
call wrapper_dsyev(nb, s1e, eigsa, pa)
invseigs = 0._dp
do i = 1, nb
   invseigs(i,i) = 1._dp / sqrt(eigsa(i))
end do
call dgemm('N','N', nb,nb,nb, 1._dp, pa,      nb, invseigs, nb, 0._dp, tmat,     nb)
call dgemm('N','T', nb,nb,nb, 1._dp, tmat,    nb, pa,       nb, 0._dp, sminhalf, nb)

! --- Symmetry-blocked initial guess ---
call atomic_blocked_guess(sminhalf, hcore, cmata, cmatb)

if (prtlevl >= 2) then
   write(9,*)
   write(9,*) "Atomic UHF: symmetry-blocked initial guess built."
   write(9,*) "Alpha occ per l: S=", atm_l_nocca(0), " P=", atm_l_nocca(1), &
               " D=", atm_l_nocca(2)
   write(9,*) "Beta  occ per l: S=", atm_l_noccb(0), " P=", atm_l_noccb(1), &
               " D=", atm_l_noccb(2)
end if

! Build initial density matrices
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
diis      = .false.
converged = .false.
polda     = pa
poldb     = pb

write(9,*)
write(9,*) "Starting atomic UHF cycles: cycle, etot, deltae, deltapa, deltapb, max|FPS-SPF|, nDIIS"

do i = 1, maxscfiter
   eeold = eelec

   pj = pa + pb

   fa = hcore
   fb = hcore
   call u_fock_build_incore(fa, fb, pa, pb, pj)

   ! DIIS residuals: e = S^{-1/2} (F*P*S - S*P*F) S^{-1/2}
   call calc_resid(nb, fa, s1e, sminhalf, pa, err(:,:,1))
   call calc_resid(nb, fb, s1e, sminhalf, pb, err(:,:,2))
   resmax = maxval(abs(err))

   ! Orthogonal-basis Fock matrices F' = S^-1/2 F S^-1/2
   call dgemm('T','N', nb,nb,nb, 1._dp, sminhalf, nb, fa, nb, 0._dp, tmat,       nb)
   call dgemm('N','N', nb,nb,nb, 1._dp, tmat,     nb, sminhalf, nb, 0._dp, fpr(:,:,1), nb)
   call dgemm('T','N', nb,nb,nb, 1._dp, sminhalf, nb, fb, nb, 0._dp, tmat,       nb)
   call dgemm('N','N', nb,nb,nb, 1._dp, tmat,     nb, sminhalf, nb, 0._dp, fpr(:,:,2), nb)

   ! DIIS: store this (F', e) pair for both spins; once switched on, replace
   ! F' by the extrapolated Fock matrices before diagonalising.
   call diis_add(fpr, err)
   if ((i >= 2) .and. (resmax < diis_start) .and. (.not.diis)) then
      diis = .true.
      write(9,*) "Starting DIIS (damping off)"
   end if
   nused = 0
   if (diis) call diis_extrapolate(fpr, nused)
   fprima = fpr(:,:,1)
   fprimb = fpr(:,:,2)

   ! --- Symmetry projection: zero off-diagonal l-blocks of F' ---
   call project_fock_to_lblocks(fprima)
   call project_fock_to_lblocks(fprimb)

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
      write(9,*) "Atomic SCF Converged"
      exit
   end if

   ! Rebuild density matrices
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

   ! Static density damping until DIIS takes over (as in the other drivers)
   if (.not. diis) then
      pa = (1._dp-dampfac) * pa + dampfac * polda
      pb = (1._dp-dampfac) * pb + dampfac * poldb
   end if

end do
call diis_free()
if (.not.converged) call warn_not_converged(maxscfiter)

write(9,*) "Final Alpha Eigenvalues:"
write(9,'(5F12.5)') eigsa
write(9,*) "Final Beta  Eigenvalues:"
write(9,'(5F12.5)') eigsb

if (prtlevl >= 4) then
   write(9,*) "Final Alpha Density Matrix:"
   trace = 0._dp
   do i = 1, nb
      write(9,'(7F12.6)') pa(i,:)
      trace = trace + pa(i,i)
   end do
   write(9,'(A,F10.5)') "  Trace (should equal nocca):", trace
   write(9,*) "Final Beta Density Matrix:"
   trace = 0._dp
   do i = 1, nb
      write(9,'(7F12.6)') pb(i,:)
      trace = trace + pb(i,i)
   end do
   write(9,'(A,F10.5)') "  Trace (should equal noccb):", trace
end if

allocate(cij(nb,nb))
cij = cmata

end subroutine incore_uhartreefock_atom


subroutine atomic_blocked_guess(sminhalf, hcore, cmata, cmatb)
! Builds an initial guess for atomic UHF by diagonalising the orthogonalised
! core Hamiltonian independently within each angular-momentum block.
! Uses atm_l_idx explicit index lists from molprops, correctly handling
! non-contiguous L-shell contributions.
use constants
use molprops
implicit none

real(dp), intent(in)  :: sminhalf(nb,nb), hcore(nb,nb)
real(dp), intent(out) :: cmata(nb,nb), cmatb(nb,nb)

real(dp) :: fprim(nb,nb), tmat(nb,nb)
integer  :: l, ldim, col_a, col_b, col_virt_a, col_virt_b
integer  :: i, ii, jj, mu, nu

real(dp), allocatable :: fblock(:,:), evecs(:,:), eblock(:)

! Form F' = S^{-1/2} H S^{-1/2}
call dgemm('T','N', nb,nb,nb, 1._dp, sminhalf, nb, hcore,    nb, 0._dp, tmat,  nb)
call dgemm('N','N', nb,nb,nb, 1._dp, tmat,     nb, sminhalf, nb, 0._dp, fprim, nb)

cmata = 0._dp
cmatb = 0._dp
tmat  = 0._dp

col_a      = 1
col_b      = 1
col_virt_a = nocca + 1
col_virt_b = noccb + 1

do l = 0, 2
   ldim = atm_l_nbf(l)
   if (ldim == 0) cycle

   allocate(fblock(ldim,ldim), evecs(ldim,ldim), eblock(ldim))

   ! Extract diagonal block of F' using index list
   do jj = 1, ldim
      nu = atm_l_idx(l)%idx(jj)
      do ii = 1, ldim
         mu = atm_l_idx(l)%idx(ii)
         fblock(ii,jj) = fprim(mu,nu)
      end do
   end do

   call wrapper_dsyev(ldim, fblock, eblock, evecs)

   ! Back-transform: c_AO(mu,i) = sum_{nu in l-block} sminhalf(mu,nu)*evec(nu_local,i)
   do i = 1, ldim
      do mu = 1, nb
         tmat(mu,i) = 0._dp
         do jj = 1, ldim
            nu = atm_l_idx(l)%idx(jj)
            tmat(mu,i) = tmat(mu,i) + sminhalf(mu,nu) * evecs(jj,i)
         end do
      end do
   end do

   ! Assign occupied MOs for this l-block
   do i = 1, atm_l_nocca(l)
      cmata(:, col_a) = tmat(:, i)
      col_a = col_a + 1
   end do
   do i = 1, atm_l_noccb(l)
      cmatb(:, col_b) = tmat(:, i)
      col_b = col_b + 1
   end do

   ! Virtual MOs for this l-block
   do i = atm_l_nocca(l)+1, ldim
      if (col_virt_a <= nb) then
         cmata(:, col_virt_a) = tmat(:, i)
         col_virt_a = col_virt_a + 1
      end if
   end do
   do i = atm_l_noccb(l)+1, ldim
      if (col_virt_b <= nb) then
         cmatb(:, col_virt_b) = tmat(:, i)
         col_virt_b = col_virt_b + 1
      end if
   end do

   deallocate(fblock, evecs, eblock)

end do

end subroutine atomic_blocked_guess


subroutine project_fock_to_lblocks(fprim)
! Zeros all off-diagonal angular-momentum blocks of the orthogonalised
! Fock matrix fprim in place. Uses explicit BF index lists atm_l_idx
! from molprops, so non-contiguous L-shell contributions are handled correctly.
use constants
use molprops
implicit none

real(dp), intent(inout) :: fprim(nb,nb)

integer :: l1, l2, ii, jj, mu, nu

do l1 = 0, 2
   if (atm_l_nbf(l1) == 0) cycle
   do l2 = 0, 2
      if (l2 == l1) cycle
      if (atm_l_nbf(l2) == 0) cycle
      ! Zero the l1-row, l2-col block
      do jj = 1, atm_l_nbf(l2)
         nu = atm_l_idx(l2)%idx(jj)
         do ii = 1, atm_l_nbf(l1)
            mu = atm_l_idx(l1)%idx(ii)
            fprim(mu,nu) = 0._dp
         end do
      end do
   end do
end do

end subroutine project_fock_to_lblocks
