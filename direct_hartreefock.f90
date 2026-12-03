subroutine direct_hartreefock()
use constants; use molprops ; use atomic_basis_set ; use shell_pairs ; use shell_details
use timing_mod ; use omp_lib ; use diis_mod ; use rpq_hist
implicit none

! ---------------------------------------------------------------------------
! HF convergence protocol (consensus version)
! ---------------------------------------------------------------------------
!  * Initial guess: superposition of atomic densities (SAD) or core Hamiltonian.
!
!  * FIXED tight integral threshold (intthresh) for EVERY build.  The integral
!    accuracy is never ramped: in an incremental scheme a loosened threshold
!    permanently discards small integrals that never re-enter (their dD has
!    collapsed by the time the threshold would tighten), biasing the converged
!    energy.  Per-cycle speed-up instead comes for free from ||dD|| shrinking as
!    the density settles, so density-weighted Schwarz screening removes more
!    quartets automatically.  (Haeser-Ahlrichs invariant; matches ORCA: fixed
!    Thresh, Schwarz prescreening, incremental Fock + periodic reset.)
!
!  * INCREMENTAL Fock built against the REPRESENTED density.  F is linear in D, so
!    F[D_new] = F_repr + F[D_new - D_repr] for any reference pair (D_repr,F_repr)
!    PROVIDED F_repr is the true Fock of D_repr.  DIIS diagonalises an EXTRAPOLATED
!    Fock, so the density that emerges is not the Fock-partner of the previous
!    density; differencing against "last iteration's density" would accumulate onto
!    an inconsistent baseline and bias the result.  We therefore keep an explicit
!    (p_repr, faobold) pair, difference against p_repr, and refresh BOTH every time
!    we actually build a Fock matrix -- consistent by construction under DIIS.
!    A periodic full reseed (resetfreq) still bounds floating-point accumulation.
!    In addition, the first time max|FPS-SPF| has converged but |deltaE| has
!    not, the next Fock matrix is built from scratch: the incremental energy
!    carries accumulated rounding noise (~1e-8 Eh for large molecules) that can
!    otherwise keep |deltaE| above econvthresh for many cycles.
!
!  * DIIS (shared module diis_mod, same as the other molecular SCF drivers) from
!    the first cycle, without density damping. (Starting DIIS only once the
!    error is small, with damping before, fails from the core-Hamiltonian guess:
!    the SCF then oscillates between two densities.)
!
!  * Converged when |deltaE| < econvthresh AND max|FPS-SPF| < pconvthresh.
!    If maxscfiter cycles pass without that, a warning is printed.
! ---------------------------------------------------------------------------

integer(i4b), parameter :: resetfreq=20
real(dp) :: f(nb,nb),fob(nb,nb), cmat(nb,nb), cmatob(nb,nb), p(nb,nb), pold(nb,nb), tmat(nb,nb)
real(dp) :: hcore(nb,nb), sminhalf(nb,nb), delp(nb,nb), delf(nb,nb), faobold(nb,nb)
real(dp) :: p_repr(nb,nb)                              ! density that faobold is the true Fock of
real(dp) :: resmax,resid(nb,nb)
real(dp) :: eigs(nb), eeold, deltae, deltap
real(dp) :: tfock, tla, tfockt, tlat, ttot
real(dp) :: t_fock_start, t_fock_end, t_la_start
integer(i4b) :: i,k, mu, nu, nusediis,nfull
logical(lgt) :: fullfock, converged
logical(lgt) :: cleanbuild_done                   ! the one clean rebuild near convergence was made

! BENCHMARK only: copies of the incremental density dD = p - p_repr that the
! SCF actually used, taken the first time max|dD| falls below each tier.
! bench_fock then times Fock builds from these as well (realistic screening).
integer(i4b), parameter :: ntier = 3
real(dp), parameter :: dtier_thr(ntier) = (/ 1.e-2_dp, 1.e-4_dp, 1.e-6_dp /)
real(dp), allocatable :: dtier(:,:,:)            ! (nb, nb, ntier)
integer(i4b) :: dtier_cycle(ntier), itier        ! SCF cycle of each copy (0: none)
real(dp) :: dtier_max(ntier), dmax               ! max|dD| of each copy

! First obtain the matrix S^-1/2 that orthogonalizes the basis
hcore=t1e+v1e
tfock = 0._dp ;  tla = 0._dp ;  tfockt = 0._dp ;  tlat = 0._dp
call wrapper_dsyev(nb,s1e,eigs,p)
tmat = 0._dp
do i=1,nb
  call daxpy(nb,1._dp/sqrt(eigs(i)),p(:,i),1,tmat(:,i),1)
end do
call dgemm ("N","T",nb,nb,nb,1._dp,p,nb,tmat,nb,0._dp,sminhalf,nb)

! Set up some things for DIIS among others
call diis_init(nb, 1)
converged=.false.
if (benchmark .or. dumppairs) then
   allocate(dtier(nb,nb,ntier))
   dtier = 0._dp ;  dtier_cycle = 0 ;  dtier_max = 0._dp
end if
fullfock=.true.
cleanbuild_done=.false.
hcore=t1e+v1e
eelec=0._dp

! Build the guess density - either core hamiltonian or superposition of densities
if (densup) then
  p=0._dp
  k=0
  do i=1,natom
     p(k+1:k+nbfsat(i),k+1:k+nbfsat(i))=basdmat(1:nbfsat(i),1:nbfsat(i),bsref(i))
     k=k+nbfsat(i)
  end do
  write (9,*) "Built a guess density matrix by superimposing atom densities."
  pold=p
else
  call dgemm("N","N",nb,nb,nb,1._dp,hcore,nb,sminhalf,nb,0._dp,tmat,nb)
  call dgemm("T","N",nb,nb,nb,1._dp,sminhalf,nb,tmat,nb,0._dp,fob,nb)
  call wrapper_dsyev(nb,fob,eigs,tmat)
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
  ! calc initial energy
  eelec=0._dp
  do nu = 1, nb
    do mu = 1, nb
      eelec=eelec+p(mu,nu)*hcore(mu,nu)
    end do
  end do
  write (9,'(A,2F20.10)') "Electronic & total Energy from Hcore:",eelec,eelec+unuc
end if

write (9,*) ""
write (9,'(A,I4)') " OpenMP threads for the Fock build:", omp_get_max_threads()
write (9,*) "Starting HF cycles: cycle, etot, deltae, deltap, max|FPS-SPF|, tfock, tlinalg, nDIIS"
write (9,'(A,I15)') "Total number of shell quadruples:",nshellpairs*(nshellpairs+1)/2
call time_checker(0, " ")
tfockt=0._dp
tlat=0._dp
do i=1,maxscfiter
    f=hcore
    eeold=eelec
    t_fock_start = omp_get_wtime()
    if (fullfock) then
       ! Baseline build at the tight threshold; establish the represented pair.
       call fock_build_direct_diag(f,p,intthresh)
       call fock_build_non_diag(f,p,intthresh)
       faobold=f ;  p_repr=p            ! F_repr is now the true Fock of p
       fullfock=.false.
       nfull=0
    else
       ! Incremental build vs the REPRESENTED density (not the previous density).
       delp=p-p_repr
       if (benchmark .or. dumppairs) then   ! keep the first dD below each tier (bench_fock, dump_pairs)
          dmax = maxval(abs(delp))
          do itier = 1, ntier
             if ((dtier_cycle(itier) == 0) .and. (dmax < dtier_thr(itier))) then
                dtier(:,:,itier) = delp
                dtier_cycle(itier) = i
                dtier_max(itier) = dmax
             end if
          end do
       end if
       delf=0._dp
       call fock_build_direct_diag(delf,delp,intthresh)
       call fock_build_non_diag(delf,delp,intthresh)
       f=faobold+delf
       faobold=f ;  p_repr=p            ! F is now the honest Fock of p: refresh the pair
       nfull=nfull+1
       if (nfull.eq.resetfreq) fullfock=.true.   ! periodic full reseed
    end if
    t_fock_end = omp_get_wtime()
    tfock = t_fock_end - t_fock_start
    tfockt = tfockt + tfock
! get energy for new fock matrix
    eelec=0._dp
    do nu = 1, nb
        do mu = 1, nb
            eelec=eelec+p(mu,nu)*(hcore(mu,nu)+F(mu,nu))
        end do
    end do
    eelec=eelec/2._dp
    deltae=eelec-eeold
    etot=eelec+unuc
    call dgemm ("N","N",nb,nb,nb,1._dp,f,nb,sminhalf,nb,0._dp,tmat,nb)
    call dgemm ("T","N",nb,nb,nb,1._dp,sminhalf,nb,tmat,nb,0._dp,fob,nb)
    call calc_resid(nb,f,s1e,sminhalf,p,resid)
    resmax=maxval(abs(resid))

    ! DIIS: store this (F', e) pair and replace F' by the extrapolated Fock
    ! matrix before diagonalising (in the first cycle, F' itself).
    call diis_add(fob, resid)
    call diis_extrapolate(fob, nusediis)

    t_la_start = omp_get_wtime()
    call wrapper_dsyev(nb,fob,eigs,cmatob)
    call dgemm("N","N",nb,nb,nb,1._dp,sminhalf,nb,cmatob,nb,0._dp,cmat,nb)   ! C = S^-1/2 C'
    tla = omp_get_wtime() - t_la_start
    tlat = tlat + tla

    deltap=maxval(abs(p-pold))
    write (9,'(I3,4F20.10,2F12.3,I4)') i,etot,deltae,deltap,resmax,tfock,tla,nusediis
    if ((abs(deltae).lt.econvthresh).and.(resmax.lt.pconvthresh).and.(i.gt.1)) then
       converged=.true.
       write (9,*) "SCF Converged"
       exit
    end if

    ! Orbitals converged, energy not: the energy of an incrementally built
    ! Fock matrix carries accumulated rounding noise. The first time this
    ! happens, build the next Fock matrix from scratch (once per SCF; the
    ! periodic reseed above remains).
    if ((resmax.lt.pconvthresh) .and. (nfull.gt.0) .and. (.not.cleanbuild_done)) then
       fullfock=.true.
       cleanbuild_done=.true.
    end if

    ! Form the new density. NB: p at the top of the next cycle is exactly the
    ! density the next build sees, so p_repr (set in the build branch) stays
    ! consistent.
    pold=p
    ! P = 2 C_occ C_occ^T (BLAS dgemm; the intrinsic matmul is serial and slow for large nb)
    call dgemm("N","T",nb,nb,nocc,2._dp,cmat,nb,cmat,nb,0._dp,p,nb)
end do
call diis_free()
if (.not.converged) call warn_not_converged(maxscfiter)
write (9,'(A,2F12.3)') "Total Fock/Linalg time (s):",tfockt,tlat
call time_checker(-1, "SCF loop total:")

! Optional post-convergence benchmark of the Fock build (BENCHMARK Y) and
! stub completeness test (BENCHCHECK Y), see bench_fock.f90.
! p is the converged density and f its Fock matrix (the loop exits before
! a new density is formed), so the rebuilds can be checked against f.
if (benchmark .or. benchcheck) then
   if (converged) then
      if (benchmark)  call bench_fock(p, f, hcore, ntier, dtier, dtier_cycle, dtier_max, dtier_thr)
      if (benchcheck) call bench_check(p)
      call time_checker(-1, "Benchmark / check:")
   else
      write (9,*) "BENCHMARK / BENCHCHECK skipped: the SCF did not converge."
   end if
end if

! Optional shell-pair dump (DUMPPAIRS Y), see dump_pairs.f90: Q, max|D| and
! max|dD| per shell pair at the converged density p.
if (dumppairs) then
   if (converged) then
      call dump_pairs(p, ntier, dtier, dtier_cycle, dtier_max)
      call time_checker(-1, "Shell-pair dump:")
   else
      write (9,*) "DUMPPAIRS skipped: the SCF did not converge."
   end if
end if

! Optional R_PQ histograms (DUMPRPQ Y), see rpq_hist.f90: one extra Fock build
! at the converged density p, binned by the distance between the shell pairs.
if (dumprpq) then
   if (converged) then
      call rpq_build(p)
      call time_checker(-1, "R_PQ histogram build:")
   else
      write (9,*) "DUMPRPQ skipped: the SCF did not converge."
   end if
end if

write (9,*) "Final Eigenvalues:"
write (9,'(5F12.5)') eigs
if (prtlevl.ge.3) then
  write (9,*) "Final Eigenvectors: (orbital number, energy, then coefficients)"
  do i=1,nb
     write (9,'(I4,F12.5)') i, eigs(i)
     write (9,'(7F12.6)') cmat(:,i)
  end do
end if
! MO coefficients and energies for later steps (Molden output), as in incore_hartreefock
if (allocated(cij))  deallocate(cij)
if (allocated(moen)) deallocate(moen)
allocate(cij(nb,nb), moen(nb))
cij  = cmat
moen = eigs

return
end subroutine direct_hartreefock


subroutine warn_not_converged(niter)
! Called by every SCF driver when the iteration limit is reached without
! meeting the convergence criteria. The energy printed last is NOT a
! converged result; the warning goes to the output file and the screen.
use constants
implicit none

integer(i4b), intent(in) :: niter

write (9,'(A,I4,A)') " WARNING: SCF NOT CONVERGED after ", niter, &
                     " cycles (increase MAXITER?)"
write (*,'(A,I4,A)') " WARNING: SCF NOT CONVERGED after ", niter, &
                     " cycles (increase MAXITER?)"

end subroutine warn_not_converged
