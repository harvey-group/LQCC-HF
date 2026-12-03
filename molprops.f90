module molprops
use constants
implicit none
save

! ============================================================
! Global program settings and limits
! ============================================================

integer, parameter :: maxat     = 1000  ! Maximum number of atoms
integer, parameter :: maxb      = 5000  ! Maximum number of basis functions
integer, parameter :: maxsh     = 1000  ! Maximum number of shells
integer, parameter :: maxelbas  = 100   ! Maximum number of elements in a basis file
integer, parameter :: maxfuncel = 50    ! Maximum number of shells per element
integer, parameter :: maxfuncat = 100   ! Maximum number of basis functions per atom
integer, parameter :: maxprim   = 10    ! Maximum number of primitives per shell
integer, parameter :: maxpath   = 256   ! Maximum length of a file name (command-line arguments)

integer :: prtlevl                      ! Print level: 1=normal, 2=high, 3=ultrahigh

! ============================================================
! Angular momentum index parameters
! Consensus version supports S, P, D and L (SP) shells only.
! labcdmax = 9: (dd|dd) needs 8; first derivatives of density-fitting
! integrals need 9 (e.g. a raised (fd|g) or (h|g), see df_integrals).
! ============================================================

integer, parameter :: nfuncl(0:10)  = (/ 1, 3, 5, 7, 9, 11, 0, 0, 0, 0, 4 /)
! Number of spherical harmonic functions for a given l (index 10 = L shell)

integer, parameter :: nfunccl(0:10) = (/ 1, 3, 6, 10, 15, 21, 0, 0, 0, 0, 4 /)
! Number of Cartesian functions for a given l (index 10 = L shell)

integer, parameter :: labcdmax = 9
! Maximum total angular momentum in any integral class.

integer, parameter :: min1max  = (labcdmax+1)*(labcdmax+2)*(labcdmax+3)/6
integer, parameter :: plu1max  = (labcdmax+1)*labcdmax*(labcdmax+2)/6

integer, parameter, dimension(2,0:labcdmax) :: lstartend = reshape( &
     (/ 1,1, 2,4, 5,10, 11,20, 21,35, 36,56, 57,84, 85,120, 121,165, 166,220 /), &
     (/ 2, labcdmax+1 /) )
! lstartend(1,l) and lstartend(2,l) give the first and last 1D index
! for Cartesian functions of angular momentum l.

! Index mapping arrays (populated by buildindices)
integer :: min1b(2, 0:min1max)           ! Route to decrement angular momentum by 1
integer :: minus1(3, 0:min1max)          ! Decrement table: direction -> lower index
integer :: plus1(3, 0:plu1max)           ! Increment table: direction -> higher index
integer :: indexps(3, 0:min1max)         ! (l,m,n) exponent triple for each 1D index
integer :: minus1s(3, 0:35)             ! Small version of minus1, up to d functions (pp|pp)

! Composite pair index arrays (populated by buildindices)
integer, allocatable :: ind2(:,:)        ! Composite index ind2(i,j) = ij pair index
integer, allocatable :: ioff(:)          ! Offset array for triangular indexing
integer, allocatable :: revind2(:,:)     ! Reverse map: pair index -> (i,j)

! Spherical harmonic transformation matrices (populated by buildharmon)
! matharmon(ic, is, l) is the coefficient of Cartesian component ic in
! spherical function is, for a shell of angular momentum l = 0..lharm
! (up to g, for the density-fitting auxiliary basis).
! matharmond(ic, is) is the d block in the order used by the orbital-basis
! integral routines. Dimensions: 6 Cartesian, 5 spherical.
integer, parameter :: lharm = 4
real(dp) :: matharmon((lharm+1)*(lharm+2)/2, 2*lharm+1, 0:lharm)
real(dp) :: matharmond(6, 5)

! ============================================================
! Molecule description
! ============================================================

character(len=40) :: title
integer :: natom, nb, nbs, npr, nb2, nocc
! natom: number of atoms; nb: number of basis functions;
! nbs: number of basis function pairs; npr: number of primitives;
! nb2: nb*(nb+1)/2; nocc: occupied orbitals (RHF)

integer :: charge                    ! Total molecular charge (default 0)
integer :: mult                      ! Spin multiplicity 2S+1 (default 1)
integer :: sz, nocca, noccb          ! Open shell: sz=mult-1=na-nb, nocca=na, noccb=nb

! Per-angular-momentum electron counts for atomic UHF guess and symmetry projection.
! Set by aufbau_config in genconfig.f90 before calling incore_uhartreefock_atom.
!   atm_l_nocca(l) : number of alpha electrons in l-block (l=0=S, 1=P, 2=D)
!   atm_l_noccb(l) : number of beta  electrons in l-block
!   atm_l_nbf(l)   : total number of basis functions of type l
!   atm_l_idx(l)%idx : explicit list of BF indices for l-type (handles non-contiguous L-shells)
integer :: atm_l_nocca(0:2), atm_l_noccb(0:2), atm_l_nbf(0:2)
type :: idx_list
   integer, allocatable :: idx(:)
end type idx_list
type(idx_list) :: atm_l_idx(0:2)
integer, allocatable :: nbfsat(:)    ! Number of basis functions per atom

character(len=2), allocatable :: atlabels(:)   ! Atomic symbols
real(dp), allocatable :: atcoords(:,:)         ! Atomic coordinates (bohr)
real(dp), allocatable :: angcoords(:,:)        ! Atomic coordinates (Angstrom)
real(dp), allocatable :: nuccharges(:)         ! Nuclear charges
integer,  allocatable :: atznumber(:)          ! Atomic numbers

! ============================================================
! Molecular orbital data
! ============================================================

real(dp), allocatable :: cij(:,:)     ! MO coefficients, cij(mu,i): AO mu, MO i (nb x nb)
real(dp), allocatable :: moen(:)      ! MO energies (RHF: canonical, of the final Fock matrix)

real(dp) :: unuc, eelec, etot, lshft
! Nuclear repulsion, electronic, total energies; level shift

logical(lgt) :: densup    ! Use superposition-of-atomic-densities initial guess
logical(lgt) :: molden    ! MOLDEN Y (default): RHF orbitals in Molden format (molden_out.f90)
character(len=maxpath) :: moldenfile ! its name: the output file name with .molden for the extension
character(len=maxpath) :: pairsfile  ! with DUMPPAIRS Y, the shell-pair dump (.pairs; dump_pairs.f90)
character(len=maxpath) :: rpqfile    ! with DUMPRPQ Y, the R_PQ histograms (.rpq; rpq_hist.f90)
logical(lgt) :: directscf ! Use direct SCF (recompute integrals each iteration)
logical(lgt) :: densityfit ! Density-fitted RHF (needs an auxiliary basis, 4th argument)
logical(lgt) :: uhf       ! Unrestricted HF (in-core only)
logical(lgt) :: levshft   ! Apply level shifting to aid convergence
logical(lgt) :: integralcheck ! Run integral checking mode (compare production vs reference)
logical(lgt) :: integraltiming ! In-core integral pass without storing the integrals (timing only)
logical(lgt) :: dfintcheck   ! Density-fitting integral check (reference integrals, needs aux basis)
logical(lgt) :: dfderivcheck ! Density-fitting derivative-integral check (finite differences, needs aux basis)
logical(lgt) :: oederivcheck ! One-electron general routines and derivatives check (OEDERIVCHECK)
logical(lgt) :: gradient     ! Nuclear gradient (GRADIENT Y; DF-RHF only)
logical(lgt) :: genconfig ! Generate atomic density matrices for all elements in basis file

! Post-convergence Fock-build benchmark (direct RHF only; see bench_fock.f90)
logical(lgt) :: benchmark = .false.          ! input BENCHMARK Y
integer      :: benchrepeat = 3              ! input BENCHREPEAT n: rebuilds per variant
logical(lgt) :: bench_schwarz_only = .false. ! variant R1: set by bench_fock, read by
                                             ! fock_build_non_diag (never set by input)
logical(lgt) :: bench_stub = .false.         ! R3: stub kernels in fock_build_non_diag_bench
logical(lgt) :: bench_skip_digest = .false.  ! R4/R5: blocks not added into F (bench copy)
logical(lgt) :: bench_rpq = .false.          ! DUMPRPQ: R_PQ hooks in the bench copy, set
                                             ! only by rpq_build (never by input)
logical(lgt) :: benchcheck = .false.         ! input BENCHCHECK Y: stub completeness test
logical(lgt) :: dumppairs = .false.          ! input DUMPPAIRS Y: shell-pair dump after direct RHF
real(dp), allocatable :: qpair_all(:)        ! DUMPPAIRS: Schwarz factor Q of EVERY shell pair,
                                             ! indexed ind2(sh1,sh2), set in cmpt2e_diag (0 if all
                                             ! its primitive pairs were dropped)
real(dp) :: qmax_pairs = 0._dp               ! DUMPPAIRS: Q_max, the largest Schwarz factor
logical(lgt) :: dumprpq = .false.            ! input DUMPRPQ Y: R_PQ histograms after direct RHF

! Boys function data lives in module boys.

! ============================================================
! One-electron integral storage
! ============================================================

real(dp), allocatable :: s1e(:,:)     ! Overlap integrals
real(dp), allocatable :: t1e(:,:)     ! Kinetic energy integrals
real(dp), allocatable :: v1e(:,:)     ! Nuclear attraction integrals

! ============================================================
! Two-electron integral storage
!
! Diagonal shell-pair quartets (bra pair = ket pair, all (ab|ab)-type
! shell quartets), computed once by cmpt2e_diag and used by the direct
! SCF (fock_build_direct_diag). They are classified by the coincidences
! of their AO indices (mu nu | lambda sigma):
!   aaaa : mu=nu=lambda=sigma
!   aabb : mu=nu, lambda=sigma, mu/=lambda
!   abab : mu=lambda, nu=sigma, mu/=nu
!   aabc : mu=nu, lambda/=sigma (or lambda=sigma, mu/=nu)
!   abcd_d : all other diagonal-quartet integrals
! ============================================================

integer :: naaaa, naabb, nabab, naabc, nabcd_d
integer :: maxabcd_d

integer, allocatable :: aonaaaa(:)
integer, allocatable :: aonaabb(:)
integer, allocatable :: aonabab(:)
integer, allocatable :: aonaabc(:,:)
integer, allocatable :: aonabcd_d(:,:)

real(dp), allocatable :: i2eaaaa(:)
real(dp), allocatable :: i2eaabb(:)
real(dp), allocatable :: i2eabab(:)
real(dp), allocatable :: i2eaabc(:)
real(dp), allocatable :: i2eabcd_d(:)

! Eightfold-packed in-core store: one slot per unique integral (ij|kl),
! with i>=j, k>=l and ij>=kl, at position ind4(ind2(i,j),ind2(k,l)).
! Screened integrals keep the value zero. Allocated by allocate_eri.
integer(i8b) :: neri                       ! nb2*(nb2+1)/2 slots
real(dp), allocatable :: eri(:)

! ============================================================
! Convergence thresholds and defaults
! ============================================================

! The defaults are the "default" set of tests/reference_energies.dat, so an
! input without threshold keywords gives the documented default behaviour.
real(dp) :: intthresh    = 1.d-12  ! Integral threshold (input INTTHRESH). Also sets
                                    ! the shell-pair cutoff (Q_ab*Q_max >= intthresh,
                                    ! see cmpt2e_diag) and, by default, primpairthresh
real(dp), parameter :: primfactor = 1.d-4   ! default primpairthresh = primfactor * intthresh
real(dp) :: primpairthresh = -1._dp ! Primitive-pair cutoff (input PRIMTHRESH);
                                    ! negative = not given: primfactor * intthresh
real(dp) :: econvthresh  = 1.d-9   ! Energy convergence threshold (delta E)
real(dp) :: pconvthresh  = 1.d-7   ! Convergence threshold on the DIIS error, max|FPS-SPF|
                                    ! (orthogonal basis; input keyword PCONVTHR)
integer  :: maxscfiter   = 50      ! Maximum SCF cycles, all drivers (input keyword MAXITER)

contains

pure function ind4(ij, kl)
! Position of the unique integral (ij|kl) in eri, for pair indices ij, kl
! (from ind2). Either order of ij and kl gives the same position.
integer, intent(in) :: ij, kl
integer(i8b) :: ind4
integer(i8b) :: a, b
a = max(ij, kl)
b = min(ij, kl)
ind4 = a * (a - 1) / 2 + b
end function ind4

end module molprops
