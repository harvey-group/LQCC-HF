! ============================================================
! Module atomic_basis_set
! Stores the element-level basis set data as read from the
! basis file. Indexed by element (1..nbasats), not by atom.
! ============================================================

module atomic_basis_set
use constants
use molprops
implicit none
save

type basis_shell
   character(len=1) :: bas_sh_type   ! 's', 'p', 'd', or 'l'
   integer          :: basnzet        ! Number of primitives
   real(dp)         :: baszeta(maxprim) ! Exponents
   real(dp)         :: basdjk(maxprim)  ! Contraction coeffs (normalised-primitive convention on input;
                                        ! converted to unnormalised-primitive convention by normalize())
   real(dp)         :: basdjkl(maxprim) ! Extra p/s ratio for L shells (after normalize())
   real(dp)         :: basdjko(maxprim) ! Contraction coeffs as read from the file (normalised-
                                        ! primitive convention; for output, e.g. Molden)
   real(dp)         :: basdjklo(maxprim) ! L shells: p coefficients as read from the file
end type basis_shell

integer                          :: nbasats        ! Number of distinct elements in basis file
logical                          :: bas_dmat_incl  ! True if atomic density matrices are included
character(len=2),   allocatable  :: basels(:)      ! Element labels (nbasats)
integer,            allocatable  :: bas_n_sh(:)    ! Total shells per element
integer,            allocatable  :: bas_n_func(:)  ! Total contracted BFs per element
integer,            allocatable  :: bas_n_s_sh(:)  ! S shells per element
integer,            allocatable  :: bas_n_p_sh(:)  ! P shells per element
integer,            allocatable  :: bas_n_d_sh(:)  ! D shells per element
integer,            allocatable  :: bas_n_l_sh(:)  ! L shells per element
integer,            allocatable  :: bas_n_pr_s_sh(:) ! Primitive S shells per element
integer,            allocatable  :: bas_n_pr_p_sh(:) ! Primitive P shells per element
integer,            allocatable  :: bas_n_pr_d_sh(:) ! Primitive D shells per element
integer,            allocatable  :: bas_n_pr_l_sh(:) ! Primitive L shells per element
type(basis_shell),  allocatable  :: bas_sh(:,:)    ! Shell data (maxfuncel x nbasats)
real(dp),           allocatable  :: basdmat(:,:,:) ! Atomic density matrices (maxfuncat x maxfuncat x nbasats)

end module atomic_basis_set


! ============================================================
! Module shell_details
! Stores the shell data spread onto the actual atoms of the
! molecule. Indexed by shell number (1..nsh).
! ============================================================

module shell_details
use constants
use molprops
implicit none
save

! Shell type codes used throughout (shtyp field and type arrays)
integer, parameter :: SHTYP_S = 1
integer, parameter :: SHTYP_P = 2
integer, parameter :: SHTYP_D = 3
integer, parameter :: SHTYP_L = 4   ! SP combined shell

type shell
   integer  :: aosh           ! Index of first AO basis function in this shell
   integer  :: shtyp          ! Shell type: SHTYP_S/P/D/L (1/2/3/4)
   integer  :: nzet           ! Number of primitives
   integer  :: atsh           ! Atom number on which this shell is centred
   integer  :: el_for_dmat    ! Element index in basis set list (for SAD guess)
   real(dp) :: xsh(3)         ! Cartesian coordinates of the shell centre (bohr)
   real(dp) :: zeta(maxprim)  ! Primitive exponents
   real(dp) :: djk(maxprim)   ! Contraction coefficients (unnormalised-primitive convention)
   real(dp) :: djkl(maxprim)  ! p/s ratio for L shells; unused for S/P/D shells
   real(dp) :: djko(maxprim)  ! Contraction coefficients as in the basis file (normalised-
                              !   primitive convention; L shells: the s ones), for output
   real(dp) :: djklo(maxprim) ! L shells: the p coefficients as in the basis file
end type shell

integer                    :: nsh               ! Total number of contracted shells
integer                    :: nshs, nshp, nshd, nshl  ! Count per type
integer                    :: npsh              ! Total primitive shells
integer                    :: npshs, npshp, npshd, npshl ! Primitive count per type

type(shell), allocatable   :: shells(:)         ! All shells (1..nsh)
integer,     allocatable   :: s_shells(:)       ! Indices of S shells in shells(:)
integer,     allocatable   :: p_shells(:)       ! Indices of P shells in shells(:)
integer,     allocatable   :: d_shells(:)       ! Indices of D shells in shells(:)
integer,     allocatable   :: l_shells(:)       ! Indices of L shells in shells(:)
integer,     allocatable   :: bsref(:)          ! Map: atom index -> element index in basis set

end module shell_details


! ============================================================
! Module shell_pairs
! Stores contracted and primitive shell-pair data for all
! significant pairs, in a single unified array each.
!
! Shell-pair type codes (used in contr_pair%typ and the
! integer arrays that group pairs by type):
!
!   1  = SS    6  = PD   (lower AM always in bra: l1 <= l2)
!   2  = SP    7  = PL
!   3  = SD    8  = DD
!   4  = SL    9  = DL
!   5  = PP   10  = LL
!
! The bra pair always carries the lower total angular momentum
! (shprs(n)%totl_bra <= shprs(n)%totl_ket). For same-type
! pairs (SS, PP, DD, LL) the convention is sh1 <= sh2.
! ============================================================

module shell_pairs
use constants
implicit none
save

! Number of distinct shell-pair type combinations
integer, parameter :: N_PAIR_TYPES = 10

! Type-code constants for readability in select case constructs
integer, parameter :: TYP_SS = 1
integer, parameter :: TYP_SP = 2
integer, parameter :: TYP_SD = 3
integer, parameter :: TYP_SL = 4
integer, parameter :: TYP_PP = 5
integer, parameter :: TYP_PD = 6
integer, parameter :: TYP_PL = 7
integer, parameter :: TYP_DD = 8
integer, parameter :: TYP_DL = 9
integer, parameter :: TYP_LL = 10

type contr_pair
   ! Identifies the pair
   integer  :: typ             ! Type code TYP_SS .. TYP_LL
   integer  :: sh1, sh2        ! Shell indices (into shells(:) in shell_details)
   integer  :: l1, l2, totl   ! Angular momenta of sh1, sh2, and their sum
   integer  :: aosh1, aosh2   ! First AO index for sh1 and sh2
   integer  :: nprsh1, nprsh2 ! Number of primitives for sh1 and sh2
   ! Primitive pair index range
   integer  :: nzz             ! Number of significant primitive pairs
   integer  :: zz1             ! First primitive pair index in pprs(:)
   integer  :: zzn             ! Last  primitive pair index in pprs(:)
   ! Geometry and screening
   real(dp) :: rab(3)          ! Vector from centre of sh1 to centre of sh2 (bohr)
   real(dp) :: schw            ! Schwartz bound sqrt((ab|ab))
   logical  :: samesh          ! True if sh1 == sh2
end type contr_pair

type prim_pair
   integer  :: parpair         ! Parent contracted pair index in shprs(:)
   real(dp) :: ax(3), bx(3)   ! Coordinates of centres A and B
   real(dp) :: zet_a, zet_b   ! Primitive exponents
   real(dp) :: pab             ! p = zeta_a + zeta_b
   real(dp) :: pm1             ! 1/p
   real(dp) :: hpm1            ! 1/(2p)
   real(dp) :: qab             ! zeta_a * zeta_b / p  (reduced exponent)
   real(dp) :: Px(3)           ! Gaussian product centre P = (zeta_a*A + zeta_b*B)/p
   real(dp) :: ppx(3)          ! Unnormalised: zeta_a*A + zeta_b*B
   real(dp) :: rap(3), rbp(3)  ! Vectors A->P and B->P
   real(dp) :: qr2             ! qab * |A-B|^2
   real(dp) :: expfac          ! exp(-qab * |A-B|^2)
   real(dp) :: kab             ! Prefactor: contraction coeff * exp(-qab*r^2) * normalisation
   real(dp) :: ddab            ! Product of primitive normalisation factors djk_a * djk_b
   real(dp) :: djkla           ! Additional L-shell factor for centre A (p/s ratio)
   real(dp) :: djklb           ! Additional L-shell factor for centre B
   real(dp) :: djklab          ! Product djkla * djklb
end type prim_pair

! --- Unified arrays ---
integer                          :: nshellpairs  ! Total contracted pairs (all types)
integer                          :: nprimpairs   ! Total significant primitive pairs

! Final screened, Schwartz-sorted arrays (populated by cmpt2e_diag)
type(contr_pair), allocatable    :: shprs(:)
type(prim_pair),  allocatable    :: pprs(:)

! Temporary arrays in shell-index order (populated by precalcs_kabs,
! used by cmpt2e_diag to compute Schwartz bounds, then deallocated)
type(contr_pair), allocatable    :: shprs_tmp(:)
type(prim_pair),  allocatable    :: pprs_tmp(:)

! --- Per-type counts and index arrays ---
! npairs_by_type(t)   : number of contracted pairs of type t
! pair_idx(t)%idx(:)  : indices into shprs(:) for pairs of type t,
!                       sorted by decreasing Schwartz bound
integer :: npairs_by_type(N_PAIR_TYPES)

type pair_index_list
   integer, allocatable :: idx(:)
end type pair_index_list
type(pair_index_list) :: pair_idx(N_PAIR_TYPES)


end module shell_pairs
