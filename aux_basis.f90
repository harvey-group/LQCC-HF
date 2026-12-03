! ============================================================
! Module aux_basis_set
! The auxiliary (density-fitting) basis, spread onto the atoms
! of the molecule. Indexed by auxiliary shell (1..nauxsh).
! Auxiliary functions are numbered 1..naux, shell by shell;
! a shell of angular momentum l has 2l+1 spherical functions
! (for l = 1: x, y, z), in the order of matharmon.
! ============================================================

module aux_basis_set
use constants
use molprops
implicit none
save

integer, parameter :: lmaxaux = 4      ! s, p, d, f, g

type aux_shell
   integer  :: l              ! Angular momentum (0..lmaxaux)
   integer  :: aofirst        ! Index of the first auxiliary function of the shell
   integer  :: nzet           ! Number of primitives
   integer  :: atsh           ! Atom on which the shell is centred
   real(dp) :: xsh(3)         ! Centre (bohr)
   real(dp) :: zeta(maxprim)  ! Primitive exponents
   real(dp) :: djk(maxprim)   ! Contraction coefficients (unnormalised-primitive
                              ! convention, common constant per shell; see normalize)
end type aux_shell

integer                      :: nauxsh        ! Number of auxiliary shells
integer                      :: naux          ! Number of auxiliary functions
type(aux_shell), allocatable :: auxshells(:)

! Density-fitting integrals (production)
real(dp), allocatable :: vmetric(:,:)      ! Coulomb metric (P|Q), naux x naux
                                           ! (its Cholesky factor in df_setup)
real(dp), allocatable :: bdf(:,:)          ! Fitted integrals B(mu nu, Q), nb2 x naux
real(dp) :: tdf_j, tdf_k                   ! Accumulated J and K build times (s)

end module aux_basis_set


subroutine read_aux_basis(auxfile)
! Reads an auxiliary basis file (same format as the orbital basis files,
! without density matrices; shell types S, P, D, F, G; no L shells) and
! places its shells on the atoms of the molecule, in atom order and, for
! each atom, in file order.
!
! The file is read twice: first to count the shells on the atoms (so that
! auxshells can be allocated), then to fill them in.
use constants
use molprops
use aux_basis_set
implicit none

character(len=maxpath), intent(in) :: auxfile

character(len=30) :: bla
character(len=2)  :: el
character(len=1)  :: typ
integer :: pass, nel, dmat, iel, ish, nshel, nz, iz, l, k, iat
integer :: nperl(0:lmaxaux)
logical :: found(natom)
real(dp) :: zeta(maxprim), djk(maxprim)

do pass = 1, 2

   open(unit=8, file=auxfile, status='old')
   read(8,*) bla, nel, dmat
   found = .false.
   k     = 0               ! shell counter
   nperl = 0

   do iel = 1, nel
      read(8,*) nshel
      read(8,*) el
      call to_lower(el)
      do ish = 1, nshel
         read(8,*) typ, nz
         call to_lower(typ)
         select case (typ)
         case ('s') ; l = 0
         case ('p') ; l = 1
         case ('d') ; l = 2
         case ('f') ; l = 3
         case ('g') ; l = 4
         case default
            write(*,*) "Auxiliary basis: shell type ", typ, " not supported (element ", el, ")"
            stop "read_aux_basis: unsupported shell type"
         end select
         if (nz > maxprim) stop "read_aux_basis: too many primitives (maxprim)"
         do iz = 1, nz
            read(8,*) zeta(iz), djk(iz)
         end do
         call normalize(nz, zeta(1:nz), l, djk(1:nz))
         ! Put a copy of the shell on every atom of this element
         do iat = 1, natom
            if (trim(atlabels(iat)) /= trim(el)) cycle
            found(iat) = .true.
            k = k + 1
            nperl(l) = nperl(l) + 1
            if (pass == 2) then
               auxshells(k)%l        = l
               auxshells(k)%nzet     = nz
               auxshells(k)%atsh     = iat
               auxshells(k)%xsh      = atcoords(iat,:)
               auxshells(k)%zeta     = 0._dp
               auxshells(k)%djk      = 0._dp
               auxshells(k)%zeta(1:nz) = zeta(1:nz)
               auxshells(k)%djk(1:nz)  = djk(1:nz)
            end if
         end do
      end do
      read(8,*) bla        ! the '****' separator
   end do
   close(8)

   if (pass == 1) then
      do iat = 1, natom
         if (.not. found(iat)) then
            write(*,*) "Auxiliary basis has no functions for element ", atlabels(iat)
            stop "read_aux_basis: element missing"
         end if
      end do
      nauxsh = k
      allocate(auxshells(nauxsh))
   end if

end do

! Order the shells by atom (the loops above give element order), and number
! the auxiliary functions
call sort_aux_shells_by_atom()
naux = 0
do k = 1, nauxsh
   auxshells(k)%aofirst = naux + 1
   naux = naux + 2 * auxshells(k)%l + 1
end do

write(9,*)
write(9,'(A,A)') " Auxiliary basis: ", trim(auxfile)
write(9,'(A,I6,A,5I6)') "  Shells:", nauxsh, "   S/P/D/F/G:", nperl
write(9,'(A,I6)')       "  Auxiliary functions (spherical):", naux
flush(9)

contains

subroutine sort_aux_shells_by_atom()
! Stable reordering of auxshells by atom number (file order kept per atom)
type(aux_shell), allocatable :: tmp(:)
integer :: n, a, j
allocate(tmp(nauxsh))
n = 0
do a = 1, natom
   do j = 1, nauxsh
      if (auxshells(j)%atsh == a) then
         n = n + 1
         tmp(n) = auxshells(j)
      end if
   end do
end do
auxshells = tmp
deallocate(tmp)
end subroutine sort_aux_shells_by_atom

end subroutine read_aux_basis

