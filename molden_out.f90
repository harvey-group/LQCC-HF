! ============================================================
! Molden output of the RHF orbitals (MOLDEN Y, the default).
!
! The Molden format is read by most orbital viewers (Molden, Jmol, Avogadro,
! IboView, ...) and analysis tools. Sections written:
!    [Atoms] AU   symbol, number, Z, coordinates (bohr)
!    [GTO]        the basis, shell by shell for each atom
!    [5D]         spherical d functions
!    [MO]         energy, occupation (2 or 0) and coefficients of every MO
!
! Basis: Molden readers normalise the primitives and the contraction
! themselves, so the coefficients written are those of the basis set file
! (normalised-primitive convention), kept as read in djko and djklo (the djk
! used by the integrals include the normalisation; see normalize).
! A fused sp (L) shell is written as an s shell (djko) followed by a p shell
! (djklo); its AO order in LQCC is already s, x, y, z.
!
! MO coefficients: LQCC's spherical d functions are normalised and in the
! Molden [5D] order (z2, xz, yz, x2-y2, xy; see buildharmon), and p functions
! are x, y, z, so the coefficients are written as they are, with the AOs in
! the order of the [GTO] section.
!
! write_molden_basis writes everything up to [5D] (atoms and basis).
! ============================================================

subroutine write_molden(fname)
use constants ; use molprops
implicit none
character(len=*), intent(in) :: fname

integer  :: u, i, k
integer  :: aomap(nb)     ! aomap(k): LQCC AO index of the k-th AO in the file
real(dp) :: occ

open(newunit=u, file=fname, status='replace')
call write_molden_basis(u, aomap)
write(u,'(A)') '[MO]'
do i = 1, nb
   occ = 0._dp
   if (i <= nocc) occ = 2._dp
   write(u,'(A)') ' Sym= A'
   write(u,'(A,F20.10)') ' Ene= ', moen(i)
   write(u,'(A)') ' Spin= Alpha'
   write(u,'(A,F10.6)') ' Occup= ', occ
   do k = 1, nb
      write(u,'(I6,ES24.14)') k, cij(aomap(k), i)
   end do
end do
close(u)
write(9,'(A,A)') " Orbitals written in Molden format to ", trim(fname)

end subroutine write_molden


subroutine write_molden_basis(u, aomap)
! The sections [Molden Format], [Title], [Atoms], [GTO] and [5D] on the open
! unit u, and aomap(k): the LQCC AO index of the k-th AO in the file
use constants ; use molprops ; use shell_details
implicit none
integer, intent(in)  :: u
integer, intent(out) :: aomap(nb)

integer  :: iat, ish, nw
character(len=2) :: sym

write(u,'(A)') '[Molden Format]'
write(u,'(A)') '[Title]'
write(u,'(A)') trim(title)

write(u,'(A)') '[Atoms] AU'
do iat = 1, natom
   sym = atlabels(iat)
   if (sym(1:1) >= 'a' .and. sym(1:1) <= 'z') sym(1:1) = achar(iachar(sym(1:1)) - 32)
   write(u,'(A2,I6,I4,3F20.12)') sym, iat, atznumber(iat), atcoords(iat,:)
end do

write(u,'(A)') '[GTO]'
nw = 0
do iat = 1, natom
   write(u,'(I6,A)') iat, ' 0'
   do ish = 1, nsh
      if (shells(ish)%atsh /= iat) cycle
      select case (shells(ish)%shtyp)
      case (SHTYP_S)
         call write_shell('s', shells(ish)%djko)
         call add_aos(shells(ish)%aosh, 1)
      case (SHTYP_P)
         call write_shell('p', shells(ish)%djko)
         call add_aos(shells(ish)%aosh, 3)
      case (SHTYP_D)
         call write_shell('d', shells(ish)%djko)
         call add_aos(shells(ish)%aosh, 5)
      case (SHTYP_L)
         call write_shell('s', shells(ish)%djko)
         call write_shell('p', shells(ish)%djklo)
         call add_aos(shells(ish)%aosh, 4)
      end select
   end do
   write(u,'(A)') ''
end do
if (nw /= nb) stop "write_molden: AO count does not match nb"

write(u,'(A)') '[5D]'

contains

subroutine write_shell(lab, c)
! One shell of the [GTO] section: label, number of primitives, scale factor
! 1, then exponent and contraction coefficient c(k) of each primitive
character(len=1), intent(in) :: lab
real(dp),         intent(in) :: c(maxprim)
integer :: n, kp
n = shells(ish)%nzet
write(u,'(1X,A1,I4,A)') lab, n, ' 1.00'
do kp = 1, n
   write(u,'(2ES24.14)') shells(ish)%zeta(kp), c(kp)
end do
end subroutine write_shell

subroutine add_aos(first, n)
! The n AOs first .. first+n-1 come next in the file
integer, intent(in) :: first, n
integer :: m
do m = 0, n - 1
   nw = nw + 1
   if (nw <= nb) aomap(nw) = first + m
end do
end subroutine add_aos

end subroutine write_molden_basis
