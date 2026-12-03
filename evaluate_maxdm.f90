subroutine evaluate_maxdm(p, maxdm)
! For each shell pair (sh1,sh2), compute the maximum absolute value
! of the density matrix block spanning that pair's AO range.
! maxdm is indexed by ind2(sh1,sh2) -- the upper-triangular shell pair index --
! matching the access pattern in fock_build_non_diag.
! Array size: nsh*(nsh+1)/2, covering all shell pairs regardless of type.
use constants
use molprops
use shell_details
use shell_pairs
implicit none

real(dp), intent(in)  :: p(nb,nb)
real(dp), intent(out) :: maxdm(nsh*(nsh+1)/2)

integer :: sh1, sh2, ao1, ao2, rsize, csize, ab

do sh1 = 1, nsh
   ao1 = shells(sh1)%aosh
   select case (shells(sh1)%shtyp)
   case (SHTYP_S) ; rsize = 0
   case (SHTYP_P) ; rsize = 2
   case (SHTYP_D) ; rsize = 4
   case (SHTYP_L) ; rsize = 3
   end select

   do sh2 = sh1, nsh
      ao2 = shells(sh2)%aosh
      select case (shells(sh2)%shtyp)
      case (SHTYP_S) ; csize = 0
      case (SHTYP_P) ; csize = 2
      case (SHTYP_D) ; csize = 4
      case (SHTYP_L) ; csize = 3
      end select

      ab = ind2(sh1, sh2)
      maxdm(ab) = maxval(abs(p(ao1:ao1+rsize, ao2:ao2+csize)))
   end do
end do

end subroutine evaluate_maxdm
