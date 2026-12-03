subroutine nuclear_repulsion()
! Computes the classical nuclear repulsion energy and writes it to
! the output file together with basic electron count information.
use constants
use molprops
implicit none

integer  :: i, j
real(dp) :: rnm(3), r

unuc = 0._dp
do i = 1, natom
   do j = i+1, natom
      rnm  = atcoords(i,:) - atcoords(j,:)
      r    = sqrt(sum(rnm*rnm))
      unuc = unuc + nuccharges(i) * nuccharges(j) / r
   end do
end do

write(9,'(A,F18.9)') "Nuclear repulsion energy (Eh): ", unuc

if (uhf) then
   write(9,'(A,2I6)') "Alpha / beta occupied orbitals: ", nocca, noccb
else
   write(9,'(A,2I6)') "Occupied orbitals / electrons:  ", nocc, 2*nocc
end if

end subroutine nuclear_repulsion
