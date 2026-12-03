subroutine dipole_matrices(dipm)
! Dipole integral matrices dipm(mu,nu,i) = (mu|r_i|nu), i = x, y, z, about
! the origin of the input coordinates, over all orbital shell pairs (S, P,
! D shells), from dip_cart_block (module oe_integrals), transformed to
! spherical functions; both triangles filled.
use constants
use molprops
use shell_details
use oe_integrals
use df_integrals, only: df3_spherical
implicit none

real(dp), intent(out) :: dipm(nb,nb,3)

integer  :: s1, s2, la, lb, n1, n2, nca, ncb, a1, a2, n, i
real(dp) :: xa(3), xb(3)
real(dp) :: bp(maxoe), bpx(3,maxoe), bpa(3,maxoe), sk(maxoe), vk(maxoe), al(maxoe), be(maxoe)
real(dp), allocatable :: cart(:,:,:), sph(:,:,:)

do s1 = 1, nsh
   if (shells(s1)%shtyp == SHTYP_L) stop "Dipole integrals (dipole moment, FIELD): no L shells"
end do
do s1 = 1, nsh
   do s2 = 1, s1
      la = lof(s1) ; lb = lof(s2)
      n1 = 2*la + 1 ; n2 = 2*lb + 1
      nca = (la+1)*(la+2)/2 ; ncb = (lb+1)*(lb+2)/2
      a1 = shells(s1)%aosh ; a2 = shells(s2)%aosh
      xa = shells(s1)%xsh ; xb = shells(s2)%xsh
      call oe_pair_prims(s1, s2, xa, xb, n, bp, bpx, bpa, sk, vk, al, be)
      allocate(cart(nca,ncb,3), sph(n1,n2,1))
      call dip_cart_block(n, bp(1:n), bpa(:,1:n), sk(1:n), la, lb, xa - xb, xb, cart)
      do i = 1, 3
         call df3_spherical(la, lb, 0, cart(:,:,i:i), sph)
         dipm(a1:a1+n1-1, a2:a2+n2-1, i) = sph(:,:,1)
         dipm(a2:a2+n2-1, a1:a1+n1-1, i) = transpose(sph(:,:,1))
      end do
      deallocate(cart, sph)
   end do
end do

contains

integer function lof(s)
integer, intent(in) :: s
select case (shells(s)%shtyp)
case (SHTYP_P) ; lof = 1
case (SHTYP_D) ; lof = 2
case default   ; lof = 0
end select
end function lof

end subroutine dipole_matrices


subroutine density_dipole(pao, dip)
! Dipole moment (a.u., about the origin of the input coordinates) of the
! total AO density pao:  mu = sum_A Z_A R_A - sum_mu nu pao_mu nu (mu|r|nu)
use constants
use molprops
implicit none
real(dp), intent(in)  :: pao(nb,nb)
real(dp), intent(out) :: dip(3)
integer :: a, i
real(dp), allocatable :: dipm(:,:,:)

allocate(dipm(nb,nb,3))
call dipole_matrices(dipm)
dip = 0._dp
do a = 1, natom
   dip = dip + nuccharges(a) * atcoords(a,:)
end do
do i = 1, 3
   dip(i) = dip(i) - sum(pao * dipm(:,:,i))
end do
deallocate(dipm)

end subroutine density_dipole


subroutine scf_dipole()
! Dipole moment of the converged RHF wavefunction, about the origin of the
! input coordinates:
!    mu = sum_A Z_A R_A - sum_mu nu D_mu nu (mu|r|nu),   D = 2 C_occ C_occ^T
! (for a neutral molecule it does not depend on the origin). For RHF the
! SCF density is also the relaxed density.
use constants
use molprops
implicit none

real(dp), parameter :: au_to_debye = 2.541746473_dp     ! CODATA 2018
real(dp) :: dip(3)
real(dp), allocatable :: dmat(:,:)

allocate(dmat(nb,nb))
call dgemm('N', 'T', nb, nb, nocc, 2._dp, cij, nb, cij, nb, 0._dp, dmat, nb)
call density_dipole(dmat, dip)

write(9,*)
write(9,'(A,3F16.10)') " SCF dipole moment (a.u.):  ", dip
write(9,'(A,F16.10,A,F12.6,A)') " |mu| =", norm2(dip), " a.u. =", norm2(dip) * au_to_debye, " Debye"
deallocate(dmat)

end subroutine scf_dipole
