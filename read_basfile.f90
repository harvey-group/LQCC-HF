subroutine read_basfile(basfile)
! Reads a basis set file and populates the atomic_basis_set module.
! Supported shell types: S, P, D, L (SP combined).
! The file may optionally include pre-computed atomic density matrices
! for use in the superposition-of-atomic-densities initial guess
! (flagged by the second integer on the first line: 0=absent, 1=present).
!
! Contraction coefficients are renormalised on input by subroutine
! normalize, so that the stored djk values absorb the primitive
! normalisation factors (used by the integrals); the coefficients as read
! are kept too, in basdjko and basdjklo (used for output: Molden).
use constants
use molprops
use atomic_basis_set
implicit none

character(len=maxpath), intent(in) :: basfile

character(len=30) :: bla
integer :: i, j, k, lbas, nz, nbfsel, ii, jj, kk, dmat

open(unit=8, file=basfile, status='old')
read(8,*) bla, nbasats, dmat

bas_dmat_incl = (dmat /= 0)

if (nbasats > maxelbas) then
   write(*,*) "Basis file contains more elements than maxelbas:", nbasats, maxelbas
   stop
end if

allocate(basels(nbasats), bas_n_sh(nbasats), bas_n_func(nbasats))
allocate(bas_n_s_sh(nbasats),  bas_n_p_sh(nbasats))
allocate(bas_n_d_sh(nbasats),  bas_n_l_sh(nbasats))
allocate(bas_n_pr_s_sh(nbasats), bas_n_pr_p_sh(nbasats))
allocate(bas_n_pr_d_sh(nbasats), bas_n_pr_l_sh(nbasats))
allocate(bas_sh(maxfuncel, nbasats))

bas_n_sh     = 0
bas_n_s_sh   = 0 ;  bas_n_p_sh   = 0
bas_n_d_sh   = 0 ;  bas_n_l_sh   = 0
bas_n_pr_s_sh = 0 ; bas_n_pr_p_sh = 0
bas_n_pr_d_sh = 0 ; bas_n_pr_l_sh = 0
bas_n_func   = 0

do i = 1, nbasats
   read(8,*) bas_n_sh(i)
   read(8,*) basels(i)
   call to_lower(basels(i))

   do j = 1, bas_n_sh(i)
      read(8,*) bas_sh(i,j)%bas_sh_type, bas_sh(i,j)%basnzet
      call to_lower(bas_sh(i,j)%bas_sh_type)

      select case (trim(bas_sh(i,j)%bas_sh_type))

      case ('s')
         lbas = 0
         bas_n_s_sh(i)    = bas_n_s_sh(i)    + 1
         bas_n_pr_s_sh(i) = bas_n_pr_s_sh(i) + bas_sh(i,j)%basnzet
         bas_n_func(i)    = bas_n_func(i)     + 1

      case ('p')
         lbas = 1
         bas_n_p_sh(i)    = bas_n_p_sh(i)    + 1
         bas_n_pr_p_sh(i) = bas_n_pr_p_sh(i) + bas_sh(i,j)%basnzet
         bas_n_func(i)    = bas_n_func(i)     + 3

      case ('d')
         lbas = 2
         bas_n_d_sh(i)    = bas_n_d_sh(i)    + 1
         bas_n_pr_d_sh(i) = bas_n_pr_d_sh(i) + bas_sh(i,j)%basnzet
         bas_n_func(i)    = bas_n_func(i)     + 5

      case ('l')
         lbas = 12   ! SP combined shell
         bas_n_l_sh(i)    = bas_n_l_sh(i)    + 1
         bas_n_pr_l_sh(i) = bas_n_pr_l_sh(i) + bas_sh(i,j)%basnzet
         bas_n_func(i)    = bas_n_func(i)     + 4

      case default
         write(*,*) "Unrecognised shell type in basis file: ", &
                    trim(bas_sh(i,j)%bas_sh_type), " for element ", trim(basels(i))
         stop

      end select

      nz = bas_sh(i,j)%basnzet

      if (lbas == 12) then
         ! L shell: read s and p coefficients separately
         do k = 1, nz
            read(8,*) bas_sh(i,j)%baszeta(k), bas_sh(i,j)%basdjk(k), bas_sh(i,j)%basdjkl(k)
         end do
         bas_sh(i,j)%basdjko(1:nz)  = bas_sh(i,j)%basdjk(1:nz)    ! as read, for output
         bas_sh(i,j)%basdjklo(1:nz) = bas_sh(i,j)%basdjkl(1:nz)
         call normalize(nz, bas_sh(i,j)%baszeta(1:nz), 0, bas_sh(i,j)%basdjk(1:nz))
         call normalize(nz, bas_sh(i,j)%baszeta(1:nz), 1, bas_sh(i,j)%basdjkl(1:nz))
         ! Store p/s ratio: used in shell-pair construction
         bas_sh(i,j)%basdjkl(1:nz) = bas_sh(i,j)%basdjkl(1:nz) / bas_sh(i,j)%basdjk(1:nz)
      else
         do k = 1, nz
            read(8,*) bas_sh(i,j)%baszeta(k), bas_sh(i,j)%basdjk(k)
         end do
         bas_sh(i,j)%basdjko(1:nz) = bas_sh(i,j)%basdjk(1:nz)     ! as read, for output
         call normalize(nz, bas_sh(i,j)%baszeta(1:nz), lbas, bas_sh(i,j)%basdjk(1:nz))
      end if

   end do

   read(8,*) bla   ! consume the '****' separator

end do

if (.not. bas_dmat_incl) then
   close(8)
   return
end if

! --- Optional atomic density matrices for SAD initial guess ---
allocate(basdmat(maxfuncat, maxfuncat, nbasats))
read(8,*) bla   ! header line before density matrix block

do i = 1, nbasats
   nbfsel = bas_n_s_sh(i)    + 3 * bas_n_p_sh(i) &
          + 5 * bas_n_d_sh(i) + 4 * bas_n_l_sh(i)
   ! Density matrix is stored 7 values per line
   read(8,*) bla
   do ii = 1, nbfsel
      kk = 0
      do while (kk + 7 <= nbfsel)
         read(8,*) basdmat(ii, kk+1:kk+7, i)
         kk = kk + 7
      end do
      if (kk < nbfsel) read(8,*) basdmat(ii, kk+1:nbfsel, i)
   end do
   read(8,*) bla   ! trailing '****'
end do

close(8)

end subroutine read_basfile


subroutine normalize(n, zetas, l, coefs)
! Converts contraction coefficients from the normalised-primitive convention
! (as typically reported in basis set files) to the unnormalised-primitive
! convention used internally.
!
! Input:  coefs(k) = c_k such that CGF = sum_k c_k * NPGF_k
! Output: coefs(k) = d_k such that CGF = sum_k d_k * PGF_k
!
! where PGF_k = x^ax y^ay z^az exp(-zeta_k r^2), a = ax+ay+az = l.
!
! All Cartesian components of a shell share ONE normalisation constant:
!    N_l(zeta) = (2 zeta/pi)^(3/4) (4 zeta)^(l/2)
! which normalises the components whose exponents are all 0 or 1 (x, xy,
! xyz, ...). The components with higher powers (xx, xxy, ...) would need an
! extra factor 1/sqrt((2ax-1)!!(2ay-1)!!(2az-1)!!); it is absorbed into the
! harmonic coefficients matharmon (see buildharmon), so that the spherical
! functions come out normalised. The contracted function is renormalised
! with the same convention, using the self-overlap of such a component:
!    integral of [x^ax y^ay z^az]^2 exp(-p r^2) = pi^(3/2) / (p^(3/2) (2p)^l)
! The same formula serves every l (s, p, d here; f, g in an auxiliary basis).
use constants
implicit none

integer,  intent(in)    :: n, l
real(dp), intent(in)    :: zetas(n)
real(dp), intent(inout) :: coefs(n)

integer  :: i, j
real(dp) :: a, p, nfac
real(dp) :: gcoef(n)

! Multiply each coefficient by the normalisation constant of its primitive
do i = 1, n
   a = zetas(i)
   gcoef(i) = coefs(i) * (2._dp * a / PI)**0.75_dp * (4._dp * a)**(0.5_dp * l)
end do

! Compute the self-overlap of the contracted function and renormalise
! (ensures the contracted GF has unit norm)
nfac = 0._dp
do i = 1, n
   do j = 1, n
      p    = zetas(i) + zetas(j)
      nfac = nfac + PI32 / (sqrt(p**3) * (2._dp * p)**l) * gcoef(i) * gcoef(j)
   end do
end do

gcoef = gcoef / sqrt(nfac)
coefs = gcoef

end subroutine normalize
