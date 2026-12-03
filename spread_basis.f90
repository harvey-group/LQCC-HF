subroutine spread_basis()
! Spreads basis set data from the element-indexed atomic_basis_set arrays
! onto the atoms of the molecule, populating shells(:) and the type-index
! arrays s_shells, p_shells, d_shells, l_shells in shell_details.
!
! Shell type conventions (shtyp field):
!   SHTYP_S = 1  (s shell)
!   SHTYP_P = 2  (p shell)
!   SHTYP_D = 3  (d shell)
!   SHTYP_L = 4  (SP combined shell)
!
! All four shell types are supported simultaneously.
use constants
use molprops
use atomic_basis_set
use shell_details
implicit none

integer :: i, ii, j, k, atmap
logical :: found
integer :: ish, ishs, ishp, ishd, ishl, iao

! --- Count shells of each type across all atoms ---
nshs = 0 ;  npshs = 0
nshp = 0 ;  npshp = 0
nshd = 0 ;  npshd = 0
nshl = 0 ;  npshl = 0

do i = 1, natom
   found = .false.
   do j = 1, nbasats
      if (trim(basels(j)) == trim(atlabels(i))) then
         found  = .true.
         atmap  = j
         nshs   = nshs  + bas_n_s_sh(atmap)
         npshs  = npshs + bas_n_pr_s_sh(atmap)
         nshp   = nshp  + bas_n_p_sh(atmap)
         npshp  = npshp + bas_n_pr_p_sh(atmap)
         nshd   = nshd  + bas_n_d_sh(atmap)
         npshd  = npshd + bas_n_pr_d_sh(atmap)
         nshl   = nshl  + bas_n_l_sh(atmap)
         npshl  = npshl + bas_n_pr_l_sh(atmap)
         exit
      end if
   end do
   ! An element missing from the basis file is a fatal error: without this
   ! check the atom would silently get no basis functions (and the loop
   ! below would reuse the previous atom's entry, beyond the arrays sized here).
   if (.not. found) then
      write(*,'(A,A,A,I5,A)') " ERROR: element ", trim(atlabels(i)), " (atom", i, &
                              ") is not in the basis set file."
      write(9,'(A,A,A,I5,A)') " ERROR: element ", trim(atlabels(i)), " (atom", i, &
                              ") is not in the basis set file."
      stop
   end if
end do

nb   = nshs + 3*nshp + 5*nshd + 4*nshl   ! Total contracted BFs
npr  = npshs + 3*npshp + 5*npshd + 4*npshl ! Total primitive BFs
nb2  = nb * (nb + 1) / 2                  ! Unique BF pairs
nsh  = nshs + nshp + nshd + nshl          ! Total contracted shells
npsh = npshs + npshp + npshd + npshl      ! Total primitive shells

allocate(shells(nsh))
allocate(bsref(natom))
allocate(s_shells(nshs), p_shells(nshp), d_shells(nshd), l_shells(nshl))
allocate(nbfsat(natom))

ish  = 0   ! overall shell counter
ishs = 0   ! s shell counter
ishp = 0   ! p shell counter
ishd = 0   ! d shell counter
ishl = 0   ! l shell counter
iao  = 0   ! AO basis function counter

do i = 1, natom

   ! Map atom to its entry in the basis set list
   do j = 1, nbasats
      if (trim(basels(j)) == trim(atlabels(i))) then
         atmap   = j
         bsref(i) = j
         exit
      end if
   end do

   nbfsat(i) = bas_n_func(atmap)

   do j = 1, bas_n_sh(atmap)
      ish = ish + 1

      select case (bas_sh(atmap,j)%bas_sh_type)

      case ('s')
         iao  = iao + 1
         ishs = ishs + 1
         s_shells(ishs)        = ish
         shells(ish)%shtyp     = SHTYP_S
         shells(ish)%aosh      = iao
         shells(ish)%nzet      = bas_sh(atmap,j)%basnzet
         shells(ish)%atsh      = i
         shells(ish)%el_for_dmat = atmap
         shells(ish)%xsh       = atcoords(i,:)
         shells(ish)%zeta      = bas_sh(atmap,j)%baszeta
         shells(ish)%djk       = bas_sh(atmap,j)%basdjk
         shells(ish)%djko      = bas_sh(atmap,j)%basdjko

      case ('p')
         iao  = iao + 3
         ishp = ishp + 1
         p_shells(ishp)        = ish
         shells(ish)%shtyp     = SHTYP_P
         shells(ish)%aosh      = iao - 2
         shells(ish)%nzet      = bas_sh(atmap,j)%basnzet
         shells(ish)%atsh      = i
         shells(ish)%el_for_dmat = atmap
         shells(ish)%xsh       = atcoords(i,:)
         shells(ish)%zeta      = bas_sh(atmap,j)%baszeta
         shells(ish)%djk       = bas_sh(atmap,j)%basdjk
         shells(ish)%djko      = bas_sh(atmap,j)%basdjko

      case ('d')
         iao  = iao + 5
         ishd = ishd + 1
         d_shells(ishd)        = ish
         shells(ish)%shtyp     = SHTYP_D
         shells(ish)%aosh      = iao - 4
         shells(ish)%nzet      = bas_sh(atmap,j)%basnzet
         shells(ish)%atsh      = i
         shells(ish)%el_for_dmat = atmap
         shells(ish)%xsh       = atcoords(i,:)
         shells(ish)%zeta      = bas_sh(atmap,j)%baszeta
         shells(ish)%djk       = bas_sh(atmap,j)%basdjk
         shells(ish)%djko      = bas_sh(atmap,j)%basdjko

      case ('l')
         iao  = iao + 4
         ishl = ishl + 1
         l_shells(ishl)        = ish
         shells(ish)%shtyp     = SHTYP_L
         shells(ish)%aosh      = iao - 3
         shells(ish)%nzet      = bas_sh(atmap,j)%basnzet
         shells(ish)%atsh      = i
         shells(ish)%el_for_dmat = atmap
         shells(ish)%xsh       = atcoords(i,:)
         shells(ish)%zeta      = bas_sh(atmap,j)%baszeta
         shells(ish)%djk       = bas_sh(atmap,j)%basdjk
         shells(ish)%djko      = bas_sh(atmap,j)%basdjko
         shells(ish)%djkl      = bas_sh(atmap,j)%basdjkl
         shells(ish)%djklo     = bas_sh(atmap,j)%basdjklo

      end select
   end do
end do

! --- Summary output ---
write(9,*)
write(9,*) "Basis set overview:"
write(9,'(A,4I5)') "  Contracted shells  S / P / D / L: ", nshs, nshp, nshd, nshl
write(9,'(A,4I5)') "  Primitive shells   S / P / D / L: ", npshs, npshp, npshd, npshl
write(9,'(A,I6,A,I6,A,I6)') "  Total shells: ", nsh, "   Primitives: ", npr, &
                              "   Contracted BFs: ", nb

! --- Detailed shell printout at high print level ---
if (prtlevl > 2) then

   write(9,*) "Shell details (shell#, atom#, first BF#, atom label, coords):"

   write(9,*) "S shells:"
   do j = 1, nshs
      i = s_shells(j)
      k = shells(i)%nzet
      write(9,'(2I6,I7,X,A5,2X,3F12.6)') i, shells(i)%atsh, shells(i)%aosh, &
            atlabels(shells(i)%atsh), shells(i)%xsh
      write(9,'(10X,10F14.6)') shells(i)%zeta(1:k)
      write(9,'(10X,10F14.6)') shells(i)%djk(1:k)
   end do

   write(9,*) "P shells:"
   do j = 1, nshp
      i = p_shells(j)
      k = shells(i)%nzet
      write(9,'(2I6,I7,X,A5,2X,3F12.6)') i, shells(i)%atsh, shells(i)%aosh, &
            atlabels(shells(i)%atsh), shells(i)%xsh
      write(9,'(10X,10F14.6)') shells(i)%zeta(1:k)
      write(9,'(10X,10F14.6)') shells(i)%djk(1:k)
   end do

   write(9,*) "D shells:"
   do j = 1, nshd
      i = d_shells(j)
      k = shells(i)%nzet
      write(9,'(2I6,I7,X,A5,2X,3F12.6)') i, shells(i)%atsh, shells(i)%aosh, &
            atlabels(shells(i)%atsh), shells(i)%xsh
      write(9,'(10X,10F14.6)') shells(i)%zeta(1:k)
      write(9,'(10X,10F14.6)') shells(i)%djk(1:k)
   end do

   write(9,*) "L (SP combined) shells:"
   do j = 1, nshl
      i = l_shells(j)
      k = shells(i)%nzet
      write(9,'(2I6,I7,X,A5,2X,3F12.6)') i, shells(i)%atsh, shells(i)%aosh, &
            atlabels(shells(i)%atsh), shells(i)%xsh
      write(9,'(10X,10F14.6)') shells(i)%zeta(1:k)
      write(9,'(10X,10F14.6)') shells(i)%djk(1:k)
      write(9,'(10X,10F14.6)') shells(i)%djkl(1:k)
   end do

end if

end subroutine spread_basis
