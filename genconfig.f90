subroutine run_genconfig(basfile)
! Generates spherically-symmetric atomic density matrices for every element
! in the basis file, using in-core UHF + post-SCF shell-wise symmetrisation.
!
! For each element:
!   1. Set up a single-atom geometry in molprops
!   2. Determine ground-state multiplicity via aufbau_mult
!   3. Run the full integral + UHF pipeline
!   4. Symmetrise Pa + Pb shell-by-shell
!   5. Store the result in basdmat(:,:,el)
!
! After all elements are processed, writes a new combined basis+density file:
!   {stem}_w_dens.dat  (e.g. DEF2SVP.dat -> DEF2SVP_w_dens.dat)
! The basis section is copied verbatim; the density section is regenerated.
!
use constants
use molprops
use atomic_basis_set
use shell_details
implicit none

character(len=maxpath), intent(in) :: basfile

integer            :: iel, nel, mult_el, sz_el, zint
integer            :: i, j
real(dp)           :: zreal
real(dp), allocatable :: p_sym(:,:)
character(len=maxpath)  :: outfile
character(len=2)   :: elsym

call make_outname(basfile, outfile)

write(9,*)
write(9,'(A)')    "GENCONFIG: generating atomic density matrices."
write(9,'(2A)')   "  Output file: ", trim(outfile)
write(9,*)

! Ensure basdmat is allocated — it may not be if the basis file had dmat=0
if (.not. allocated(basdmat)) then
   allocate(basdmat(maxfuncat, maxfuncat, nbasats))
   basdmat = 0._dp
end if

do iel = 1, nbasats

   elsym  = trim(basels(iel))

   ! Derive atomic number from element symbol using the existing lookup table
   call getnuccharge(elsym, zreal, zint)
   nel = zint

   ! Get per-l electron counts for this atom
   call aufbau_config(nel, &
        atm_l_nocca(0), atm_l_noccb(0), &
        atm_l_nocca(1), atm_l_noccb(1), &
        atm_l_nocca(2), atm_l_noccb(2))

   ! Derive total nocca/noccb and multiplicity for molprops
   nocca    = atm_l_nocca(0) + atm_l_nocca(1) + atm_l_nocca(2)
   noccb    = atm_l_noccb(0) + atm_l_noccb(1) + atm_l_noccb(2)
   mult_el  = (nocca - noccb) + 1
   sz_el    = mult_el - 1

   write(9,'(A,A,A,I3,A,I3)') "  Element: ", trim(elsym), &
         "   Z=", nel, "   mult=", mult_el

   ! --- Set up single-atom geometry in molprops ---
   if (allocated(atlabels))   deallocate(atlabels)
   if (allocated(nuccharges)) deallocate(nuccharges)
   if (allocated(atznumber))  deallocate(atznumber)
   if (allocated(atcoords))   deallocate(atcoords)
   if (allocated(angcoords))  deallocate(angcoords)

   natom = 1
   allocate(atlabels(1), nuccharges(1), atznumber(1), atcoords(1,3), angcoords(1,3))
   atlabels(1)    = elsym
   atznumber(1)   = nel
   nuccharges(1)  = zreal
   atcoords(1,:)  = 0._dp
   angcoords(1,:) = 0._dp

   ! Set spin/occupation in molprops
   uhf    = .true.
   mult   = mult_el
   sz     = sz_el
   charge = 0
   unuc   = 0._dp

   ! --- Build basis and shell structure for this single-atom system ---
   ! nb is set by spread_basis. buildindices and buildharmon are called
   ! internally by precalcs_kabs, so we do not call them explicitly here.
   call spread_basis()
   write(9,'(A,I3)') "    nb=", nb

   ! Set up l-block index ranges in molprops for symmetry projection
   call setup_atom_lblock_ranges()

   ! --- Compute integrals ---
   call precalcs_kabs()
   call cmpt1e()
   call allocate_eri()
   call cmpt2e_diag()
   call cmpt2e()

   ! --- Run atomic UHF with symmetry-blocked guess and projection ---
   call incore_uhartreefock_atom()

   ! --- Rebuild density from MO coefficients and symmetrise ---
   ! Use nb from molprops (set by spread_basis) as the authoritative size.
   allocate(p_sym(nb, nb))
   call rebuild_uhf_density(p_sym)

   ! Store symmetrised density for this element
   basdmat(1:nb, 1:nb, iel) = p_sym

   deallocate(p_sym)

   ! --- Clean up for next element ---
   call cleanup_for_next_element()

end do

call write_combined_datfile(basfile, outfile)

write(9,*)
write(9,'(A)') "GENCONFIG complete."

end subroutine run_genconfig


subroutine aufbau_config(nel, ns_a, ns_b, np_a, np_b, nd_a, nd_b)
! Returns ground-state electron counts per angular-momentum block per spin
! for neutral atom Z=nel, using aufbau + Hund's rule.
! Covers H (Z=1) through Kr (Z=36).
! Anomalous configurations: Cr (Z=24) 3d5 4s1, Cu (Z=29) 3d10 4s1.
!
! Convention: alpha always >= beta within each l-block.
implicit none
integer, intent(in)  :: nel
integer, intent(out) :: ns_a, ns_b, np_a, np_b, nd_a, nd_b

ns_a=0; ns_b=0; np_a=0; np_b=0; nd_a=0; nd_b=0

! ns_a/ns_b = number of occupied alpha/beta S-type MOs (one per s-shell occupied)
! np_a/np_b = number of occupied alpha/beta P-type MOs (electrons in p-block)
! nd_a/nd_b = number of occupied alpha/beta D-type MOs (electrons in d-block)
! These are used as the number of columns of cmata/cmatb to fill per block.
select case (nel)
!           ns_a ns_b  np_a np_b  nd_a nd_b
case(1);  ns_a=1; ns_b=0                              ! H:  1s1
case(2);  ns_a=1; ns_b=1                              ! He: 1s2
case(3);  ns_a=2; ns_b=1                              ! Li: 1s2 2s1  (2 occ s-MOs alpha, 1 beta)
case(4);  ns_a=2; ns_b=2                              ! Be: 1s2 2s2
case(5);  ns_a=2; ns_b=2; np_a=1; np_b=0             ! B:  2p1
case(6);  ns_a=2; ns_b=2; np_a=2; np_b=0             ! C:  2p2
case(7);  ns_a=2; ns_b=2; np_a=3; np_b=0             ! N:  2p3
case(8);  ns_a=2; ns_b=2; np_a=3; np_b=1             ! O:  2p4
case(9);  ns_a=2; ns_b=2; np_a=3; np_b=2             ! F:  2p5
case(10); ns_a=2; ns_b=2; np_a=3; np_b=3             ! Ne: 2p6
case(11); ns_a=3; ns_b=2; np_a=3; np_b=3             ! Na: 3s1
case(12); ns_a=3; ns_b=3; np_a=3; np_b=3             ! Mg: 3s2
case(13); ns_a=3; ns_b=3; np_a=4; np_b=3             ! Al: 3p1
case(14); ns_a=3; ns_b=3; np_a=5; np_b=3             ! Si: 3p2
case(15); ns_a=3; ns_b=3; np_a=6; np_b=3             ! P:  3p3
case(16); ns_a=3; ns_b=3; np_a=6; np_b=4             ! S:  3p4
case(17); ns_a=3; ns_b=3; np_a=6; np_b=5             ! Cl: 3p5
case(18); ns_a=3; ns_b=3; np_a=6; np_b=6             ! Ar: 3p6
case(19); ns_a=4; ns_b=3; np_a=6; np_b=6             ! K:  4s1
case(20); ns_a=4; ns_b=4; np_a=6; np_b=6             ! Ca: 4s2
case(21); ns_a=4; ns_b=4; np_a=6; np_b=6; nd_a=1     ! Sc: 3d1
case(22); ns_a=4; ns_b=4; np_a=6; np_b=6; nd_a=2     ! Ti: 3d2
case(23); ns_a=4; ns_b=4; np_a=6; np_b=6; nd_a=3     ! V:  3d3
case(24); ns_a=4; ns_b=3; np_a=6; np_b=6; nd_a=5     ! Cr: 3d5 4s1 (anomalous)
case(25); ns_a=4; ns_b=4; np_a=6; np_b=6; nd_a=5     ! Mn: 3d5
case(26); ns_a=4; ns_b=4; np_a=6; np_b=6; nd_a=5; nd_b=1 ! Fe: 3d6
case(27); ns_a=4; ns_b=4; np_a=6; np_b=6; nd_a=5; nd_b=2 ! Co: 3d7
case(28); ns_a=4; ns_b=4; np_a=6; np_b=6; nd_a=5; nd_b=3 ! Ni: 3d8
case(29); ns_a=4; ns_b=3; np_a=6; np_b=6; nd_a=5; nd_b=5 ! Cu: 3d10 4s1 (anomalous)
case(30); ns_a=4; ns_b=4; np_a=6; np_b=6; nd_a=5; nd_b=5 ! Zn: 3d10
case(31); ns_a=4; ns_b=4; np_a=7; np_b=6; nd_a=5; nd_b=5 ! Ga: 4p1
case(32); ns_a=4; ns_b=4; np_a=8; np_b=6; nd_a=5; nd_b=5 ! Ge: 4p2
case(33); ns_a=4; ns_b=4; np_a=9; np_b=6; nd_a=5; nd_b=5 ! As: 4p3
case(34); ns_a=4; ns_b=4; np_a=9; np_b=7; nd_a=5; nd_b=5 ! Se: 4p4
case(35); ns_a=4; ns_b=4; np_a=9; np_b=8; nd_a=5; nd_b=5 ! Br: 4p5
case(36); ns_a=4; ns_b=4; np_a=9; np_b=9; nd_a=5; nd_b=5 ! Kr: 4p6
case default
   write(*,'(A,I0)') "aufbau_config: Z out of range: ", nel
   stop
end select

end subroutine aufbau_config


subroutine setup_atom_lblock_ranges()
! Scans shells(:) for the single atom and builds explicit BF index lists
! for each l-type (S=0, P=1, D=2) in atm_l_idx, stored in molprops.
! L-shells contribute their S-part to l=0 and P-part to l=1 independently.
! This correctly handles non-contiguous index patterns from L-shells.
use constants
use molprops
use shell_details
implicit none

integer :: ish, l, f, aof, count(0:2)
integer, allocatable :: tmp(:,:)   ! tmp(0:2, nb) scratch for collecting indices

! First pass: count BFs per l-type
count = 0
do ish = 1, nsh
   select case (shells(ish)%shtyp)
   case (SHTYP_S) ;  count(0) = count(0) + 1
   case (SHTYP_P) ;  count(1) = count(1) + 3
   case (SHTYP_D) ;  count(2) = count(2) + 5
   case (SHTYP_L) ;  count(0) = count(0) + 1   ! S-part
                     count(1) = count(1) + 3   ! P-part
   end select
end do

atm_l_nbf = count

! Allocate index lists
do l = 0, 2
   if (allocated(atm_l_idx(l)%idx)) deallocate(atm_l_idx(l)%idx)
   if (count(l) > 0) allocate(atm_l_idx(l)%idx(count(l)))
end do

! Second pass: fill index lists
count = 0
do ish = 1, nsh
   aof = shells(ish)%aosh
   select case (shells(ish)%shtyp)
   case (SHTYP_S)
      count(0) = count(0) + 1
      atm_l_idx(0)%idx(count(0)) = aof
   case (SHTYP_P)
      do f = 0, 2
         count(1) = count(1) + 1
         atm_l_idx(1)%idx(count(1)) = aof + f
      end do
   case (SHTYP_D)
      do f = 0, 4
         count(2) = count(2) + 1
         atm_l_idx(2)%idx(count(2)) = aof + f
      end do
   case (SHTYP_L)
      ! S-part: function at aosh
      count(0) = count(0) + 1
      atm_l_idx(0)%idx(count(0)) = aof
      ! P-part: three functions at aosh+1..aosh+3
      do f = 1, 3
         count(1) = count(1) + 1
         atm_l_idx(1)%idx(count(1)) = aof + f
      end do
   end select
end do

if (prtlevl >= 2) then
   do l = 0, 2
      if (atm_l_nbf(l) > 0) then
         write(9,'(A,I1,A,10I4)') "  l=", l, " BF indices:", atm_l_idx(l)%idx
      end if
   end do
end if

end subroutine setup_atom_lblock_ranges


subroutine rebuild_uhf_density(p_sym)
! Reconstructs Pa and Pb from the alpha MOs stored in cij (set by
! incore_uhartreefock_atom), then calls symmetrise_atomic_density.
! Uses nb, nocca, noccb from molprops directly.
!
! For high-spin atoms the beta occupied MOs are identical in spatial form
! to the first noccb alpha MOs, so using cij(:,1:noccb) for Pb is exact.
use constants
use molprops
implicit none

real(dp), intent(out) :: p_sym(nb, nb)

real(dp) :: pa(nb, nb), pb(nb, nb)
integer  :: i, mu, nu

pa = 0._dp
pb = 0._dp
do i = 1, nocca
   do mu = 1, nb
      do nu = 1, nb
         pa(mu,nu) = pa(mu,nu) + cij(mu,i) * cij(nu,i)
      end do
   end do
end do
do i = 1, noccb
   do mu = 1, nb
      do nu = 1, nb
         pb(mu,nu) = pb(mu,nu) + cij(mu,i) * cij(nu,i)
      end do
   end do
end do

call symmetrise_atomic_density(nb, pa, pb, p_sym)

end subroutine rebuild_uhf_density


subroutine cleanup_for_next_element()
! Deallocates all per-element arrays so the next element starts clean.
! Mirrors dealloc_molec_stuff but preserves:
!   - atomic_basis_set arrays (basels, bas_n_func, basdmat, etc.) -- needed for all elements
!   - Boys function table (module boys, static)                    -- constant, built once
!   - molecular geometry arrays (atlabels etc.)                    -- reset at top of element loop
use molprops
use shell_details
use shell_pairs
implicit none

integer :: t

! One-electron integrals
if (allocated(s1e))       deallocate(s1e)
if (allocated(t1e))       deallocate(t1e)
if (allocated(v1e))       deallocate(v1e)

! In-core two-electron integral values
if (allocated(i2eaaaa))   deallocate(i2eaaaa)
if (allocated(i2eaabb))   deallocate(i2eaabb)
if (allocated(i2eabab))   deallocate(i2eabab)
if (allocated(i2eaabc))   deallocate(i2eaabc)
if (allocated(eri))       deallocate(eri)
if (allocated(i2eabcd_d)) deallocate(i2eabcd_d)

! In-core two-electron index arrays
if (allocated(aonaaaa))   deallocate(aonaaaa)
if (allocated(aonaabb))   deallocate(aonaabb)
if (allocated(aonabab))   deallocate(aonabab)
if (allocated(aonaabc))   deallocate(aonaabc)
if (allocated(aonabcd_d)) deallocate(aonabcd_d)

! MO data
if (allocated(cij))       deallocate(cij)
if (allocated(moen))      deallocate(moen)

! Composite pair index arrays (sized by nb -- must be rebuilt per element)
if (allocated(ioff))      deallocate(ioff)
if (allocated(ind2))      deallocate(ind2)
if (allocated(revind2))   deallocate(revind2)

! Shell details
if (allocated(shells))    deallocate(shells)
if (allocated(s_shells))  deallocate(s_shells)
if (allocated(p_shells))  deallocate(p_shells)
if (allocated(d_shells))  deallocate(d_shells)
if (allocated(l_shells))  deallocate(l_shells)
if (allocated(bsref))     deallocate(bsref)
if (allocated(nbfsat))    deallocate(nbfsat)

! Shell pairs
if (allocated(shprs))      deallocate(shprs)
if (allocated(pprs))       deallocate(pprs)
if (allocated(shprs_tmp))  deallocate(shprs_tmp)
if (allocated(pprs_tmp))   deallocate(pprs_tmp)
do t = 1, N_PAIR_TYPES
   if (allocated(pair_idx(t)%idx)) deallocate(pair_idx(t)%idx)
end do

end subroutine cleanup_for_next_element


subroutine write_combined_datfile(basfile, outfile)
! Copies the basis section of basfile verbatim (up to any existing
! "DENSITY MATRICES" line or EOF), then writes a fresh density section
! from basdmat in the same format as the input file:
!   element_symbol
!   <nb rows of nb values, 7 per line>
!   ****
! The first line ("ELEMENTS n flag") is rewritten with flag = 1, so that
! read_basfile reads the new density section even if basfile had none.
use constants
use molprops, only: maxpath
use atomic_basis_set
implicit none

character(len=maxpath), intent(in) :: basfile, outfile

integer            :: ios, iel, i, j, nb_el, col
character(len=120) :: line

open(unit=20, file=trim(basfile),  status='old',    iostat=ios)
if (ios /= 0) then
   write(*,*) "write_combined_datfile: cannot open ", trim(basfile) ; stop
end if
open(unit=21, file=trim(outfile), status='replace', iostat=ios)
if (ios /= 0) then
   write(*,*) "write_combined_datfile: cannot open ", trim(outfile) ; stop
end if

! First line: element count, and flag = 1 (density matrices present)
read(20, '(A)', iostat=ios) line
write(21, '(A,I0,A)') "ELEMENTS ", nbasats, "   1"

! Copy the rest of the basis section verbatim
do
   read(20, '(A)', iostat=ios) line
   if (ios /= 0) exit
   if (index(line, 'DENSITY MATRICES') > 0) exit
   write(21, '(A)') trim(line)
end do
close(20)

! Write density section
write(21, '(A)') "DENSITY MATRICES FOR NEUTRAL ATOMS"

do iel = 1, nbasats
   nb_el = bas_n_func(iel)

   write(21, '(A)') trim(basels(iel))

   do i = 1, nb_el
      col = 0
      do j = 1, nb_el
         col = col + 1
         write(21, '(F12.6)', advance='no') basdmat(i,j,iel)
         if (col == 7 .or. j == nb_el) then
            write(21, *)
            col = 0
         end if
      end do
   end do
   write(21, '(A)') "****"
end do

write(21, *)
close(21)

end subroutine write_combined_datfile


subroutine make_outname(basfile, outfile)
! DEF2SVP.dat -> DEF2SVP_w_dens.dat
! If no .dat suffix, appends _w_dens.dat directly.
use molprops, only: maxpath
implicit none
character(len=maxpath), intent(in)  :: basfile
character(len=maxpath), intent(out) :: outfile

integer :: dotpos, n

n = len_trim(basfile)
do dotpos = n, 1, -1
   if (basfile(dotpos:dotpos) == '.') exit
end do

if (dotpos > 1 .and. basfile(dotpos:n) == '.dat') then
   outfile = basfile(1:dotpos-1) // '_w_dens.dat'
else
   outfile = basfile(1:n) // '_w_dens.dat'
end if

end subroutine make_outname
