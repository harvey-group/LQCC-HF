program lqcc
use constants
use molprops
use timing_mod
implicit none

character(len=maxpath) :: arg(4), infile, basfile, outfile, auxfile
integer :: i, st

! Read command-line arguments: infile basfile outfile [auxfile]
! The fourth, optional, argument is the auxiliary basis of density-fitted
! RHF (JK fitting).
! File names may be up to maxpath (molprops) characters; a longer one
! stops the program (get_command_argument would truncate it silently).
do i = 1, 4
   call get_command_argument(i, arg(i), status=st)
   if (st == -1) then
      write(*,'(A,I0,A,I0,A)') "lqcc: argument ", i, " is longer than ", maxpath, " characters"
      stop
   end if
   if (i <= 3 .and. len_trim(arg(i)) == 0) then
      write(*,*) "Usage: lqcc <infile> <basfile> <outfile> [<auxbasfile>]"
      stop
   end if
end do

infile  = arg(1)
basfile = arg(2)
outfile = arg(3)
auxfile = arg(4)
open(unit=9, file=outfile)
! Molden file: the output file name with its extension replaced by .molden;
! the DUMPPAIRS (.pairs) and DUMPRPQ (.rpq) files likewise
i = index(outfile, '.', back=.true.)
if (i > index(outfile, '/', back=.true.) + 1) then
   moldenfile = outfile(1:i-1) // '.molden'
   pairsfile  = outfile(1:i-1) // '.pairs'
   rpqfile    = outfile(1:i-1) // '.rpq'
else
   moldenfile = trim(outfile) // '.molden'
   pairsfile  = trim(outfile) // '.pairs'
   rpqfile    = trim(outfile) // '.rpq'
end if

call time_checker(0, " ")

! --- Input and basis set setup ---
call read_infile(infile)
call nuclear_repulsion()
call read_basfile(basfile)
call time_checker(-1, "Preamble (input, basis set setup):")

! --- GENCONFIG mode: generate atomic densities for all elements, write new dat file ---
! spread_basis, buildindices, buildharmon are all called per-element inside
! run_genconfig, since nb changes with each element.
if (genconfig) then
   call run_genconfig(basfile)
   call time_checker(1, "Total wall time:")
   close(9)
   stop
end if

call spread_basis()
call time_checker(-1, "Basis set spread:")

if (len_trim(auxfile) > 0) then
   call read_aux_basis(auxfile)
   call time_checker(-1, "Auxiliary basis set:")
end if

! --- Shell pair precomputation ---
call precalcs_kabs()
call time_checker(-1, "Shell pair precomputation:")

! --- Main calculation branch ---
! One-electron integrals are computed from shprs_tmp (all primitive-pair-
! screened pairs, before Schwartz screening) so no shell pair is missed.
! This must happen before cmpt2e_diag deallocates shprs_tmp/pprs_tmp.
call cmpt1e()
call time_checker(-1, "One-electron integrals:")

if (gradient .and. .not. densityfit) stop "GRADIENT is implemented for density-fitted RHF only (DENSITYFIT Y)"

if (dfintcheck) then
   ! Density-fitting integral check: reference (P|Q) and (mu nu|P) from the
   ! McMurchie-Davidson routines, written out for comparison.
   if (len_trim(auxfile) == 0) stop "DFCHECK needs an auxiliary basis (4th argument)"
   call cmpt2e_diag()                 ! screened shell-pair list (shprs, pprs)
   call cmpt_df_simple()
   call time_checker(-1, "Reference density-fitting integrals:")
   call time_checker(1, "Total wall time:")
   close(9)
   stop
end if

if (oederivcheck) then
   ! General one-electron routines and their derivatives (no aux basis needed)
   call oe_deriv_check()
   call time_checker(-1, "One-electron derivative check:")
   call time_checker(1, "Total wall time:")
   close(9)
   stop
end if

if (dfderivcheck) then
   ! Derivative density-fitting integrals against finite differences
   if (len_trim(auxfile) == 0) stop "DFDERIVCHECK needs an auxiliary basis (4th argument)"
   call df_deriv_check()
   call time_checker(-1, "DF derivative-integral check:")
   call time_checker(1, "Total wall time:")
   close(9)
   stop
end if

if (integralcheck) then
   ! Integral checking mode: compare production integrals against
   ! brute-force McMurchie-Davidson reference implementation.
   call cmpt1e_simple()
   call time_checker(-1, "Reference 1e integrals + comparison:")

   call allocate_eri()
   call cmpt2e_diag()
   call cmpt2e()
   call time_checker(-1, "Production 2e integrals (in-core):")
   call cmpt2e_simple()
   call time_checker(-1, "Reference 2e integrals + comparison:")

   call time_checker(1, "Total wall time:")
   close(9)
   stop
end if

if (densityfit) then

   ! Density-fitted RHF: fitted three-index integrals in memory.
   if (len_trim(auxfile) == 0) stop "DENSITYFIT needs an auxiliary basis (4th argument)"
   if (uhf .or. directscf) stop "DENSITYFIT is for in-core RHF only"
   call cmpt2e_diag()                 ! screened shell-pair list (shprs, pprs)
   call time_checker(-1, "Shell pairs (diagonal integrals):")
   call df_chain()

else if (directscf) then

   ! Direct RHF only. UHF + direct is not supported.
   call cmpt2e_diag()
   call time_checker(-1, "Diagonal two-electron integrals:")
   call direct_hartreefock()
   call time_checker(-1, "Direct RHF:")
   if (molden) call write_molden(moldenfile)

else

   ! In-core path: RHF or UHF.
   if (integraltiming) then
      ! Timing only: the full in-core integral pass, with the integrals
      ! computed but not stored (for molecules whose store would not fit).
      write (9,'(A,F12.3,A)') " INTEGRALTIMING: the packed store would need", &
           8._dp * real(nb2,dp) * real(nb2+1,dp) / 2._dp / 1024._dp**3, " GiB (not allocated)"
      call cmpt2e_diag()
      call cmpt2e()
      call time_checker(-1, "Two-electron integrals (in-core, not stored):")
      call time_checker(1, "Total wall time:")
      close(9)
      stop
   end if
   call allocate_eri()
   call cmpt2e_diag()
   call cmpt2e()
   call time_checker(-1, "Two-electron integrals (in-core):")

   if (uhf) then
      call incore_uhartreefock()
      call time_checker(-1, "In-core UHF:")
   else
      call incore_hartreefock()
      call time_checker(-1, "In-core RHF:")
      if (molden) call write_molden(moldenfile)
   end if

end if

call time_checker(1, "Total wall time:")
close(9)

contains

subroutine df_chain()
! The density-fitted calculation: DF-RHF with the JK-fitting basis, its
! dipole moment and, with GRADIENT Y, the DF-RHF nuclear gradient.
call df_setup()
call incore_hartreefock()
call report_df_times()
call time_checker(-1, "Density-fitted RHF:")
if (molden) call write_molden(moldenfile)
call scf_dipole()

if (gradient) then
   ! DF-RHF nuclear gradient (overwrites bdf)
   call df_rhf_gradient()
   call time_checker(-1, "DF-RHF gradient:")
end if

end subroutine df_chain


subroutine report_df_times()
use aux_basis_set, only: tdf_j, tdf_k
write(9,'(A,F10.3,A,F10.3)') " DF Fock builds, total time (s): J", tdf_j, "   K", tdf_k
end subroutine report_df_times

end program lqcc
