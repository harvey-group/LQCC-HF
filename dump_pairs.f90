subroutine dump_pairs(p, ntier, dtier, dtier_cycle, dtier_max)
! DUMPPAIRS Y: after a converged direct RHF run, write one line per pair of
! shells mu <= nu on DIFFERENT atoms to pairsfile (<output>.pairs), for plots
! of how screening quantities decay with distance:
!   R     distance between the shell centres (Angstrom)
!   Q     Schwarz factor Q_mu,nu = sqrt(max |(mu nu|mu nu)|) over the shell pair,
!         exactly as used in screening (also for pairs below the shell-pair
!         cut-off Q * Q_max >= INTTHRESH; 0 if PRIMTHRESH removed every
!         primitive pair), from qpair_all (cmpt2e_diag)
!   Dmax  max |D| in the shell block, converged density p
!   dD2, dD4, dD6
!         max |dD| in the block for the incremental densities dD = D - D_repr
!         kept by direct_hartreefock the first time max|dD| fell below 1e-2,
!         1e-4 and 1e-6 (the same snapshots as BENCHMARK, Table 5);
!         -1 if that level was never reached.
use constants ; use molprops ; use shell_details
implicit none

real(dp), intent(in) :: p(nb,nb)
integer,  intent(in) :: ntier
real(dp), intent(in) :: dtier(nb,nb,ntier)
integer,  intent(in) :: dtier_cycle(ntier)
real(dp), intent(in) :: dtier_max(ntier)

character(len=1), parameter :: shname(4) = (/ 's', 'p', 'd', 'L' /)
integer,  parameter :: iu = 31
real(dp), allocatable :: maxd(:), maxdd(:,:)
real(dp) :: r, ddval(3)
integer  :: sh1, sh2, ab, itier, npairs_all, nretained, nwritten, nzero

allocate(maxd(nsh*(nsh+1)/2), maxdd(nsh*(nsh+1)/2, ntier))
call evaluate_maxdm(p, maxd)
do itier = 1, ntier
   call evaluate_maxdm(dtier(:,:,itier), maxdd(:,itier))
end do

! Pair statistics over ALL shell pairs (same-atom ones included), to check
! against the shell-pair screening counts printed by cmpt2e_diag.
npairs_all = nsh*(nsh+1)/2
nretained  = count(qpair_all * qmax_pairs >= intthresh)

open(unit=iu, file=pairsfile, status='replace')
write(iu,'(A)') "# LQCC shell-pair dump: pairs of shells on different atoms, converged direct RHF density"
write(iu,'(A,ES11.4,A,ES10.3,A)') "# Q_max = ", qmax_pairs, "   tau (INTTHRESH) = ", intthresh, &
                                  "   shell-pair cut-off: Q*Q_max >= tau"
write(iu,'(A,I10,A,I10,A)') "# all shell pairs (same-atom included):", npairs_all, " total,", &
                            nretained, " retained by the cut-off"
do itier = 1, ntier
   if (dtier_cycle(itier) > 0) then
      write(iu,'(A,I1,A,I4,A,ES10.3)') "# dD", 2*itier, ": SCF cycle", dtier_cycle(itier), &
                                       ", max|dD| =", dtier_max(itier)
   else
      write(iu,'(A,I1,A)') "# dD", 2*itier, ": level never reached (column set to -1)"
   end if
end do
write(iu,'(A)') "# ish   jsh  iat  jat li lj   R(Angstrom)   Q(Eh^1/2)        Dmax         dD2         dD4         dD6"

nwritten = 0
nzero    = 0
do sh1 = 1, nsh
   do sh2 = sh1, nsh
      if (shells(sh1)%atsh == shells(sh2)%atsh) cycle      ! same-atom pairs are left out
      ab = ind2(sh1, sh2)
      r  = sqrt(sum((shells(sh1)%xsh - shells(sh2)%xsh)**2)) * bohrtoang
      do itier = 1, ntier
         if (dtier_cycle(itier) > 0) then
            ddval(itier) = maxdd(ab, itier)
         else
            ddval(itier) = -1._dp
         end if
      end do
      write(iu,'(2I6,2I5,2(2X,A1),F12.6,5ES12.4)') sh1, sh2, shells(sh1)%atsh, shells(sh2)%atsh, &
            shname(shells(sh1)%shtyp), shname(shells(sh2)%shtyp), r, qpair_all(ab), maxd(ab), ddval
      nwritten = nwritten + 1
      if (qpair_all(ab) == 0._dp) nzero = nzero + 1
   end do
end do
close(iu)

write(9,'(A,I10,A,A)') " DUMPPAIRS: ", nwritten, " pairs of shells on different atoms written to ", trim(pairsfile)
write(9,'(A,I10,A)')   " DUMPPAIRS: ", nzero, " of them have Q = 0 (all primitive pairs removed by PRIMTHRESH)"
write(9,'(A,I10,A,I10,A)') " DUMPPAIRS: all shell pairs ", npairs_all, ", retained by the cut-off ", nretained, &
                           " (compare 'Significant shell pairs after screening')"
deallocate(maxd, maxdd)

end subroutine dump_pairs
