subroutine symmetrise_atomic_density(nb_at, pa, pb, p_out)
! Post-SCF spherical averaging of a UHF atomic density.
!
! An open-shell atomic UHF solution (e.g. O, F) is not spherically
! symmetric, and which of the equivalent solutions the SCF finds depends on
! rounding. Its spherical average is unique. It is formed from P = Pa + Pb
! by treating the density in blocks between "subshells": sets of 2l+1
! functions with the same radial part (an S, P or D shell, or the S or P
! part of an L shell). For two subshells A and B:
!   - if lA = lB = l, the block is replaced by (trace of the block)/(2l+1)
!     times the unit matrix: the m components are averaged and decoupled;
!   - if lA /= lB, the block is zeroed (no s-p, s-d or p-d coupling).
! This includes A = B (e.g. 2p with itself) and A /= B (e.g. 2p with 3p).
! It relies on every subshell of a given l listing its m components in
! the same order, with the same normalisation.
!
! Uses shells(:) from shell_details for the per-shell AO index ranges.
! nb_at must equal nb from molprops (passed explicitly to avoid ambiguity).
!
use constants
use shell_details
implicit none

integer,  intent(in)  :: nb_at
real(dp), intent(in)  :: pa(nb_at, nb_at), pb(nb_at, nb_at)
real(dp), intent(out) :: p_out(nb_at, nb_at)

integer  :: ish, nsub, a, b, m, la, lb, ia, ib
integer  :: subl(2*nsh), subao(2*nsh)   ! per subshell: l and first AO index
real(dp) :: avg
real(dp) :: p(nb_at, nb_at)

p = pa + pb

! List the subshells
nsub = 0
do ish = 1, nsh
   select case (shells(ish)%shtyp)
   case (SHTYP_S)
      nsub = nsub + 1 ; subl(nsub) = 0 ; subao(nsub) = shells(ish)%aosh
   case (SHTYP_P)
      nsub = nsub + 1 ; subl(nsub) = 1 ; subao(nsub) = shells(ish)%aosh
   case (SHTYP_D)
      nsub = nsub + 1 ; subl(nsub) = 2 ; subao(nsub) = shells(ish)%aosh
   case (SHTYP_L)          ! S part at aosh, P part at aosh+1 .. aosh+3
      nsub = nsub + 1 ; subl(nsub) = 0 ; subao(nsub) = shells(ish)%aosh
      nsub = nsub + 1 ; subl(nsub) = 1 ; subao(nsub) = shells(ish)%aosh + 1
   end select
end do

! Average each block between two subshells
p_out = 0._dp
do a = 1, nsub
   la = subl(a) ; ia = subao(a)
   do b = 1, nsub
      lb = subl(b) ; ib = subao(b)
      if (la /= lb) cycle                       ! different l: block stays zero
      avg = 0._dp
      do m = 0, 2*la
         avg = avg + p(ia+m, ib+m)
      end do
      avg = avg / real(2*la+1, dp)
      do m = 0, 2*la
         p_out(ia+m, ib+m) = avg
      end do
   end do
end do

end subroutine symmetrise_atomic_density
