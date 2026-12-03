subroutine precalcs_kabs()
! Builds the unified shell-pair arrays shprs_tmp and pprs_tmp.
! Loops over all shell pairs in shell-index order, computes
! primitive pair properties, and applies the primitive-pair
! threshold. No Schwartz screening is done here.
! The Schwartz computation, shell-pair screening, and
! Schwartz-sorted final arrays are built in cmpt2e_diag().
use constants
use molprops
use shell_details
use shell_pairs
use boys
implicit none

integer  :: sh1, sh2, npair, nzz, nsigzz, za, zb
integer  :: ii, jj, iii, t
real(dp) :: pab, pm1, hpm1, q, rab2, kab, fac, expfac, ddab
real(dp) :: rab(3)

! --- Initialise index tables and Boys function ---
call buildindices()
call buildharmon()
call boys_init()

! --- Size estimates for temporary arrays ---
! Upper bound on contracted pairs: nsh*(nsh+1)/2
! Upper bound on primitive pairs: sum over pairs of nprsh1*nprsh2
! We use generous upper bounds; actual counts are tracked by npair/nzz.
nshellpairs = nsh * (nsh + 1) / 2

! Estimate max primitive pairs (generous upper bound)
nprimpairs = 0
do ii = 1, nsh
   do jj = 1, ii
      nprimpairs = nprimpairs + shells(ii)%nzet * shells(jj)%nzet
   end do
end do

allocate(shprs_tmp(nshellpairs))
allocate(pprs_tmp(nprimpairs))

! Initialise per-type counters
npairs_by_type = 0

! --- Main loop: all shell pairs in shell-index order ---
npair = 0
nzz   = 0

do ii = 1, nsh
   do jj = 1, ii

      sh1 = ii
      sh2 = jj
      npair = npair + 1

      ! Determine type code from shell types
      t = pair_type_code(shells(sh1)%shtyp, shells(sh2)%shtyp)

      ! Enforce convention: for mixed-type pairs the lower angular
      ! momentum shell must be sh1.  pair_type_code uses
      ! min(shtyp) for the first slot, so if sh1 has the higher
      ! shtyp code, swap sh1 <-> sh2.  This must happen BEFORE
      ! any pair fields are populated so that aosh1/aosh2, rab,
      ! and all primitive-pair A/B assignments are consistent.
      if (shells(sh1)%shtyp > shells(sh2)%shtyp) then
         sh1 = jj
         sh2 = ii
      end if

      ! Populate contracted pair fields
      shprs_tmp(npair)%typ    = t
      shprs_tmp(npair)%sh1    = sh1
      shprs_tmp(npair)%sh2    = sh2
      shprs_tmp(npair)%l1     = shtyp_to_l(shells(sh1)%shtyp)
      shprs_tmp(npair)%l2     = shtyp_to_l(shells(sh2)%shtyp)
      shprs_tmp(npair)%totl   = shprs_tmp(npair)%l1 + shprs_tmp(npair)%l2
      shprs_tmp(npair)%aosh1  = shells(sh1)%aosh
      shprs_tmp(npair)%aosh2  = shells(sh2)%aosh
      shprs_tmp(npair)%nprsh1 = shells(sh1)%nzet
      shprs_tmp(npair)%nprsh2 = shells(sh2)%nzet
      shprs_tmp(npair)%rab    = shells(sh2)%xsh - shells(sh1)%xsh
      shprs_tmp(npair)%samesh = (sh1 == sh2)
      shprs_tmp(npair)%schw   = 0._dp   ! filled later in cmpt2e_diag

      rab2    = sum(shprs_tmp(npair)%rab**2)
      nsigzz  = 0
      shprs_tmp(npair)%zz1 = nzz + 1

      do za = 1, shells(sh1)%nzet
         do zb = 1, shells(sh2)%nzet
            pab    = shells(sh1)%zeta(za) + shells(sh2)%zeta(zb)
            q      = shells(sh1)%zeta(za) * shells(sh2)%zeta(zb) / pab
            ddab   = shells(sh1)%djk(za) * shells(sh2)%djk(zb)
            expfac = exp(-q * rab2)
            kab    = rt2pi54 * expfac / pab * ddab
            fac    = abs(kab) / sqrt(pab)
            if (fac < primpairthresh) cycle

            nsigzz = nsigzz + 1
            nzz    = nzz    + 1

            pprs_tmp(nzz)%parpair = npair
            pprs_tmp(nzz)%ax      = shells(sh1)%xsh
            pprs_tmp(nzz)%bx      = shells(sh2)%xsh
            pprs_tmp(nzz)%zet_a   = shells(sh1)%zeta(za)
            pprs_tmp(nzz)%zet_b   = shells(sh2)%zeta(zb)
            pprs_tmp(nzz)%pab     = pab
            pprs_tmp(nzz)%pm1     = 1._dp / pab
            pprs_tmp(nzz)%hpm1    = 0.5_dp / pab
            pprs_tmp(nzz)%qab     = q
            pprs_tmp(nzz)%ppx     = shells(sh1)%zeta(za) * shells(sh1)%xsh &
                                   + shells(sh2)%zeta(zb) * shells(sh2)%xsh
            pprs_tmp(nzz)%Px      = pprs_tmp(nzz)%ppx / pab
            pprs_tmp(nzz)%rap     = pprs_tmp(nzz)%Px - shells(sh1)%xsh
            pprs_tmp(nzz)%rbp     = pprs_tmp(nzz)%Px - shells(sh2)%xsh
            pprs_tmp(nzz)%qr2     = q * rab2
            pprs_tmp(nzz)%expfac  = expfac
            pprs_tmp(nzz)%kab     = kab
            pprs_tmp(nzz)%ddab    = ddab
            pprs_tmp(nzz)%djkla   = 0._dp
            pprs_tmp(nzz)%djklb   = 0._dp
            pprs_tmp(nzz)%djklab  = 0._dp

            ! L-shell extra factors
            if (shells(sh1)%shtyp == SHTYP_L) then
               pprs_tmp(nzz)%djkla  = shells(sh1)%djkl(za)
               pprs_tmp(nzz)%djklab = shells(sh1)%djkl(za)
            end if
            if (shells(sh2)%shtyp == SHTYP_L) then
               pprs_tmp(nzz)%djklb  = shells(sh2)%djkl(zb)
               pprs_tmp(nzz)%djklab = pprs_tmp(nzz)%djklab * shells(sh2)%djkl(zb)
            end if
            ! If only sh2 is L, djklab was initialised to 0 above, fix it:
            if ((shells(sh1)%shtyp /= SHTYP_L) .and. (shells(sh2)%shtyp == SHTYP_L)) then
               pprs_tmp(nzz)%djklab = shells(sh2)%djkl(zb)
            end if

         end do
      end do

      shprs_tmp(npair)%zzn = nzz
      shprs_tmp(npair)%nzz = nsigzz
      npairs_by_type(t) = npairs_by_type(t) + 1

   end do
end do

! Record actual counts
nshellpairs = npair
nprimpairs  = nzz

write(9,'(A,I8)') "Total contracted shell pairs:  ", nshellpairs
write(9,'(A,I8)') "Total significant prim pairs:  ", nprimpairs

contains

! Helper: map (shtyp_a, shtyp_b) to a type code TYP_SS..TYP_LL.
! Convention: lower angular momentum shell is always sh1 (shtyp_a <= shtyp_b).
! For L shells (SHTYP_L=4) the AM is 1 for ordering purposes (same as P),
! but the type code is distinct.
pure integer function pair_type_code(ta, tb)
implicit none
integer, intent(in) :: ta, tb
integer :: a, b
a = min(ta, tb)
b = max(ta, tb)
if      (a==SHTYP_S .and. b==SHTYP_S) then ; pair_type_code = TYP_SS
else if (a==SHTYP_S .and. b==SHTYP_P) then ; pair_type_code = TYP_SP
else if (a==SHTYP_S .and. b==SHTYP_D) then ; pair_type_code = TYP_SD
else if (a==SHTYP_S .and. b==SHTYP_L) then ; pair_type_code = TYP_SL
else if (a==SHTYP_P .and. b==SHTYP_P) then ; pair_type_code = TYP_PP
else if (a==SHTYP_P .and. b==SHTYP_D) then ; pair_type_code = TYP_PD
else if (a==SHTYP_P .and. b==SHTYP_L) then ; pair_type_code = TYP_PL
else if (a==SHTYP_D .and. b==SHTYP_D) then ; pair_type_code = TYP_DD
else if (a==SHTYP_D .and. b==SHTYP_L) then ; pair_type_code = TYP_DL
else                                         ; pair_type_code = TYP_LL
end if
end function pair_type_code


! Helper: return the angular momentum of a shell type.
! L shells contribute l=1 to the ket VRR ladder for pairing purposes.
pure integer function shtyp_to_l(shtyp)
implicit none
integer, intent(in) :: shtyp
select case (shtyp)
case (SHTYP_S) ; shtyp_to_l = 0
case (SHTYP_P) ; shtyp_to_l = 1
case (SHTYP_D) ; shtyp_to_l = 2
case (SHTYP_L) ; shtyp_to_l = 1   ! L = SP combined; totl uses the p part
case default   ; shtyp_to_l = 0
end select
end function shtyp_to_l

end subroutine precalcs_kabs
