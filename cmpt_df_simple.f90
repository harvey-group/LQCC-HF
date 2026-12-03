subroutine cmpt_df_simple()
! ================================================================
! Reference density-fitting integrals via McMurchie-Davidson:
!    (P|Q)        two-index Coulomb metric over auxiliary functions
!    (mu nu|P)    three-index integrals, orbital pair x auxiliary function
! Both are obtained from the four-index primitive routine eri_prim by
! pairing each auxiliary function with a unit s function of exponent zero
! (the constant function 1), which leaves it unchanged:
!    (mu nu|P) = (mu nu|P s0)       (P|Q) = (P s0|Q s0)
! so no new integral formulae are needed. This is slow but mechanical,
! and is the reference against which the production routines are checked
! (DFCHECK mode): both the Coulomb metric (cmpt_df_metric) and the three-
! index integrals (df3_block, for the pairs in the screened list shprs).
!
! Orbital shells: S, P, D (no L shells in density-fitting mode).
! Auxiliary shells: S, P, D, F, G (module aux_basis_set).
! Spherical transformation: orbital d via matharmond, auxiliary l >= 2 via
! matharmon(:,:,l); p functions are x, y, z.
!
! The results, with the overlap matrix, are written to the unformatted
! stream file dfcheck_ref.bin (for tools/compare_df_pyscf.py):
!    nb, naux (4-byte integers), s1e(nb,nb), vpq(naux,naux), mnp(nb,nb,naux)
! (all real(dp), Fortran column order).
! ================================================================
use constants
use molprops
use shell_details
use aux_basis_set
use simple_ints_helpers, only: eri_prim
use boys, only: boys_n
use shell_pairs, only: shprs, nshellpairs
use df_integrals, only: df3_block
implicit none

integer  :: ish, jsh, ka, kb, ip, jp, kp, ic, jc, kc, is, js, ks
integer  :: li, lj, la, lb, nci, ncj, nca, ncb, nsi, nsj, nsa, nsb, ai, aj, aa, ab
integer  :: lmn_i(3,15), lmn_j(3,15), lmn_a(3,15), lmn_b(3,15), nmax
real(dp) :: zi, zj, za, zb, p, alph, Px(3), PQ(3), val, coef
real(dp) :: RA(3), RB(3), RC(3), boysfn(0:8)
real(dp) :: ci(15,9), cj(15,9), ca(15,9), cb(15,9)
real(dp) :: cart3(6,6,15), cart2(15,15)
real(dp), allocatable :: vpq(:,:), mnp(:,:,:), vecs(:,:), eig(:)
real(dp) :: err, maxerr_all
integer, allocatable :: lfun(:), lorb(:)
logical, allocatable :: covered(:,:)
real(dp), allocatable :: mnp_prod(:,:,:)
real(dp) :: e3(5,5,9), errmiss
integer :: abp, a1, a2, n1, n2, nc, lo1, lo2
character(len=1), parameter :: lclass(0:4) = (/ 's', 'p', 'd', 'f', 'g' /)
real(dp), parameter :: zero_exponent = 0._dp

do ish = 1, nsh
   if (shells(ish)%shtyp == SHTYP_L) stop "cmpt_df_simple: L shells not supported with density fitting"
end do

write(9,*)
write(9,*) "=== McMurchie-Davidson reference density-fitting integrals ==="
write(9,'(A,I0,A,I0)') " Orbital basis functions: ", nb, "   auxiliary functions: ", naux
flush(9)

allocate(vpq(naux,naux), mnp(nb,nb,naux))
vpq  = 0._dp
mnp = 0._dp

! ----------------------------------------------------------------
! (P|Q) = (P s0|Q s0), for auxiliary shells kb <= ka
! ----------------------------------------------------------------
do ka = 1, nauxsh
   la = auxshells(ka)%l ; RA = auxshells(ka)%xsh
   call cart_and_harmonics(la, .false., nca, nsa, lmn_a, ca)
   do kb = 1, ka
      lb = auxshells(kb)%l ; RC = auxshells(kb)%xsh
      call cart_and_harmonics(lb, .false., ncb, nsb, lmn_b, cb)
      cart2 = 0._dp
      do ip = 1, auxshells(ka)%nzet
         za = auxshells(ka)%zeta(ip)
         do kp = 1, auxshells(kb)%nzet
            zb = auxshells(kb)%zeta(kp)
            ! Bra (P s0): exponent za + 0, centre RA; ket (Q s0): zb, RC
            alph = za * zb / (za + zb)
            PQ   = RA - RC
            nmax = la + lb
            call boys_n(nmax, alph * sum(PQ**2), boysfn(0:nmax))
            coef = auxshells(ka)%djk(ip) * auxshells(kb)%djk(kp)
            do ic = 1, nca
               do kc = 1, ncb
                  val = eri_prim(lmn_a(1,ic), lmn_a(2,ic), lmn_a(3,ic), 0, 0, 0, &
                                 lmn_b(1,kc), lmn_b(2,kc), lmn_b(3,kc), 0, 0, 0, &
                                 za, RA, zero_exponent, RA, zb, RC, zero_exponent, RC, boysfn(0:nmax))
                  cart2(ic,kc) = cart2(ic,kc) + coef * val
               end do
            end do
         end do
      end do
      ! Spherical transformation of both indices, stored in both triangles
      do is = 1, nsa
         do ks = 1, nsb
            val = 0._dp
            do ic = 1, nca
               do kc = 1, ncb
                  val = val + ca(ic,is) * cb(kc,ks) * cart2(ic,kc)
               end do
            end do
            aa = auxshells(ka)%aofirst + is - 1
            ab = auxshells(kb)%aofirst + ks - 1
            vpq(aa,ab) = val
            vpq(ab,aa) = val
         end do
      end do
   end do
end do

! ----------------------------------------------------------------
! (mu nu|P) = (mu nu|P s0), for orbital shells jsh <= ish
! ----------------------------------------------------------------
do ish = 1, nsh
   li = ang_l(shells(ish)%shtyp) ; RA = shells(ish)%xsh
   call cart_and_harmonics(li, .true., nci, nsi, lmn_i, ci)
   do jsh = 1, ish
      lj = ang_l(shells(jsh)%shtyp) ; RB = shells(jsh)%xsh
      call cart_and_harmonics(lj, .true., ncj, nsj, lmn_j, cj)
      do ka = 1, nauxsh
         la = auxshells(ka)%l ; RC = auxshells(ka)%xsh
         call cart_and_harmonics(la, .false., nca, nsa, lmn_a, ca)
         cart3 = 0._dp
         do ip = 1, shells(ish)%nzet
            zi = shells(ish)%zeta(ip)
            do jp = 1, shells(jsh)%nzet
               zj = shells(jsh)%zeta(jp)
               p  = zi + zj
               Px = (zi * RA + zj * RB) / p
               do kp = 1, auxshells(ka)%nzet
                  za = auxshells(ka)%zeta(kp)
                  alph = p * za / (p + za)
                  PQ   = Px - RC
                  nmax = li + lj + la
                  call boys_n(nmax, alph * sum(PQ**2), boysfn(0:nmax))
                  coef = shells(ish)%djk(ip) * shells(jsh)%djk(jp) * auxshells(ka)%djk(kp)
                  do ic = 1, nci
                     do jc = 1, ncj
                        do kc = 1, nca
                           val = eri_prim(lmn_i(1,ic), lmn_i(2,ic), lmn_i(3,ic), &
                                          lmn_j(1,jc), lmn_j(2,jc), lmn_j(3,jc), &
                                          lmn_a(1,kc), lmn_a(2,kc), lmn_a(3,kc), 0, 0, 0, &
                                          zi, RA, zj, RB, za, RC, zero_exponent, RC, boysfn(0:nmax))
                           cart3(ic,jc,kc) = cart3(ic,jc,kc) + coef * val
                        end do
                     end do
                  end do
               end do
            end do
         end do
         ! Spherical transformation of all three indices
         do is = 1, nsi
            ai = shells(ish)%aosh + is - 1
            do js = 1, nsj
               aj = shells(jsh)%aosh + js - 1
               do ks = 1, nsa
                  aa = auxshells(ka)%aofirst + ks - 1
                  val = 0._dp
                  do ic = 1, nci
                     do jc = 1, ncj
                        do kc = 1, nca
                           val = val + ci(ic,is) * cj(jc,js) * ca(kc,ks) * cart3(ic,jc,kc)
                        end do
                     end do
                  end do
                  mnp(ai,aj,aa) = val
                  mnp(aj,ai,aa) = val
               end do
            end do
         end do
      end do
   end do
end do

! ----------------------------------------------------------------
! The metric must be positive definite: report its smallest eigenvalue
! ----------------------------------------------------------------
allocate(vecs(naux,naux), eig(naux))
call wrapper_dsyev(naux, vpq, eig, vecs)
write(9,'(A,ES12.4,A,ES12.4)') " (P|Q) eigenvalues: smallest", eig(1), "   largest", eig(naux)
write(9,'(A,ES12.4)') " max|(P|Q)|     ", maxval(abs(vpq))
write(9,'(A,ES12.4)') " max|(mu nu|P)| ", maxval(abs(mnp))
deallocate(vecs, eig)

! ----------------------------------------------------------------
! Production integrals against the reference, by class
! ----------------------------------------------------------------
allocate(lfun(naux))
do ka = 1, nauxsh
   lfun(auxshells(ka)%aofirst : auxshells(ka)%aofirst + 2*auxshells(ka)%l) = auxshells(ka)%l
end do
call cmpt_df_metric()
write(9,*)
write(9,*) "Production (P|Q) against the reference: max |error| by class"
maxerr_all = 0._dp
do la = 0, lmaxaux
   do lb = la, lmaxaux
      err = 0._dp
      do aa = 1, naux
         if (lfun(aa) /= la) cycle
         do ab = 1, naux
            if (lfun(ab) /= lb) cycle
            err = max(err, abs(vmetric(aa,ab) - vpq(aa,ab)))
         end do
      end do
      if (any(lfun == la) .and. any(lfun == lb)) &
         write(9,'(3A,ES10.2)') "  (", lclass(la), "|" // lclass(lb) // ")", err
      maxerr_all = max(maxerr_all, err)
   end do
end do
write(9,'(A,ES10.2,A)') "  all classes:", maxerr_all, merge("   PASS", "   FAIL", maxerr_all < 1.e-10_dp)

! Three-index integrals, for every orbital shell pair in the screened list
! (shprs) and every auxiliary shell
allocate(mnp_prod(nb,nb,naux), covered(nb,nb), lorb(nb))
mnp_prod = 0._dp
covered  = .false.
do abp = 1, nshellpairs
   n1 = 2*shprs(abp)%l1 + 1 ; a1 = shprs(abp)%aosh1
   n2 = 2*shprs(abp)%l2 + 1 ; a2 = shprs(abp)%aosh2
   do ka = 1, nauxsh
      nc = 2*auxshells(ka)%l + 1 ; aa = auxshells(ka)%aofirst
      call df3_block(abp, ka, e3(1:n1,1:n2,1:nc))
      do ks = 1, nc
         mnp_prod(a1:a1+n1-1, a2:a2+n2-1, aa+ks-1) = e3(1:n1,1:n2,ks)
         mnp_prod(a2:a2+n2-1, a1:a1+n1-1, aa+ks-1) = transpose(e3(1:n1,1:n2,ks))
      end do
   end do
   covered(a1:a1+n1-1, a2:a2+n2-1) = .true.
   covered(a2:a2+n2-1, a1:a1+n1-1) = .true.
end do
do ish = 1, nsh
   lorb(shells(ish)%aosh : shells(ish)%aosh + 2*ang_l(shells(ish)%shtyp)) = ang_l(shells(ish)%shtyp)
end do
write(9,*)
write(9,*) "Production (mu nu|P) against the reference: max |error| by class"
maxerr_all = 0._dp
do lo1 = 0, 2
   do lo2 = lo1, 2
      do la = 0, lmaxaux
         err = 0._dp
         do ai = 1, nb
            do aj = 1, nb
               if (.not. covered(ai,aj)) cycle
               if (min(lorb(ai),lorb(aj)) /= lo1 .or. max(lorb(ai),lorb(aj)) /= lo2) cycle
               do aa = 1, naux
                  if (lfun(aa) /= la) cycle
                  err = max(err, abs(mnp_prod(ai,aj,aa) - mnp(ai,aj,aa)))
               end do
            end do
         end do
         if (any(lorb == lo1) .and. any(lorb == lo2) .and. any(lfun == la)) &
            write(9,'(5A,ES10.2)') "  (", lclass(lo1), lclass(lo2), "|", lclass(la) // ")", err
         maxerr_all = max(maxerr_all, err)
      end do
   end do
end do
write(9,'(A,ES10.2,A)') "  all classes:", maxerr_all, merge("   PASS", "   FAIL", maxerr_all < 1.e-10_dp)
! Integrals of pairs left out by the shell-pair cutoff must be negligible
errmiss = 0._dp
do ai = 1, nb
   do aj = 1, nb
      if (.not. covered(ai,aj)) errmiss = max(errmiss, maxval(abs(mnp(ai,aj,:))))
   end do
end do
write(9,'(A,ES10.2)') "  largest |(mu nu|P)| of the pairs not in the shell-pair list:", errmiss
deallocate(lfun, lorb, covered, mnp_prod)

open(unit=21, file='dfcheck_ref.bin', access='stream', form='unformatted', status='replace')
write(21) nb, naux
write(21) s1e, vpq, mnp
close(21)
write(9,*) "Reference integrals written to dfcheck_ref.bin"
flush(9)
deallocate(vpq, mnp)

contains

pure integer function ang_l(shtyp)
integer, intent(in) :: shtyp
select case (shtyp)
case (SHTYP_S) ; ang_l = 0
case (SHTYP_P) ; ang_l = 1
case default   ; ang_l = 2
end select
end function ang_l

subroutine cart_and_harmonics(l, orbital, nc, ns, lmn, c)
! Cartesian exponents (in the order of indexps) and the Cartesian ->
! spherical coefficients c(nc,ns) of a shell of angular momentum l.
! Orbital d shells use matharmond (their own component order).
integer, intent(in)  :: l
logical, intent(in)  :: orbital
integer, intent(out) :: nc, ns, lmn(3,15)
real(dp), intent(out) :: c(15,9)
integer :: lx, ly
nc = 0
do lx = l, 0, -1
   do ly = l - lx, 0, -1
      nc = nc + 1
      lmn(:,nc) = (/ lx, ly, l - lx - ly /)
   end do
end do
ns = 2*l + 1
c = 0._dp
if (orbital .and. l == 2) then
   c(1:6,1:5) = matharmond
else
   c(1:nc,1:ns) = matharmon(1:nc,1:ns,l)
end if
end subroutine cart_and_harmonics

end subroutine cmpt_df_simple
