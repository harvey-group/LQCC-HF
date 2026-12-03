subroutine df_deriv_check()
! ================================================================
! DFDERIVCHECK: checks the first-derivative density-fitting integrals of
! module df_integrals against finite differences of the integrals
! themselves, for every orbital shell pair (S, P, D shells), every
! auxiliary shell, and every centre and direction:
!
!  (mu nu|P)': df_cart_deriv (Cartesian, centres A and B; C from
!              translational invariance, -(dA + dB)) against central
!              differences of df_cart_block with the centre moved;
!  (P|Q)':     df2_deriv_block (spherical, centre of P; centre of Q is
!              minus that) against central differences of df2_block.
!
! Four-point central differences with step h = 5e-4 bohr:
!    f' = [f(-2h) - 8 f(-h) + 8 f(h) - f(2h)] / (12 h)   (error O(h^4)).
! The bra primitive pairs are built here from the shells, at the
! displaced centres, with the same formulas as precalcs_kabs but without
! primitive-pair screening (the analytic and the finite-difference
! integrals then use identical primitive lists).
!
! The finite-difference error sets the tolerance: the check passes if
! the largest deviation is below 1e-10 times the largest derivative. (For
! methanol def2-SVP + def2-universal-jkfit the deviation is ~5e-12 of the
! largest derivative and falls 16-fold when h is halved, as it should for
! a 4-point formula: it is the finite-difference error, not the analytic
! integrals.)
! This mode exercises the integral classes up to L_total = 9.
! ================================================================
use constants
use molprops
use shell_details
use aux_basis_set
use df_integrals
implicit none

real(dp), parameter :: h = 5.e-4_dp
real(dp), parameter :: steps(4) = (/ -2._dp, -1._dp, 1._dp, 2._dp /)
real(dp), parameter :: wts(4)   = (/ 1._dp, -8._dp, 8._dp, -1._dp /) / 12._dp

integer  :: s1, s2, k, k2, la, lb, lc, l2, nca, ncb, ncc, n, x, centre, st, ltmax
real(dp) :: xa(3), xb(3), xc(3), xd(3)
real(dp) :: err3, dmax3, err2, dmax2
real(dp) :: bp(maxbra), bpx(3,maxbra), bpa(3,maxbra), bk(maxbra), wa(maxbra), wb(maxbra)
real(dp), allocatable :: dcart(:,:,:,:,:), fd(:,:,:), c0(:,:,:), d2(:,:,:), v2(:,:), fd2(:,:)
character(len=4) :: pf

do s1 = 1, nsh
   if (shells(s1)%shtyp == SHTYP_L) stop "DFDERIVCHECK: L shells are not supported in density fitting"
end do

write(9,*)
write(9,'(A)') " DFDERIVCHECK: derivative DF integrals against finite differences (h = 5e-4, 4-point)"
flush(9)

! ---------------- three-centre (mu nu|P)' ----------------
err3 = 0._dp ; dmax3 = 0._dp ; ltmax = 0
do s1 = 1, nsh
   do s2 = 1, s1
      la = lshell(s1) ; lb = lshell(s2)
      nca = (la+1)*(la+2)/2 ; ncb = (lb+1)*(lb+2)/2
      xa = shells(s1)%xsh ; xb = shells(s2)%xsh
      do k = 1, nauxsh
         lc  = auxshells(k)%l
         ncc = (lc+1)*(lc+2)/2
         ltmax = max(ltmax, la + lb + lc + 1)
         allocate(dcart(nca,ncb,ncc,3,2), fd(nca,ncb,ncc), c0(nca,ncb,ncc))

         call make_bra(s1, s2, xa, xb, n)
         call df_cart_deriv(n, bp(1:n), bpx(:,1:n), bpa(:,1:n), bk(1:n), wa(1:n), wb(1:n), &
                            la, lb, xa - xb, k, dcart)

         do centre = 1, 3                       ! A, B, C
            do x = 1, 3
               fd = 0._dp
               do st = 1, 4
                  if (centre == 1) then
                     xd = xa ; xd(x) = xd(x) + steps(st) * h
                     call make_bra(s1, s2, xd, xb, n)
                     call df_cart_block(n, bp(1:n), bpx(:,1:n), bpa(:,1:n), bk(1:n), la, lb, xd - xb, k, c0)
                  else if (centre == 2) then
                     xd = xb ; xd(x) = xd(x) + steps(st) * h
                     call make_bra(s1, s2, xa, xd, n)
                     call df_cart_block(n, bp(1:n), bpx(:,1:n), bpa(:,1:n), bk(1:n), la, lb, xa - xd, k, c0)
                  else
                     xc = auxshells(k)%xsh
                     auxshells(k)%xsh(x) = xc(x) + steps(st) * h
                     call make_bra(s1, s2, xa, xb, n)
                     call df_cart_block(n, bp(1:n), bpx(:,1:n), bpa(:,1:n), bk(1:n), la, lb, xa - xb, k, c0)
                     auxshells(k)%xsh = xc
                  end if
                  fd = fd + wts(st) / h * c0
               end do
               if (centre <= 2) then
                  err3 = max(err3, maxval(abs(fd - dcart(:,:,:,x,centre))))
                  dmax3 = max(dmax3, maxval(abs(dcart(:,:,:,x,centre))))
               else
                  err3 = max(err3, maxval(abs(fd + dcart(:,:,:,x,1) + dcart(:,:,:,x,2))))
               end if
            end do
         end do
         deallocate(dcart, fd, c0)
      end do
   end do
end do
pf = "FAIL"
if (err3 <= 1.e-10_dp * dmax3) pf = "PASS"
write(9,'(A,I2,A,ES10.2,A,ES10.2,A,A)') " DFDERIVCHECK: (mu nu|P)' up to L_total ", ltmax, &
     ": max|analytic - finite difference| =", err3, "  (max|d| =", dmax3, ")  ", pf
flush(9)

! ---------------- two-centre (P|Q)' ----------------
err2 = 0._dp ; dmax2 = 0._dp ; ltmax = 0
do k = 1, nauxsh
   do k2 = 1, nauxsh
      lc = auxshells(k)%l ; l2 = auxshells(k2)%l
      ltmax = max(ltmax, lc + l2 + 1)
      allocate(d2(2*lc+1, 2*l2+1, 3), v2(2*lc+1, 2*l2+1), fd2(2*lc+1, 2*l2+1))
      call df2_deriv_block(k, k2, d2)
      xc = auxshells(k)%xsh
      do x = 1, 3
         fd2 = 0._dp
         do st = 1, 4
            auxshells(k)%xsh(x) = xc(x) + steps(st) * h
            call df2_block(k, k2, v2)
            auxshells(k)%xsh = xc
            fd2 = fd2 + wts(st) / h * v2
         end do
         ! moving P alone also moves Q when both are the same shell (k = k2):
         ! then (P|Q) does not change at all, and the analytic value for the
         ! derivative with respect to P's centre only cannot be compared
         if (k == k2) cycle
         err2 = max(err2, maxval(abs(fd2 - d2(:,:,x))))
         dmax2 = max(dmax2, maxval(abs(d2(:,:,x))))
      end do
      deallocate(d2, v2, fd2)
   end do
end do
pf = "FAIL"
if (err2 <= 1.e-10_dp * dmax2) pf = "PASS"
write(9,'(A,I2,A,ES10.2,A,ES10.2,A,A)') " DFDERIVCHECK: (P|Q)'      up to L_total ", ltmax, &
     ": max|analytic - finite difference| =", err2, "  (max|d| =", dmax2, ")  ", pf

contains

integer function lshell(s)
integer, intent(in) :: s
select case (shells(s)%shtyp)
case (SHTYP_P) ; lshell = 1
case (SHTYP_D) ; lshell = 2
case default   ; lshell = 0
end select
end function lshell

subroutine make_bra(sa, sb, ca, cb, nprs)
! Primitive pairs of shells sa (on centre ca) and sb (on cb), unscreened,
! into bp, bpx, bpa, bk, wa, wb (host association), as in precalcs_kabs.
integer,  intent(in)  :: sa, sb
real(dp), intent(in)  :: ca(3), cb(3)
integer,  intent(out) :: nprs
integer  :: za, zb
real(dp) :: alpha, beta, p
nprs = 0
do za = 1, shells(sa)%nzet
   do zb = 1, shells(sb)%nzet
      alpha = shells(sa)%zeta(za) ; beta = shells(sb)%zeta(zb) ; p = alpha + beta
      nprs = nprs + 1
      bp(nprs)    = p
      bpx(:,nprs) = (alpha * ca + beta * cb) / p
      bpa(:,nprs) = bpx(:,nprs) - ca
      bk(nprs)    = rt2pi54 * exp(-alpha * beta / p * sum((ca - cb)**2)) / p &
                    * shells(sa)%djk(za) * shells(sb)%djk(zb)
      wa(nprs)    = 2._dp * alpha
      wb(nprs)    = 2._dp * beta
   end do
end do
end subroutine make_bra

end subroutine df_deriv_check
