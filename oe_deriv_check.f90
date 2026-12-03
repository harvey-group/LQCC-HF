subroutine oe_deriv_check()
! ================================================================
! OEDERIVCHECK: checks the general one-electron routines of module
! oe_integrals in two steps, for every orbital shell pair (S, P, D shells):
!
!  1. Values: S, T and V = sum_C -Z_C (a|1/|r-C||b), transformed to
!     spherical functions, against the production matrices s1e, t1e, v1e
!     (cmpt1e, hand-written per-class routines) to 1e-12.
!  2. Derivatives: oe_cart_deriv (centres A and B; for V also the charge
!     centre C, as -(dA + dB), for every nucleus separately) against
!     4-point central differences of the Cartesian blocks, step h = 2.5e-4:
!        f' = [f(-2h) - 8 f(-h) + 8 f(h) - f(2h)] / (12 h)
!     Passes if the deviation is below 2e-10 of the largest derivative.
!     (Methanol def2-SVP: the V' deviation falls 16-fold per halving of h,
!     i.e. it is finite-difference truncation; the T' deviation levels off
!     near 1.5e-9 (6e-11 relative): rounding noise of the kinetic integrals
!     of tight core functions, where beta^2 S and beta S nearly cancel,
!     amplified by 1/h. h = 2.5e-4 balances the two.)
! The primitive pairs are rebuilt at the displaced centres by
! oe_pair_prims (no screening, as the derivatives themselves).
! ================================================================
use constants
use molprops
use shell_details
use oe_integrals
use df_integrals, only: df3_spherical
implicit none

real(dp), parameter :: h = 2.5e-4_dp
real(dp), parameter :: steps(4) = (/ -2._dp, -1._dp, 1._dp, 2._dp /)
real(dp), parameter :: wts(4)   = (/ 1._dp, -8._dp, 8._dp, -1._dp /) / 12._dp
character(len=1), parameter :: opname(3) = (/ 'S', 'T', 'V' /)

integer  :: s1, s2, la, lb, nca, ncb, n, kind, nuc, nnuc, centre, x, st, a1, a2
real(dp) :: xa(3), xb(3), xc(3), xd(3), cx(3)
real(dp) :: errval(3), vmax(3), err(3), dmax(3)
real(dp) :: bp(maxoe), bpx(3,maxoe), bpa(3,maxoe), sk(maxoe), vk(maxoe), alpha(maxoe), beta(maxoe)
real(dp), allocatable :: cart(:,:), sph(:,:,:), vsum(:,:), dcart(:,:,:,:), fd(:,:), c0(:,:)
character(len=4) :: pf

do s1 = 1, nsh
   if (shells(s1)%shtyp == SHTYP_L) stop "OEDERIVCHECK: L shells are not supported"
end do

write(9,*)
write(9,'(A)') " OEDERIVCHECK: general one-electron routines (oe_integrals)"

! ---------------- 1. values against the production matrices ----------------
errval = 0._dp ; vmax = 0._dp
do s1 = 1, nsh
   do s2 = 1, nsh
      la = lshell(s1) ; lb = lshell(s2)
      nca = (la+1)*(la+2)/2 ; ncb = (lb+1)*(lb+2)/2
      a1 = shells(s1)%aosh ; a2 = shells(s2)%aosh
      xa = shells(s1)%xsh ; xb = shells(s2)%xsh
      allocate(cart(nca,ncb), vsum(nca,ncb), sph(2*la+1,2*lb+1,1))
      call oe_pair_prims(s1, s2, xa, xb, n, bp, bpx, bpa, sk, vk, alpha, beta)
      do kind = OE_S, OE_V
         if (kind == OE_V) then
            vsum = 0._dp
            do nuc = 1, natom
               call nuc_cart_block(n, bp(1:n), bpx(:,1:n), bpa(:,1:n), vk(1:n), la, lb, xa - xb, &
                                   atcoords(nuc,:), cart)
               vsum = vsum - nuccharges(nuc) * cart
            end do
            cart = vsum
         else
            call oe_cart_block(kind, n, bp(1:n), bpx(:,1:n), bpa(:,1:n), sk(1:n), beta(1:n), &
                               la, lb, xa - xb, xa, cart)
         end if
         call df3_spherical(la, lb, 0, reshape(cart, (/ nca, ncb, 1 /)), sph)
         select case (kind)
         case (OE_S) ; errval(1) = max(errval(1), maxval(abs(sph(:,:,1) - s1e(a1:a1+2*la, a2:a2+2*lb))))
         case (OE_T) ; errval(2) = max(errval(2), maxval(abs(sph(:,:,1) - t1e(a1:a1+2*la, a2:a2+2*lb))))
         case (OE_V) ; errval(3) = max(errval(3), maxval(abs(sph(:,:,1) - v1e(a1:a1+2*la, a2:a2+2*lb))))
         end select
         vmax(kind) = max(vmax(kind), maxval(abs(sph)))
      end do
      deallocate(cart, vsum, sph)
   end do
end do
do kind = OE_S, OE_V
   pf = "FAIL"
   if (errval(kind) <= 1.e-12_dp * max(1._dp, vmax(kind))) pf = "PASS"
   write(9,'(A,A,A,ES10.2,A,ES10.2,A,A)') " OEDERIVCHECK: ", opname(kind), &
        " general routine vs production: max dev =", errval(kind), "  (max =", vmax(kind), ")  ", pf
end do
flush(9)

! ---------------- 2. derivatives against finite differences ----------------
err = 0._dp ; dmax = 0._dp
do s1 = 1, nsh
   do s2 = 1, s1
      la = lshell(s1) ; lb = lshell(s2)
      nca = (la+1)*(la+2)/2 ; ncb = (lb+1)*(lb+2)/2
      xa = shells(s1)%xsh ; xb = shells(s2)%xsh
      allocate(dcart(nca,ncb,3,2), fd(nca,ncb), c0(nca,ncb))
      do kind = OE_S, OE_V
         nnuc = 1
         if (kind == OE_V) nnuc = natom
         do nuc = 1, nnuc
            cx = atcoords(nuc,:)
            call oe_pair_prims(s1, s2, xa, xb, n, bp, bpx, bpa, sk, vk, alpha, beta)
            call oe_cart_deriv(kind, n, bp(1:n), bpx(:,1:n), bpa(:,1:n), pref(kind), alpha(1:n), &
                               beta(1:n), la, lb, xa - xb, cx, dcart)
            do centre = 1, merge(3, 2, kind == OE_V)        ! A, B (and C for V)
               do x = 1, 3
                  fd = 0._dp
                  do st = 1, 4
                     xd = 0._dp ; xd(x) = steps(st) * h
                     select case (centre)
                     case (1)
                        call oe_pair_prims(s1, s2, xa + xd, xb, n, bp, bpx, bpa, sk, vk, alpha, beta)
                        call oe_cart_block(kind, n, bp(1:n), bpx(:,1:n), bpa(:,1:n), pref(kind), beta(1:n), &
                                           la, lb, xa + xd - xb, cx, c0)
                     case (2)
                        call oe_pair_prims(s1, s2, xa, xb + xd, n, bp, bpx, bpa, sk, vk, alpha, beta)
                        call oe_cart_block(kind, n, bp(1:n), bpx(:,1:n), bpa(:,1:n), pref(kind), beta(1:n), &
                                           la, lb, xa - xb - xd, cx, c0)
                     case (3)
                        call oe_pair_prims(s1, s2, xa, xb, n, bp, bpx, bpa, sk, vk, alpha, beta)
                        xc = cx + xd
                        call oe_cart_block(kind, n, bp(1:n), bpx(:,1:n), bpa(:,1:n), pref(kind), beta(1:n), &
                                           la, lb, xa - xb, xc, c0)
                     end select
                     fd = fd + wts(st) / h * c0
                  end do
                  if (centre <= 2) then
                     err(kind)  = max(err(kind), maxval(abs(fd - dcart(:,:,x,centre))))
                     dmax(kind) = max(dmax(kind), maxval(abs(dcart(:,:,x,centre))))
                  else
                     err(kind)  = max(err(kind), maxval(abs(fd + dcart(:,:,x,1) + dcart(:,:,x,2))))
                  end if
               end do
            end do
         end do
      end do
      deallocate(dcart, fd, c0)
   end do
end do
do kind = OE_S, OE_V
   pf = "FAIL"
   if (err(kind) <= 2.e-10_dp * dmax(kind)) pf = "PASS"
   write(9,'(A,A,A,ES10.2,A,ES10.2,A,A)') " OEDERIVCHECK: ", opname(kind), &
        "' analytic vs finite difference: max dev =", err(kind), "  (max|d| =", dmax(kind), ")  ", pf
end do

contains

integer function lshell(s)
integer, intent(in) :: s
select case (shells(s)%shtyp)
case (SHTYP_P) ; lshell = 1
case (SHTYP_D) ; lshell = 2
case default   ; lshell = 0
end select
end function lshell

function pref(k) result(pk)
! Primitive prefactors of the current pair for operator k (sk or vk)
integer, intent(in) :: k
real(dp) :: pk(n)
if (k == OE_V) then
   pk = vk(1:n)
else
   pk = sk(1:n)
end if
end function pref

end subroutine oe_deriv_check
