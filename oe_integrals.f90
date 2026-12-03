! ============================================================
! Module oe_integrals
! One-electron integrals over contracted Cartesian Gaussians of any angular
! momentum, from ONE general routine per operator, and their first
! derivatives with respect to the centres (for gradients):
!    S_ab = (a|b)              overlap                     (ovl_cart_block)
!    T_ab = (a|-1/2 nabla^2|b) kinetic energy              (kin_cart_block)
!    V_ab = (a|1/|r-C||b)      attraction to a unit charge  (nuc_cart_block)
!                              at C (multiply by -Z_C and sum over nuclei
!                              for the nuclear-attraction matrix)
! The production energy code uses the hand-written per-class routines of
! one_electron_terms.f90 (S, P, D, L shells); these general routines are
! checked against them (OEDERIVCHECK) and are used for the derivatives,
! which need angular momentum one higher (f for orbital d shells).
!
! Recursions (Obara-Saika, in the Head-Gordon & Pople form, as in module
! df_integrals), for a primitive pair with exponents alpha, beta, p =
! alpha + beta, product centre P, and e on centre A:
!   overlap:     [e+1_i| = PA_i [e| + N_i(e)/(2p) [e-1_i|
!                [0| = (pi/p)^(3/2) exp(-alpha beta/p |AB|^2) d_a d_b
!   attraction:  [e+1_i|^m = PA_i [e|^m - PC_i [e|^(m+1)
!                            + N_i(e)/(2p) ([e-1_i|^m - [e-1_i|^(m+1))
!                [0|^m = 2 pi/p exp(-alpha beta/p |AB|^2) d_a d_b F_m(p |PC|^2)
! then, after contraction, the horizontal recursion
!                (a, b+1_i| = (a+1_i, b| + AB_i (a, b|,   AB = A - B.
! Kinetic energy from overlaps, with -1/2 nabla^2 acting on b:
!   T_ab = beta (2 l_b + 3) S_ab - 2 beta^2 sum_i S_(a,b+2_i)
!          - 1/2 sum_i N_i(b) (N_i(b) - 1) S_(a,b-2_i)
!
! Dipole integrals (dip_cart_block) from overlaps, with x - O_x = (x - B_x) + (B_x - O_x):
!   (a|r_i - O_i|b) = S_(a,b+1_i) + (B - O)_i S_ab
!
! Derivatives (oe_cart_deriv), exactly as for the density-fitting
! integrals: a primitive Gaussian on A has d/dA_i = 2 alpha [+1_i] - N_i [-1_i],
!   d/dA_i X_ab = X_(a+1_i,b) with prefactors x 2 alpha  -  N_i(a) X_(a-1_i,b)
! for X = S, T or V (likewise for B with 2 beta). For V the centre C of
! the charge also moves the integral; by translational invariance
!   d/dC V_ab = -(d/dA + d/dB) V_ab      (for S and T, d/dB = -d/dA).
! ============================================================

module oe_integrals
use constants
implicit none

integer, parameter :: OE_S = 1, OE_T = 2, OE_V = 3   ! operator codes
integer, parameter :: maxoe = 100                    ! primitive pairs per shell pair

contains

pure subroutine oe_pair_prims(sa, sb, ca, cb, n, bp, bpx, bpa, sk, vk, alpha, beta)
! Primitive pairs of orbital shells sa (placed at ca) and sb (at cb), with
! no screening: exponent sum bp, product centre bpx, P - A in bpa, overlap
! prefactor sk, attraction prefactor vk, and the two exponents.
use shell_details
implicit none
integer,  intent(in)  :: sa, sb
real(dp), intent(in)  :: ca(3), cb(3)
integer,  intent(out) :: n
real(dp), intent(out) :: bp(maxoe), bpx(3,maxoe), bpa(3,maxoe), sk(maxoe), vk(maxoe), &
                         alpha(maxoe), beta(maxoe)
integer  :: za, zb
real(dp) :: a, b, p, kab

n = 0
do za = 1, shells(sa)%nzet
   do zb = 1, shells(sb)%nzet
      a = shells(sa)%zeta(za) ; b = shells(sb)%zeta(zb) ; p = a + b
      kab = exp(-a * b / p * sum((ca - cb)**2)) * shells(sa)%djk(za) * shells(sb)%djk(zb)
      n = n + 1
      bp(n)    = p
      bpx(:,n) = (a * ca + b * cb) / p
      bpa(:,n) = bpx(:,n) - ca
      sk(n)    = pi32 / p**1.5_dp * kab
      vk(n)    = twopi / p * kab
      alpha(n) = a
      beta(n)  = b
   end do
end do

end subroutine oe_pair_prims


pure subroutine oe_hrr(la, lb, ab, cont, cart)
! Horizontal recursion (a, b+1_i| = (a+1_i, b| + AB_i (a, b| on contracted
! [e| (e = s .. la+lb, all components), giving the (a b) block.
use molprops
implicit none
integer,  intent(in)  :: la, lb
real(dp), intent(in)  :: ab(3), cont(lstartend(2,la+lb))
real(dp), intent(out) :: cart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2)

integer  :: lev, jb1, jb, jrec, ie, ib
real(dp) :: h(lstartend(2,la+lb), lstartend(2,lb))

h(:,1) = cont
do lev = 1, lb
   do jb1 = lstartend(1,lev), lstartend(2,lev)
      jrec = min1b(1,jb1)
      jb   = min1b(2,jb1)
      do ie = lstartend(1,la), lstartend(2,la+lb-lev)
         h(ie,jb1) = h(plus1(jrec,ie),jb) + ab(jrec) * h(ie,jb)
      end do
   end do
end do
do ib = 1, (lb+1)*(lb+2)/2
   cart(:,ib) = h(lstartend(1,la):lstartend(2,la), lstartend(1,lb)+ib-1)
end do

end subroutine oe_hrr


pure subroutine ovl_cart_block(n, bp, bpa, pk, la, lb, ab, cart)
! Contracted overlap block (a|b) with primitive prefactors pk.
use molprops
implicit none
integer,  intent(in)  :: n, la, lb
real(dp), intent(in)  :: bp(n), bpa(3,n), pk(n), ab(3)
real(dp), intent(out) :: cart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2)

integer  :: iprim, e, jp1, jrec, j, jm1, ne
real(dp) :: s(lstartend(2,la+lb)), cont(lstartend(2,la+lb))

ne = lstartend(2,la+lb)
cont = 0._dp
do iprim = 1, n
   s(1) = pk(iprim)
   do e = 1, la + lb
      do jp1 = lstartend(1,e), lstartend(2,e)
         jrec = min1b(1,jp1)
         j    = min1b(2,jp1)
         jm1  = minus1(jrec,j)
         s(jp1) = bpa(jrec,iprim) * s(j)
         if (jm1 /= 0) s(jp1) = s(jp1) + indexps(jrec,j) / (2._dp * bp(iprim)) * s(jm1)
      end do
   end do
   cont(1:ne) = cont(1:ne) + s(1:ne)
end do
call oe_hrr(la, lb, ab, cont, cart)

end subroutine ovl_cart_block


pure subroutine kin_cart_block(n, bp, bpa, pk, beta, la, lb, ab, cart)
! Contracted kinetic-energy block (a|-1/2 nabla^2|b), from three overlap
! blocks (module header): b unchanged, b raised by two, b lowered by two.
use molprops
implicit none
integer,  intent(in)  :: n, la, lb
real(dp), intent(in)  :: bp(n), bpa(3,n), pk(n), beta(n), ab(3)
real(dp), intent(out) :: cart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2)

integer  :: ib, i, g, nb_i, g2
real(dp) :: s0((la+1)*(la+2)/2, (lb+1)*(lb+2)/2)
real(dp) :: sup((la+1)*(la+2)/2, (lb+3)*(lb+4)/2)
real(dp) :: sdn((la+1)*(la+2)/2, max(1,(lb-1)*lb/2))

call ovl_cart_block(n, bp, bpa, pk * beta * real(2*lb+3,dp), la, lb, ab, s0)
call ovl_cart_block(n, bp, bpa, pk * beta**2, la, lb+2, ab, sup)
if (lb >= 2) call ovl_cart_block(n, bp, bpa, pk, la, lb-2, ab, sdn)

cart = s0
do ib = 1, (lb+1)*(lb+2)/2
   g = lstartend(1,lb) + ib - 1                    ! global index of b
   do i = 1, 3
      g2 = plus1(i, plus1(i,g))                    ! b + 2_i
      cart(:,ib) = cart(:,ib) - 2._dp * sup(:, g2 - lstartend(1,lb+2) + 1)
      nb_i = indexps(i,g)
      if (nb_i >= 2) then
         g2 = minus1(i, minus1(i,g))               ! b - 2_i
         cart(:,ib) = cart(:,ib) - 0.5_dp * real(nb_i*(nb_i-1),dp) * sdn(:, g2 - lstartend(1,lb-2) + 1)
      end if
   end do
end do

end subroutine kin_cart_block


pure subroutine dip_cart_block(n, bp, bpa, pk, la, lb, ab, bo, cart)
! Contracted dipole blocks (a|r_i - O_i|b), i = x, y, z, for an origin O,
! with bo = B - O (module header); pk as for the overlap.
use molprops
implicit none
integer,  intent(in)  :: n, la, lb
real(dp), intent(in)  :: bp(n), bpa(3,n), pk(n), ab(3), bo(3)
real(dp), intent(out) :: cart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2, 3)

integer  :: ib, i, g
real(dp) :: s0((la+1)*(la+2)/2, (lb+1)*(lb+2)/2), sup((la+1)*(la+2)/2, (lb+2)*(lb+3)/2)

call ovl_cart_block(n, bp, bpa, pk, la, lb, ab, s0)
call ovl_cart_block(n, bp, bpa, pk, la, lb+1, ab, sup)
do i = 1, 3
   do ib = 1, (lb+1)*(lb+2)/2
      g = lstartend(1,lb) + ib - 1
      cart(:,ib,i) = sup(:, plus1(i,g) - lstartend(1,lb+1) + 1) + bo(i) * s0(:,ib)
   end do
end do

end subroutine dip_cart_block


pure subroutine nuc_cart_block(n, bp, bpx, bpa, pk, la, lb, ab, cx, cart)
! Contracted block (a|1/|r-C||b) for a unit positive charge at cx, with
! primitive prefactors pk (2 pi/p exp(...) d_a d_b, see oe_pair_prims).
use molprops ; use boys
implicit none
integer,  intent(in)  :: n, la, lb
real(dp), intent(in)  :: bp(n), bpx(3,n), bpa(3,n), pk(n), ab(3), cx(3)
real(dp), intent(out) :: cart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2)

integer  :: iprim, e, jp1, jrec, j, jm1, m, ne, lt
real(dp) :: pc(3), bfac(0:labcdmax)
real(dp) :: v(lstartend(2,la+lb), 0:la+lb), cont(lstartend(2,la+lb))

lt = la + lb
ne = lstartend(2,lt)
cont = 0._dp
do iprim = 1, n
   pc = bpx(:,iprim) - cx
   call boys_n(lt, bp(iprim) * sum(pc**2), bfac(0:lt))
   v(1,0:lt) = pk(iprim) * bfac(0:lt)
   do e = 1, lt
      do jp1 = lstartend(1,e), lstartend(2,e)
         jrec = min1b(1,jp1)
         j    = min1b(2,jp1)
         jm1  = minus1(jrec,j)
         do m = 0, lt - e
            v(jp1,m) = bpa(jrec,iprim) * v(j,m) - pc(jrec) * v(j,m+1)
            if (jm1 /= 0) v(jp1,m) = v(jp1,m) + indexps(jrec,j) / (2._dp * bp(iprim)) &
                                     * (v(jm1,m) - v(jm1,m+1))
         end do
      end do
   end do
   cont(1:ne) = cont(1:ne) + v(1:ne,0)
end do
call oe_hrr(la, lb, ab, cont, cart)

end subroutine nuc_cart_block


pure subroutine oe_cart_block(kind, n, bp, bpx, bpa, pk, beta, la, lb, ab, cx, cart)
! One block of operator kind (OE_S, OE_T, OE_V); pk must be the matching
! prefactors (sk for S and T, vk for V); cx is only used for V.
implicit none
integer,  intent(in)  :: kind, n, la, lb
real(dp), intent(in)  :: bp(n), bpx(3,n), bpa(3,n), pk(n), beta(n), ab(3), cx(3)
real(dp), intent(out) :: cart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2)

select case (kind)
case (OE_S) ; call ovl_cart_block(n, bp, bpa, pk, la, lb, ab, cart)
case (OE_T) ; call kin_cart_block(n, bp, bpa, pk, beta, la, lb, ab, cart)
case (OE_V) ; call nuc_cart_block(n, bp, bpx, bpa, pk, la, lb, ab, cx, cart)
end select

end subroutine oe_cart_block


pure subroutine oe_cart_deriv(kind, n, bp, bpx, bpa, pk, alpha, beta, la, lb, ab, cx, dcart)
! First derivatives of the block of operator kind with respect to the
! centres A and B of the two shells:
!    dcart(ia,ib,i,1) = d/dA_i X_ab,   dcart(ia,ib,i,2) = d/dB_i X_ab
! (module header). For V, d/dC = -(dA + dB).
use molprops
implicit none
integer,  intent(in)  :: kind, n, la, lb
real(dp), intent(in)  :: bp(n), bpx(3,n), bpa(3,n), pk(n), alpha(n), beta(n), ab(3), cx(3)
real(dp), intent(out) :: dcart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2, 3, 2)

integer  :: nca, ncb, ia, ib, i, g, iup, idn, nexp
real(dp) :: upa((la+2)*(la+3)/2, (lb+1)*(lb+2)/2), dna(max(1,la*(la+1)/2), (lb+1)*(lb+2)/2)
real(dp) :: upb((la+1)*(la+2)/2, (lb+2)*(lb+3)/2), dnb((la+1)*(la+2)/2, max(1,lb*(lb+1)/2))

nca = (la+1)*(la+2)/2 ; ncb = (lb+1)*(lb+2)/2

call oe_cart_block(kind, n, bp, bpx, bpa, pk * 2._dp * alpha, beta, la+1, lb, ab, cx, upa)
if (la > 0) call oe_cart_block(kind, n, bp, bpx, bpa, pk, beta, la-1, lb, ab, cx, dna)
call oe_cart_block(kind, n, bp, bpx, bpa, pk * 2._dp * beta, beta, la, lb+1, ab, cx, upb)
if (lb > 0) call oe_cart_block(kind, n, bp, bpx, bpa, pk, beta, la, lb-1, ab, cx, dnb)

do i = 1, 3
   do ia = 1, nca                                   ! centre A
      g   = lstartend(1,la) + ia - 1
      iup = plus1(i,g) - lstartend(1,la+1) + 1
      dcart(ia,:,i,1) = upa(iup,:)
      nexp = indexps(i,g)
      if (nexp > 0) then
         idn = minus1(i,g) - lstartend(1,la-1) + 1
         dcart(ia,:,i,1) = dcart(ia,:,i,1) - real(nexp,dp) * dna(idn,:)
      end if
   end do
   do ib = 1, ncb                                   ! centre B
      g   = lstartend(1,lb) + ib - 1
      iup = plus1(i,g) - lstartend(1,lb+1) + 1
      dcart(:,ib,i,2) = upb(:,iup)
      nexp = indexps(i,g)
      if (nexp > 0) then
         idn = minus1(i,g) - lstartend(1,lb-1) + 1
         dcart(:,ib,i,2) = dcart(:,ib,i,2) - real(nexp,dp) * dnb(:,idn)
      end if
   end do
end do

end subroutine oe_cart_deriv

end module oe_integrals
