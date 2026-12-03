! ============================================================
! Module df_integrals
! Density-fitting integrals, from ONE general routine:
!    (mu nu|P)   orbital shell pair x auxiliary shell  (df3_block)
!    (P|Q)       auxiliary x auxiliary                 (df2_block)
!
! Both are (ab|c) integrals with c an auxiliary function paired with the
! unit s function of exponent zero (s0). For (P|Q) the bra "pair" is also
! an auxiliary function with s0: (P|Q) = (P s0|Q). The work is done by
! df_cart_block in two steps:
!
!  1. Vertical recursion (two-centre Obara-Saika, in the form of Head-Gordon
!     & Pople), inside the loop over primitives, building [e0|f]^(m) with e
!     on the bra centre A (e up to la+lb) and f on the auxiliary centre C:
!       [e+1_i|f]^m = PA_i [e|f]^m + WP_i [e|f]^(m+1)
!                     + N_i(e)/(2p) ([e-1_i|f]^m - rho/p [e-1_i|f]^(m+1))
!                     + N_i(f)/(2(p+q)) [e|f-1_i]^(m+1)
!       [e|f+1_i]^m = WQ_i [e|f]^(m+1)
!                     + N_i(f)/(2q) ([e|f-1_i]^m - rho/q [e|f-1_i]^(m+1))
!                     + N_i(e)/(2(p+q)) [e-1_i|f]^(m+1)
!     (the term QC_i [e|f]^m of the second relation vanishes: the partner
!     of c is s0, so the ket "product centre" Q is C itself);
!     first e is raised with f = s, then f is raised for all e.
!  2. Horizontal recursion (Head-Gordon & Pople), after contraction:
!       (a, b+1_i| = (a+1_i, b| + AB_i (a, b|
!     which moves angular momentum from A to B; not needed for (P|Q).
! Then all indices are transformed to spherical functions.
!
! Starting value, for bra primitive pair (p, P, K_ab) and auxiliary
! primitive (q, C, d):  [00|0]^(m) = K_ab K_c F_m(rho |PC|^2) / sqrt(p+q),
! with K_c = sqrt(2) pi^(5/4) d / q (the K_ab of a pair with s0) and
! rho = p q / (p+q).
!
! First derivatives with respect to the centres (df_cart_deriv, for
! gradients) need no new recursion. A primitive Cartesian Gaussian
! x_A^l exp(-alpha x_A^2), x_A = x - A_x, has
!    d/dA_x = 2 alpha [l+1] - l [l-1]
! (one unit of angular momentum up or down on the same centre), so
!    d/dA_i (a b|c) = (a+1_i b|c)_(2 alpha) - N_i(a) (a-1_i b|c)
! where the subscript 2 alpha means: contracted with the bra prefactors
! K_ab multiplied by 2 alpha. Both are ordinary df_cart_block calls, with
! la raised or lowered by one (likewise for B with 2 beta). The derivative
! with respect to the auxiliary centre C follows from translational
! invariance, d/dC = -(d/dA + d/dB). With orbital d and auxiliary g
! functions the raised integrals reach L_total = 9 (labcdmax), e.g. (fd|g).
! ============================================================

module df_integrals
use constants
implicit none

integer, parameter :: maxbra = 100       ! primitive pairs per bra (maxprim**2)

contains

pure subroutine df_cart_block(nbra, bp, bpx, bpa, bk, la, lb, ab, k, cart)
! Contracted Cartesian block (a b|c) for a bra given by its primitive pairs
! (nbra of them: exponent sum bp, centre bpx, P-A bpa, prefactor bk), bra
! angular momenta la (on A) and lb (on B), AB = A - B, and auxiliary shell k.
! cart(ia,ib,ic): Cartesian components of a, b, c in the order of indexps.
use molprops ; use boys ; use aux_basis_set
implicit none

integer,  intent(in)  :: nbra, la, lb, k
real(dp), intent(in)  :: bp(nbra), bpx(3,nbra), bpa(3,nbra), bk(nbra), ab(3)
real(dp), intent(out) :: cart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2, &
                              (auxshells(k)%l+1)*(auxshells(k)%l+2)/2)

integer  :: lc, lt, ne, nfc, ib, kz, e, f, m, jp1, j, jm1, jrec, ie, iem1, kp1, kk, km1, krec
integer  :: lev, jb1, jb, ibra
real(dp) :: q, pq, rho, pc(3), w(3), wp(3), wq(3), kc, bfac(0:labcdmax)
! Work arrays sized for this call: e = s .. la+lb, f = s .. lc, m = 0 .. lt.
! They are allocatable (always on the heap) rather than automatic arrays:
! with -fstack-arrays (implied by -Ofast) gfortran puts automatic arrays on
! the stack, and an OpenMP thread stack is only 512 kB by default on macOS,
! while the raised classes of the derivative integrals need ~300 kB here.
! (With -O3, automatic arrays are heap-allocated too, so this costs nothing.)
real(dp), allocatable :: v(:,:,:), cont(:,:), h(:,:,:)

lc = auxshells(k)%l
lt = la + lb + lc
ne = lstartend(2, la+lb)             ! all e = s .. la+lb
nfc = (lc+1)*(lc+2)/2                ! Cartesian components of c
allocate(v(ne, lstartend(2,lc), 0:lt), cont(ne, nfc), h(ne, lstartend(2,lb), nfc))
cont(1:ne, 1:nfc) = 0._dp

do ibra = 1, nbra
   do kz = 1, auxshells(k)%nzet
      q   = auxshells(k)%zeta(kz)
      pq  = bp(ibra) + q
      rho = bp(ibra) * q / pq
      pc  = bpx(:,ibra) - auxshells(k)%xsh
      w   = (bp(ibra) * bpx(:,ibra) + q * auxshells(k)%xsh) / pq
      wp  = w - bpx(:,ibra)
      wq  = w - auxshells(k)%xsh
      kc  = rt2pi54 * auxshells(k)%djk(kz) / q
      call boys_n(lt, rho * sum(pc**2), bfac(0:lt))
      v(1,1,0:lt) = bk(ibra) * kc * bfac(0:lt) / sqrt(pq)

      ! Step 1a: raise e (with f = s); [e|s]^m needed for m <= lt - l(e)
      do e = 1, la + lb
         do jp1 = lstartend(1,e), lstartend(2,e)
            jrec = min1b(1,jp1)
            j    = min1b(2,jp1)
            jm1  = minus1(jrec,j)
            do m = 0, lt - e
               v(jp1,1,m) = bpa(jrec,ibra) * v(j,1,m) + wp(jrec) * v(j,1,m+1)
               if (jm1 /= 0) v(jp1,1,m) = v(jp1,1,m) + indexps(jrec,j) / (2._dp * bp(ibra)) &
                                          * (v(jm1,1,m) - rho / bp(ibra) * v(jm1,1,m+1))
            end do
         end do
      end do

      ! Step 1b: raise f, for all e; at level f, m <= lc - f is needed
      do f = 1, lc
         do kp1 = lstartend(1,f), lstartend(2,f)
            krec = min1b(1,kp1)
            kk   = min1b(2,kp1)
            km1  = minus1(krec,kk)
            do ie = 1, ne
               iem1 = minus1(krec,ie)
               do m = 0, lc - f
                  v(ie,kp1,m) = wq(krec) * v(ie,kk,m+1)
                  if (km1 /= 0) v(ie,kp1,m) = v(ie,kp1,m) + indexps(krec,kk) / (2._dp * q) &
                                              * (v(ie,km1,m) - rho / q * v(ie,km1,m+1))
                  if (iem1 /= 0) v(ie,kp1,m) = v(ie,kp1,m) + indexps(krec,ie) / (2._dp * pq) &
                                               * v(iem1,kk,m+1)
               end do
            end do
         end do
      end do

      ! Contract: [e|c] for the final auxiliary shell
      cont(1:ne, 1:nfc) = cont(1:ne, 1:nfc) + v(1:ne, lstartend(1,lc):lstartend(2,lc), 0)
   end do
end do

! Step 2: horizontal recursion on contracted integrals, (e 0|c) -> (a b|c)
h(1:ne, 1, 1:nfc) = cont(1:ne, 1:nfc)
do lev = 1, lb
   do jb1 = lstartend(1,lev), lstartend(2,lev)
      jrec = min1b(1,jb1)
      jb   = min1b(2,jb1)
      do ie = lstartend(1,la), lstartend(2,la+lb-lev)
         h(ie,jb1,1:nfc) = h(plus1(jrec,ie),jb,1:nfc) + ab(jrec) * h(ie,jb,1:nfc)
      end do
   end do
end do

do ib = 1, (lb+1)*(lb+2)/2
   cart(:,ib,:) = h(lstartend(1,la):lstartend(2,la), lstartend(1,lb)+ib-1, 1:nfc)
end do
deallocate(v, cont, h)

end subroutine df_cart_block


pure subroutine harmonic_matrix(l, orbital, c)
! Cartesian -> spherical coefficients c(ncart, nsph) for angular momentum l.
! Orbital d shells use matharmond (equal to matharmon(1:6,1:5,2): same
! component order); auxiliary shells use matharmon(:,:,l). For l = 0, 1 the matrix is the unit matrix.
use molprops
implicit none
integer,  intent(in)  :: l
logical,  intent(in)  :: orbital
real(dp), intent(out) :: c(15,9)
c = 0._dp
if (orbital .and. l == 2) then
   c(1:6,1:5) = matharmond
else
   c(1:(l+1)*(l+2)/2, 1:2*l+1) = matharmon(1:(l+1)*(l+2)/2, 1:2*l+1, l)
end if
end subroutine harmonic_matrix


pure subroutine df3_block(abp, k, e3)
! (mu nu|P) for orbital shell pair abp (index into shprs) and auxiliary
! shell k: e3(i,j,c) over the spherical functions of sh1, sh2 and k.
use molprops ; use shell_pairs ; use aux_basis_set
implicit none
integer,  intent(in)  :: abp, k
real(dp), intent(out) :: e3(2*shprs(abp)%l1+1, 2*shprs(abp)%l2+1, 2*auxshells(k)%l+1)

integer  :: n, zz, la, lb, lc
real(dp) :: bp(maxbra), bpx(3,maxbra), bpa(3,maxbra), bk(maxbra)
real(dp) :: cart((shprs(abp)%l1+1)*(shprs(abp)%l1+2)/2, (shprs(abp)%l2+1)*(shprs(abp)%l2+2)/2, &
                 (auxshells(k)%l+1)*(auxshells(k)%l+2)/2)

n = 0
do zz = shprs(abp)%zz1, shprs(abp)%zzn
   n = n + 1
   bp(n)    = pprs(zz)%pab
   bpx(:,n) = pprs(zz)%Px
   bpa(:,n) = pprs(zz)%rap
   bk(n)    = pprs(zz)%kab
end do
la = shprs(abp)%l1 ; lb = shprs(abp)%l2 ; lc = auxshells(k)%l
call df_cart_block(n, bp(1:n), bpx(:,1:n), bpa(:,1:n), bk(1:n), la, lb, -shprs(abp)%rab, k, cart)

call df3_spherical(la, lb, lc, cart, e3)

end subroutine df3_block


pure subroutine df3_spherical(la, lb, lc, cart, e3)
! Cartesian (a b|c) block -> spherical functions, one index at a time (none
! for s and p, whose Cartesian and spherical functions are the same): first
! the auxiliary index (matharmon), then the orbital d indices (matharmond).
! Orbital la, lb <= 2; auxiliary lc <= lmaxaux.
use molprops
implicit none
integer,  intent(in)  :: la, lb, lc
real(dp), intent(in)  :: cart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2, (lc+1)*(lc+2)/2)
real(dp), intent(out) :: e3(2*la+1, 2*lb+1, 2*lc+1)

integer  :: i, j, c, ic, jc, kc, nca, ncb, ncc, nsb, nsc
real(dp) :: t1(6,6,9), t2(6,5,9)

nca = (la+1)*(la+2)/2 ; ncb = (lb+1)*(lb+2)/2 ; ncc = (lc+1)*(lc+2)/2
nsb = 2*lb+1 ; nsc = 2*lc+1
if (lc >= 2) then
   t1(1:nca,1:ncb,1:nsc) = 0._dp
   do c = 1, nsc
      do kc = 1, ncc
         if (matharmon(kc,c,lc) /= 0._dp) t1(1:nca,1:ncb,c) = t1(1:nca,1:ncb,c) &
                                                             + matharmon(kc,c,lc) * cart(:,:,kc)
      end do
   end do
else
   t1(1:nca,1:ncb,1:nsc) = cart
end if
if (lb == 2) then
   t2(1:nca,1:nsb,1:nsc) = 0._dp
   do j = 1, 5
      do jc = 1, 6
         if (matharmond(jc,j) /= 0._dp) t2(1:nca,j,1:nsc) = t2(1:nca,j,1:nsc) &
                                                          + matharmond(jc,j) * t1(1:nca,jc,1:nsc)
      end do
   end do
else
   t2(1:nca,1:nsb,1:nsc) = t1(1:nca,1:ncb,1:nsc)
end if
if (la == 2) then
   e3 = 0._dp
   do i = 1, 5
      do ic = 1, 6
         if (matharmond(ic,i) /= 0._dp) e3(i,:,:) = e3(i,:,:) + matharmond(ic,i) * t2(ic,1:nsb,1:nsc)
      end do
   end do
else
   e3 = t2(1:nca,1:nsb,1:nsc)
end if

end subroutine df3_spherical


pure subroutine df2_block(k1, k2, v2)
! (P|Q) for auxiliary shells k1, k2: the bra is k1 with s0, (P s0|Q).
use molprops ; use aux_basis_set
implicit none
integer,  intent(in)  :: k1, k2
real(dp), intent(out) :: v2(2*auxshells(k1)%l+1, 2*auxshells(k2)%l+1)

integer  :: n, z, l1, l2
real(dp) :: bp(maxprim), bpx(3,maxprim), bpa(3,maxprim), bk(maxprim)
real(dp) :: cart((auxshells(k1)%l+1)*(auxshells(k1)%l+2)/2, 1, (auxshells(k2)%l+1)*(auxshells(k2)%l+2)/2)

n = auxshells(k1)%nzet
do z = 1, n
   bp(z)    = auxshells(k1)%zeta(z)          ! exponent sum: zeta + 0
   bpx(:,z) = auxshells(k1)%xsh              ! product centre: the centre of k1
   bpa(:,z) = 0._dp
   bk(z)    = rt2pi54 * auxshells(k1)%djk(z) / auxshells(k1)%zeta(z)
end do
l1 = auxshells(k1)%l ; l2 = auxshells(k2)%l
call df_cart_block(n, bp(1:n), bpx(:,1:n), bpa(:,1:n), bk(1:n), l1, 0, (/ 0._dp, 0._dp, 0._dp /), k2, cart)

call df2_spherical(l1, l2, cart(:,1,:), v2)

end subroutine df2_block


pure subroutine df2_spherical(l1, l2, cart, v2)
! Cartesian (P|Q) block -> spherical functions (auxiliary l1, l2 <= lmaxaux).
use molprops
implicit none
integer,  intent(in)  :: l1, l2
real(dp), intent(in)  :: cart((l1+1)*(l1+2)/2, (l2+1)*(l2+2)/2)
real(dp), intent(out) :: v2(2*l1+1, 2*l2+1)

integer  :: i, c, ic, kc
real(dp) :: ca(15,9), cc(15,9)

call harmonic_matrix(l1, .false., ca)
call harmonic_matrix(l2, .false., cc)
do c = 1, 2*l2+1
   do i = 1, 2*l1+1
      v2(i,c) = 0._dp
      do kc = 1, (l2+1)*(l2+2)/2
         do ic = 1, (l1+1)*(l1+2)/2
            v2(i,c) = v2(i,c) + ca(ic,i) * cc(kc,c) * cart(ic,kc)
         end do
      end do
   end do
end do

end subroutine df2_spherical

pure subroutine df_cart_deriv(nbra, bp, bpx, bpa, bk, wa, wb, la, lb, ab, k, dcart)
! First derivatives of the contracted Cartesian block (a b|c) of
! df_cart_block with respect to the bra centres A and B:
!    dcart(ia,ib,ic,i,1) = d/dA_i (a b|c),   dcart(ia,ib,ic,i,2) = d/dB_i (a b|c)
! for i = x, y, z. The bra primitive pairs are given as for df_cart_block,
! plus wa = 2 alpha and wb = 2 beta (the exponents on A and B, doubled).
! For each direction i (see the module header):
!    d/dA_i (a b|c) = (a+1_i b|c) with prefactors bk*wa  -  N_i(a) (a-1_i b|c)
!    d/dB_i (a b|c) = (a b+1_i|c) with prefactors bk*wb  -  N_i(b) (a b-1_i|c)
! The derivative with respect to the auxiliary centre C is -(dA + dB).
use molprops ; use aux_basis_set
implicit none

integer,  intent(in)  :: nbra, la, lb, k
real(dp), intent(in)  :: bp(nbra), bpx(3,nbra), bpa(3,nbra), bk(nbra), wa(nbra), wb(nbra), ab(3)
real(dp), intent(out) :: dcart((la+1)*(la+2)/2, (lb+1)*(lb+2)/2, &
                               (auxshells(k)%l+1)*(auxshells(k)%l+2)/2, 3, 2)

integer  :: nca, ncb, ncc, ia, ib, i, g, iup, idn, nexp
! raised and lowered blocks: a+1, a-1 (b unchanged) and b+1, b-1 (a unchanged)
real(dp) :: upa((la+2)*(la+3)/2, (lb+1)*(lb+2)/2, (auxshells(k)%l+1)*(auxshells(k)%l+2)/2)
real(dp) :: dna(max(1,la*(la+1)/2), (lb+1)*(lb+2)/2, (auxshells(k)%l+1)*(auxshells(k)%l+2)/2)
real(dp) :: upb((la+1)*(la+2)/2, (lb+2)*(lb+3)/2, (auxshells(k)%l+1)*(auxshells(k)%l+2)/2)
real(dp) :: dnb((la+1)*(la+2)/2, max(1,lb*(lb+1)/2), (auxshells(k)%l+1)*(auxshells(k)%l+2)/2)

nca = (la+1)*(la+2)/2 ; ncb = (lb+1)*(lb+2)/2 ; ncc = (auxshells(k)%l+1)*(auxshells(k)%l+2)/2

call df_cart_block(nbra, bp, bpx, bpa, bk*wa, la+1, lb, ab, k, upa)
if (la > 0) call df_cart_block(nbra, bp, bpx, bpa, bk, la-1, lb, ab, k, dna)
call df_cart_block(nbra, bp, bpx, bpa, bk*wb, la, lb+1, ab, k, upb)
if (lb > 0) call df_cart_block(nbra, bp, bpx, bpa, bk, la, lb-1, ab, k, dnb)

! Centre A. Component ia of shell la has global index g = lstartend(1,la)+ia-1;
! plus1/minus1 give the global index of a+1_i / a-1_i, and indexps(i,g) = N_i(a).
do i = 1, 3
   do ia = 1, nca
      g   = lstartend(1,la) + ia - 1
      iup = plus1(i,g) - lstartend(1,la+1) + 1
      dcart(ia,:,:,i,1) = upa(iup,:,:)
      nexp = indexps(i,g)
      if (nexp > 0) then
         idn = minus1(i,g) - lstartend(1,la-1) + 1
         dcart(ia,:,:,i,1) = dcart(ia,:,:,i,1) - real(nexp,dp) * dna(idn,:,:)
      end if
   end do
end do

! Centre B, likewise on the second index
do i = 1, 3
   do ib = 1, ncb
      g   = lstartend(1,lb) + ib - 1
      iup = plus1(i,g) - lstartend(1,lb+1) + 1
      dcart(:,ib,:,i,2) = upb(:,iup,:)
      nexp = indexps(i,g)
      if (nexp > 0) then
         idn = minus1(i,g) - lstartend(1,lb-1) + 1
         dcart(:,ib,:,i,2) = dcart(:,ib,:,i,2) - real(nexp,dp) * dnb(:,idn,:)
      end if
   end do
end do

end subroutine df_cart_deriv


pure subroutine df3_deriv_block(abp, k, d3)
! First derivatives of (mu nu|P) for orbital shell pair abp and auxiliary
! shell k, over the spherical functions (as df3_block):
!    d3(i,j,c,x,1) = d/dA_x,  d3(i,j,c,x,2) = d/dB_x  (A, B: centres of sh1, sh2)
! The derivative with respect to the centre of k is -(d3(...,1) + d3(...,2)).
use molprops ; use shell_pairs ; use aux_basis_set
implicit none
integer,  intent(in)  :: abp, k
real(dp), intent(out) :: d3(2*shprs(abp)%l1+1, 2*shprs(abp)%l2+1, 2*auxshells(k)%l+1, 3, 2)

integer  :: n, zz, la, lb, lc, x, centre
real(dp) :: bp(maxbra), bpx(3,maxbra), bpa(3,maxbra), bk(maxbra), wa(maxbra), wb(maxbra)
real(dp) :: dcart((shprs(abp)%l1+1)*(shprs(abp)%l1+2)/2, (shprs(abp)%l2+1)*(shprs(abp)%l2+2)/2, &
                  (auxshells(k)%l+1)*(auxshells(k)%l+2)/2, 3, 2)

n = 0
do zz = shprs(abp)%zz1, shprs(abp)%zzn
   n = n + 1
   bp(n)    = pprs(zz)%pab
   bpx(:,n) = pprs(zz)%Px
   bpa(:,n) = pprs(zz)%rap
   bk(n)    = pprs(zz)%kab
   wa(n)    = 2._dp * pprs(zz)%zet_a
   wb(n)    = 2._dp * pprs(zz)%zet_b
end do
la = shprs(abp)%l1 ; lb = shprs(abp)%l2 ; lc = auxshells(k)%l
call df_cart_deriv(n, bp(1:n), bpx(:,1:n), bpa(:,1:n), bk(1:n), wa(1:n), wb(1:n), &
                   la, lb, -shprs(abp)%rab, k, dcart)
do centre = 1, 2
   do x = 1, 3
      call df3_spherical(la, lb, lc, dcart(:,:,:,x,centre), d3(:,:,:,x,centre))
   end do
end do

end subroutine df3_deriv_block


pure subroutine df2_deriv_block(k1, k2, d2)
! First derivatives of (P|Q) for auxiliary shells k1, k2 with respect to
! the centre of k1: d2(i,c,x) = d/dP_x (P|Q). With respect to the centre
! of k2 it is -d2. The bra is k1 with s0, as in df2_block; s0 does not
! depend on any centre, so only the derivative with respect to A is used.
use molprops ; use aux_basis_set
implicit none
integer,  intent(in)  :: k1, k2
real(dp), intent(out) :: d2(2*auxshells(k1)%l+1, 2*auxshells(k2)%l+1, 3)

integer  :: n, z, l1, l2, x
real(dp) :: bp(maxprim), bpx(3,maxprim), bpa(3,maxprim), bk(maxprim), wa(maxprim), wb(maxprim)
real(dp) :: dcart((auxshells(k1)%l+1)*(auxshells(k1)%l+2)/2, 1, (auxshells(k2)%l+1)*(auxshells(k2)%l+2)/2, 3, 2)

n = auxshells(k1)%nzet
do z = 1, n
   bp(z)    = auxshells(k1)%zeta(z)
   bpx(:,z) = auxshells(k1)%xsh
   bpa(:,z) = 0._dp
   bk(z)    = rt2pi54 * auxshells(k1)%djk(z) / auxshells(k1)%zeta(z)
   wa(z)    = 2._dp * auxshells(k1)%zeta(z)
   wb(z)    = 0._dp                          ! s0 has exponent zero
end do
l1 = auxshells(k1)%l ; l2 = auxshells(k2)%l
call df_cart_deriv(n, bp(1:n), bpx(:,1:n), bpa(:,1:n), bk(1:n), wa(1:n), wb(1:n), &
                   l1, 0, (/ 0._dp, 0._dp, 0._dp /), k2, dcart)
do x = 1, 3
   call df2_spherical(l1, l2, dcart(:,1,:,x,1), d2(:,:,x))
end do

end subroutine df2_deriv_block

end module df_integrals


subroutine cmpt_df_metric()
! The Coulomb metric (P|Q) over the auxiliary basis, into vmetric (module
! aux_basis_set), one block per pair of auxiliary shells.
use constants ; use molprops ; use aux_basis_set ; use df_integrals
implicit none

integer  :: ka, kb, a1, a2, n1, n2
real(dp) :: blk(2*lmaxaux+1, 2*lmaxaux+1)

if (.not. allocated(vmetric)) allocate(vmetric(naux,naux))
do ka = 1, nauxsh
   do kb = 1, ka
      n1 = 2*auxshells(ka)%l + 1 ; n2 = 2*auxshells(kb)%l + 1
      a1 = auxshells(ka)%aofirst ; a2 = auxshells(kb)%aofirst
      call df2_block(ka, kb, blk(1:n1,1:n2))
      vmetric(a1:a1+n1-1, a2:a2+n2-1) = blk(1:n1,1:n2)
      vmetric(a2:a2+n2-1, a1:a1+n1-1) = transpose(blk(1:n1,1:n2))
   end do
end do

end subroutine cmpt_df_metric
