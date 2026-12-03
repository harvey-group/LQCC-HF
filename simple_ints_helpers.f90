module simple_ints_helpers
! ================================================================
! Helper functions for the McMurchie-Davidson reference integral
! implementation.  Contains:
!   E_coef       – Hermite expansion coefficient
!   R_aux        – Coulomb auxiliary Hermite integral
!   overlap_prim – primitive overlap
!   kinetic_prim – primitive kinetic energy
!   nuclear_prim – primitive nuclear attraction (one nucleus)
!   shell_cart_info, ang_mom_max, pair_type_index – bookkeeping
! ================================================================
use constants
implicit none

integer, parameter :: lmn_cart_s(3,1) = reshape([0,0,0], [3,1])
integer, parameter :: lmn_cart_p(3,3) = reshape([1,0,0, 0,1,0, 0,0,1], [3,3])
integer, parameter :: lmn_cart_d(3,6) = reshape([2,0,0, 1,1,0, 1,0,1, &
                                                  0,2,0, 0,1,1, 0,0,2], [3,6])
integer, parameter :: lmn_cart_l(3,4) = reshape([0,0,0, 1,0,0, 0,1,0, 0,0,1], [3,4])

integer, parameter :: nfunc_sph(4)  = [1, 3, 5, 4]   ! S, P, D, L
integer, parameter :: nfunc_cart(4) = [1, 3, 6, 4]

contains

! ----------------------------------------------------------------
recursive function E_coef(i, j, tt, Qx, a, b) result(val)
   integer,  intent(in) :: i, j, tt
   real(dp), intent(in) :: Qx, a, b
   real(dp) :: val, p, q
   p = a + b ;  q = a * b / p
   if (tt < 0 .or. tt > i + j) then
      val = 0._dp
   else if (i == 0 .and. j == 0 .and. tt == 0) then
      val = exp(-q * Qx * Qx)
   else if (j == 0) then
      val = (0.5_dp/p)    * E_coef(i-1,j,tt-1,Qx,a,b) &
          - (q*Qx/a)      * E_coef(i-1,j,tt,  Qx,a,b) &
          + real(tt+1,dp)  * E_coef(i-1,j,tt+1,Qx,a,b)
   else
      val = (0.5_dp/p)    * E_coef(i,j-1,tt-1,Qx,a,b) &
          + (q*Qx/b)      * E_coef(i,j-1,tt,  Qx,a,b) &
          + real(tt+1,dp)  * E_coef(i,j-1,tt+1,Qx,a,b)
   end if
end function E_coef

! ----------------------------------------------------------------
recursive function R_aux(tt, uu, vv, n, p, PC, boysfn) result(val)
   integer,  intent(in) :: tt, uu, vv, n
   real(dp), intent(in) :: p, PC(3), boysfn(0:)
   real(dp) :: val
   if (tt == 0 .and. uu == 0 .and. vv == 0) then
      val = (-2._dp * p)**n * boysfn(n)
   else if (tt == 0 .and. uu == 0) then
      val = PC(3) * R_aux(tt,uu,vv-1,n+1,p,PC,boysfn)
      if (vv > 1) val = val + real(vv-1,dp) * R_aux(tt,uu,vv-2,n+1,p,PC,boysfn)
   else if (tt == 0) then
      val = PC(2) * R_aux(tt,uu-1,vv,n+1,p,PC,boysfn)
      if (uu > 1) val = val + real(uu-1,dp) * R_aux(tt,uu-2,vv,n+1,p,PC,boysfn)
   else
      val = PC(1) * R_aux(tt-1,uu,vv,n+1,p,PC,boysfn)
      if (tt > 1) val = val + real(tt-1,dp) * R_aux(tt-2,uu,vv,n+1,p,PC,boysfn)
   end if
end function R_aux

! ----------------------------------------------------------------
function overlap_prim(a, la, ma, na, b, lb, mb, nb, RAB) result(S)
   real(dp), intent(in) :: a, b, RAB(3)
   integer,  intent(in) :: la, ma, na, lb, mb, nb
   real(dp) :: S
   S = E_coef(la,lb,0,RAB(1),a,b) * E_coef(ma,mb,0,RAB(2),a,b) &
     * E_coef(na,nb,0,RAB(3),a,b) * (PI/(a+b))**1.5_dp
end function overlap_prim

! ----------------------------------------------------------------
function kinetic_prim(a, la, ma, na, b, lb, mb, nb, RAB) result(T)
   real(dp), intent(in) :: a, b, RAB(3)
   integer,  intent(in) :: la, ma, na, lb, mb, nb
   real(dp) :: T
   T = b * real(2*(lb+mb+nb)+3,dp) * overlap_prim(a,la,ma,na,b,lb,mb,nb,RAB) &
     - 2._dp*b*b*( overlap_prim(a,la,ma,na,b,lb+2,mb,nb,RAB) &
                  + overlap_prim(a,la,ma,na,b,lb,mb+2,nb,RAB) &
                  + overlap_prim(a,la,ma,na,b,lb,mb,nb+2,RAB) )
   if (lb>=2) T = T - 0.5_dp*real(lb*(lb-1),dp) * overlap_prim(a,la,ma,na,b,lb-2,mb,nb,RAB)
   if (mb>=2) T = T - 0.5_dp*real(mb*(mb-1),dp) * overlap_prim(a,la,ma,na,b,lb,mb-2,nb,RAB)
   if (nb>=2) T = T - 0.5_dp*real(nb*(nb-1),dp) * overlap_prim(a,la,ma,na,b,lb,mb,nb-2,RAB)
end function kinetic_prim

! ----------------------------------------------------------------
function nuclear_prim(la,ma,na,lb,mb,nb,a,b,RAB,p,PC,boysfn) result(Vnuc)
   integer,  intent(in) :: la, ma, na, lb, mb, nb
   real(dp), intent(in) :: a, b, RAB(3), p, PC(3), boysfn(0:)
   real(dp) :: Vnuc, Ex, Ey
   integer  :: tt, uu, vv
   Vnuc = 0._dp
   do tt = 0, la+lb
      Ex = E_coef(la,lb,tt,RAB(1),a,b)
      if (abs(Ex) < 1.e-30_dp) cycle
      do uu = 0, ma+mb
         Ey = E_coef(ma,mb,uu,RAB(2),a,b)
         if (abs(Ey) < 1.e-30_dp) cycle
         do vv = 0, na+nb
            Vnuc = Vnuc + Ex * Ey * E_coef(na,nb,vv,RAB(3),a,b) &
                  * R_aux(tt,uu,vv,0,p,PC,boysfn)
         end do
      end do
   end do
   Vnuc = Vnuc * 2._dp * PI / p
end function nuclear_prim

! ----------------------------------------------------------------
subroutine shell_cart_info(shtyp, nsph, ncart, lmn)
   integer, intent(in)  :: shtyp
   integer, intent(out) :: nsph, ncart
   integer, intent(out) :: lmn(3,6)
   lmn = 0
   nsph  = nfunc_sph(shtyp)
   ncart = nfunc_cart(shtyp)
   select case (shtyp)
   case (1) ; lmn(:,1:1) = lmn_cart_s
   case (2) ; lmn(:,1:3) = lmn_cart_p
   case (3) ; lmn(:,1:6) = lmn_cart_d
   case (4) ; lmn(:,1:4) = lmn_cart_l
   end select
end subroutine shell_cart_info

! ----------------------------------------------------------------
pure function ang_mom_max(shtyp) result(l)
   integer, intent(in) :: shtyp
   integer :: l
   select case (shtyp)
   case (1)   ; l = 0
   case (2,4) ; l = 1
   case (3)   ; l = 2
   case default ; l = 0
   end select
end function ang_mom_max

! ----------------------------------------------------------------
pure function pair_type_index(ti, tj) result(idx)
   integer, intent(in) :: ti, tj
   integer :: idx
   integer, parameter :: ptable(4,4) = reshape( &
      [1,2,3,4, 2,5,6,7, 3,6,8,9, 4,7,9,10], [4,4])
   idx = ptable(ti,tj)
end function pair_type_index


! ----------------------------------------------------------------
! Primitive electron repulsion integral (ab|cd)
! McMurchie-Davidson formula.
! ----------------------------------------------------------------
function eri_prim(la,ma,na,lb,mb,nb,lc,mc,nc,ld,md,nd, &
                  a,RA,b,RB,c,RC,d,RD,boysfn) result(val)
   integer,  intent(in) :: la,ma,na,lb,mb,nb,lc,mc,nc,ld,md,nd
   real(dp), intent(in) :: a,RA(3),b,RB(3),c,RC(3),d,RD(3)
   real(dp), intent(in) :: boysfn(0:)
   real(dp) :: val
   real(dp) :: p, q, alph, Px(3), Qx(3), PQ(3), RAB(3), RCD(3)
   real(dp) :: Eab_x, Eab_y, Eab_z, Ecd_x, Ecd_y, Ecd_z
   integer  :: tt, uu, vv, tau, mu, phi

   p = a + b
   q = c + d
   alph = p * q / (p + q)
   Px  = (a*RA + b*RB) / p
   Qx  = (c*RC + d*RD) / q
   PQ  = Px - Qx
   RAB = RA - RB
   RCD = RC - RD

   val = 0._dp
   do tt = 0, la+lb
      Eab_x = E_coef(la,lb,tt,RAB(1),a,b)
      if (abs(Eab_x) < 1.e-30_dp) cycle
      do uu = 0, ma+mb
         Eab_y = E_coef(ma,mb,uu,RAB(2),a,b)
         if (abs(Eab_y) < 1.e-30_dp) cycle
         do vv = 0, na+nb
            Eab_z = E_coef(na,nb,vv,RAB(3),a,b)
            if (abs(Eab_z) < 1.e-30_dp) cycle
            do tau = 0, lc+ld
               Ecd_x = E_coef(lc,ld,tau,RCD(1),c,d)
               if (abs(Ecd_x) < 1.e-30_dp) cycle
               do mu = 0, mc+md
                  Ecd_y = E_coef(mc,md,mu,RCD(2),c,d)
                  if (abs(Ecd_y) < 1.e-30_dp) cycle
                  do phi = 0, nc+nd
                     Ecd_z = E_coef(nc,nd,phi,RCD(3),c,d)
                     val = val + Eab_x*Eab_y*Eab_z * Ecd_x*Ecd_y*Ecd_z &
                           * (-1._dp)**(tau+mu+phi) &
                           * R_aux(tt+tau,uu+mu,vv+phi,0,alph,PQ,boysfn)
                  end do
               end do
            end do
         end do
      end do
   end do
   val = val * 2._dp * PI**2.5_dp / (p * q * sqrt(p + q))
end function eri_prim


end module simple_ints_helpers
