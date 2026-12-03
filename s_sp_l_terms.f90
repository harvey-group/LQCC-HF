Module s_sp_l_terms
use constants
implicit none

! All shell quartet types with s & p (6), OR s & l (6) - 11 in total as (ss|ss) is common to both
! (ss|ss), (ss|sp), (ss|pp), (sp|sp), (sp|pp), (pp|pp), (ss|sl), (ss|ll), (sl|sl), (sl|ll), (ll|ll)

contains

pure subroutine i2e_ssss(ab,cd,essss)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab, cd
real(dp), intent(out) :: essss

integer :: zzab, zzcd
real(dp) :: ooppq, qpq, rpq2
real(dp) :: bfac

essss=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        qpq = pprs(zzab)%pab * pprs(zzcd)%pab * ooppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        call boys_0(qpq*rpq2,bfac)
        essss = essss + pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
    end do
end do

return

end subroutine i2e_ssss


pure subroutine i2e_sssp(ab,cd,esssp)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version does simple O-S recursion to get these (ss|sp) integrals

integer, intent(in) :: ab, cd
real(dp), intent(out) :: esssp(3)

integer :: zzab, zzcd
real(dp) :: ooppq, qpq, qoppq, rpq2
real(dp) :: bfac(0:1), os(0:1), rqw(3), wx(3)

esssp=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp/(pprs(zzab)%pab + pprs(zzcd)%pab)
        qpq = pprs(zzab)%pab * pprs(zzcd)%pab * ooppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_1(qpq*rpq2,bfac)
        os(:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac(:) * sqrt(ooppq)
        esssp(:) = esssp(:) + pprs(zzcd)%rbp(:)*os(0) + rqw(:)*os(1)
    end do
end do

return

end subroutine i2e_sssp


pure subroutine i2e_sspp(ab,cd,esspp)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version exploits the horizontal relation, eq. 18 of HG & P 1988
! Need to compute the uncontr. and contr. (ss|ss), 3 (ss|sp) and 6 (ss|sd)
! integrals

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esspp(3,3)

integer :: i, m, l, lp1, lm1, jj, k, zzab, zzcd
real(dp) :: ooppq, qpq, poppq, qoppq, rpq2, fac1
real(dp) :: bfac(0:2), os(10,0:2), osc(10), rqw(3), wx(3)

! First assemble the [ss|sx] (x=s,p,d) integrals and contract them

osc=0._dp

do zzab=shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd=shprs(cd)%zz1,shprs(cd)%zzn
      ooppq = 1._dp/(pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq 
      qpq = pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
      call boys_2(qpq*rpq2,bfac)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      ! Build (ss|ss)^m, m=0,1,2
      os(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac(:) * sqrt(ooppq)
      ! OS recursion: Build (ss|sp)
      do m=0,1
         os(2:4,m) = os(1,m) * pprs(zzcd)%rbp(:) + rqw(:)*os(1,m+1)
      end do
      fac1=(os(1,0) - poppq * os(1,1)) * pprs(zzcd)%hpm1  ! 3, 3
      os(5,0) = os(2,0) * pprs(zzcd)%rbp(1) + os(2,1) * rqw(1) + fac1
      os(6,0) = os(2,0) * pprs(zzcd)%rbp(2) + os(2,1) * rqw(2)
      os(7,0) = os(2,0) * pprs(zzcd)%rbp(3) + os(2,1) * rqw(3)
      os(8,0) = os(3,0) * pprs(zzcd)%rbp(2) + os(3,1) * rqw(2) + fac1
      os(9,0) = os(3,0) * pprs(zzcd)%rbp(3) + os(3,1) * rqw(3)
      os(10,0) = os(4,0) * pprs(zzcd)%rbp(3) + os(4,1) * rqw(3) + fac1
      osc=osc+os(:,0)
   end do
end do

do l=1,3
  do k=1,3
    lp1 = plus1(k,l+1)
    esspp(k,l) = osc(lp1) + shprs(cd)%rab(k) * osc(l+1)
  end do
end do

end subroutine i2e_sspp



pure subroutine i2e_spsp(ab,cd,espsp)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: espsp(3,3)

integer :: zzab, zzcd, m, j
real(dp) :: ooppq, qpq, qoppq, rpq2, fac1
real(dp) :: bfac(0:2), rpw(3), rqw(3), wx(3), sterm(0:2), pterm(3,0:1)

! Simply assemble the [sx|sy] (x,y=s,p) integrals using OS recursion, then contract them

espsp=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      qpq = pprs(zzab)%pab * pprs(zzcd)%pab * ooppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rpw = Wx - pprs(zzab)%Px(:)
      rqw = Wx - pprs(zzcd)%Px(:)
      ! Build (ss|ss)^m, m=0,1,2
      call boys_2(qpq*rpq2,bfac)
      sterm = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m=0,1
        pterm(:,m) = pprs(zzcd)%rbp(:) * sterm(m) + rqw(:) * sterm(m+1)
      end do
      fac1 = .5_dp * sterm(1) * ooppq
      do j=1,3
        espsp(j,:) = espsp(j,:) + pprs(zzab)%rbp(j) * pterm(:,0) + rpw(j) * pterm(:,1)
        espsp(j,j) = espsp(j,j) + fac1
      end do
   end do
end do

end subroutine i2e_spsp


pure subroutine i2e_sppp(ab,cd,esppp)
!subroutine i2e_sppp(ab,cd,esppp)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version exploits the horizontal relation, eq. 18 of HG & P 1988
! Need to compute the uncontr. [ss|ss], [ss|sp], [sp|sp] and [sp|sd]
! integrals

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esppp(3,3,3)

integer :: zzab, zzcd, m, jrec, l, lm1, lp1, jj, jp1
real(dp) :: ooppq, qpq, poppq, rpq2
real(dp) :: bfac(0:3), os(20,0:3), oset(4,20), rpw(3), rqw(3)
real(dp) :: wx(3), fac1(0:1), osc(3,10), delv(3), qop

! First assemble the [ss|sy] (y=s,p,d,f) integrals and contract them
! Then do momentum transfer to the bra, then apply the HRR

osc = 0._dp

!write (943,*) "sppp for shells",shprs(ab)%sh1,shprs(ab)%sh2, &
!   &  shprs(cd)%sh1,shprs(cd)%sh2
do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px - pprs(zzcd)%Px)**2)
        Wx = (pprs(zzab)%ppx + pprs(zzcd)%ppx) * ooppq
        rqw = Wx - pprs(zzcd)%Px
        ! Build (ss|ss)^m, m=0,1,2,3
        call boys_n(3,qpq * rpq2,bfac)
        os(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        ! OS recursion: Build (ss|sp)^m, m=0,1,2
        do m = 0,2
          os(2:4,m) = pprs(zzcd)%rbp * os(1,m) + rqw(:) * os(1,m+1)
        end do
        ! OS recursion: Build (ss|sd)^m, m=0,1
        fac1(0:1) = (os(1,0:1) - poppq * os(1,1:2)) * pprs(zzcd)%hpm1
        os(5,0:1) = os(2,0:1) * pprs(zzcd)%rbp(1) + os(2,1:2) * rqw(1) + fac1
        os(6,0:1) = os(2,0:1) * pprs(zzcd)%rbp(2) + os(2,1:2) * rqw(2)
        os(7,0:1) = os(2,0:1) * pprs(zzcd)%rbp(3) + os(2,1:2) * rqw(3)
        os(8,0:1) = os(3,0:1) * pprs(zzcd)%rbp(2) + os(3,1:2) * rqw(2) + fac1
        os(9,0:1) = os(3,0:1) * pprs(zzcd)%rbp(3) + os(3,1:2) * rqw(3)
        os(10,0:1) = os(4,0:1) * pprs(zzcd)%rbp(3) + os(4,1:2) * rqw(3) + fac1
        ! OS recursion: Build (ss|sf)^0
        do lp1 = 11,20
          jrec = min1b(1,lp1)
          l = min1b(2,lp1)
          os(lp1,0) = os(l,0) * pprs(zzcd)%rbp(jrec) + os(l,1) * rqw(jrec)
          lm1 = minus1(jrec,l)
          if (lm1.eq.0) cycle
          os(lp1,0) = os(lp1,0) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                   & (os(lm1,0) - poppq * os(lm1,1))
        end do
        qop=pprs(zzcd)%pab * pprs(zzab)%pm1
        delv = (pprs(zzab)%zet_a * shprs(ab)%rab + pprs(zzcd)%zet_a * shprs(cd)%rab) * pprs(zzab)%pm1
        oset(1,:) = os(:,0)
        do l = 1,10
          do jj = 1,3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj + 1
            oset(jp1,l) = -delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1.ne.0) then
              oset(jp1,l)=oset(jp1,l) + pprs(zzab)%hpm1 * indexps(jj,l) * oset(1,lm1)
            end if
          end do
        end do
        osc = osc + oset(2:4,1:10)
    end do
end do

do jrec = 1, 3
  do l = 1, 3
    lp1 = plus1(jrec,l+1)
    esppp(:,jrec,l)=osc(:,lp1) + shprs(cd)%rab(jrec) * osc(:,l+1)
  end do
end do

end subroutine i2e_sppp



pure subroutine i2e_pppp(ab,cd,epppp)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version exploits the electron transfer eq. of Giese & the HRR,  eq. 18 of HG & P 1988
! Start with [ss|ss] up to [gs|ss] using the VRR, then use ETR to [sd|sd] finally use HRR

integer, intent(in) :: ab, cd
real(dp), intent(out) :: epppp(3,3,3,3)

integer :: zzab, zzcd
integer :: m, i, ip1, im1, k, kp1, km1, l, lp1, ijk, jrec
real(dp) :: ooppq, qpq, poq, qoppq, rpq2, afac(0:2)
real(dp) :: bfac(0:4), os(35,0:4), oset(35,10), osc(10,10), rpw(3), rap(3)
real(dp) :: rba(3), rdc(3), delv(3), ketmat(10,3,3), wx(3)

osc=0._dp
do zzab=shprs(ab)%zz1,shprs(ab)%zzn
    do zzcd=shprs(cd)%zz1,shprs(cd)%zzn
        ooppq=1._dp/(pprs(zzab)%pab + pprs(zzcd)%pab)
        qoppq=pprs(zzcd)%pab*ooppq
        qpq=pprs(zzab)%pab*qoppq
        rpq2=sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx=(pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:))*ooppq
        rpw=Wx-pprs(zzab)%Px(:)
        ! Build (ss|ss)^m, m=0,1,2,3,4
        call boys_n(4,qpq*rpq2,bfac)
        os(1,:)=pprs(zzab)%kab * pprs(zzcd)%kab * bfac*sqrt(ooppq)
        ! OS recursion: Build (ps|ss)^m, m=0,3
        do m=0,3
          os(2:4,m)=pprs(zzab)%rap(:)*os(1,m)+rpw(:)*os(1,m+1)
        end do
        ! OS recursion: Build (ss|sd)^m, m=0,2
        afac(0:2)=(os(1,0:2)-qoppq*os(1,1:3))*pprs(zzab)%hpm1
        os(5,0:2) = os(2,0:2) * pprs(zzab)%rap(1) + os(2,1:3) * rpw(1) + afac
        os(6,0:2) = os(2,0:2) * pprs(zzab)%rap(2) + os(2,1:3) * rpw(2)
        os(7,0:2) = os(2,0:2) * pprs(zzab)%rap(3) + os(2,1:3) * rpw(3)
        os(8,0:2) = os(3,0:2) * pprs(zzab)%rap(2) + os(3,1:3) * rpw(2) + afac
        os(9,0:2) = os(3,0:2) * pprs(zzab)%rap(3) + os(3,1:3) * rpw(3)
        os(10,0:2) = os(4,0:2) * pprs(zzab)%rap(3) + os(4,1:3) * rpw(3) + afac
        do ip1 = 11, 20
           jrec = min1b(1,ip1)
           i = min1b(2,ip1)
           os(ip1,0:1) = os(i,0:1) * pprs(zzab)%rap(jrec) + os(i,1:2)*rpw(jrec)
           im1=minus1s(jrec,i)
           if (im1.gt.0) then
              os(ip1,0:1) = os(ip1,0:1) + real(indexps(jrec,i),dp) * (os(im1,0:1) - qoppq * os(im1,1:2)) * pprs(zzab)%hpm1
           end if
        end do
        do ip1 = 21, 35
           jrec = min1b(1,ip1)
           i = min1b(2,ip1)
           os(ip1,0) = os(i,0) * pprs(zzab)%rap(jrec) + os(i,1)*rpw(jrec)
           im1=minus1s(jrec,i)
           if (im1.gt.0) then
              os(ip1,0) = os(ip1,0) + real(indexps(jrec,i),dp) * (os(im1,0) - qoppq * os(im1,1)) * pprs(zzab)%hpm1
           end if
        end do
        poq = pprs(zzab)%pab / pprs(zzcd)%pab
        delv= (pprs(zzab)%zet_b * shprs(ab)%rab + pprs(zzcd)%zet_b * shprs(cd)%rab) / pprs(zzcd)%pab
        oset(:,1) = os(:,0)
        do i=2,20
          do ijk=1,3
            ip1 = plus1(ijk,i)
            kp1 = ijk + 1
            oset(i,kp1) = delv(ijk) * oset(i,1) - poq * oset(ip1,1)
            im1 = minus1(ijk,i)
            if (im1.gt.0) then
               oset(i,kp1) = oset(i,kp1) + pprs(zzcd)%hpm1 * real(indexps(ijk,i),dp) * oset(im1,1)
            end if
          end do
        end do
         
        ! Then we assemble [ps|ds], which requires [ps|ps], [ds|ps], [ss|ps], [ss|ss] and [ps|ss]
        do i = 1,4
          do k = 1,4
            do ijk = 1,3
              ip1 = plus1(ijk,i)
              kp1 = plus1(ijk,k)
              oset(i,kp1) = delv(ijk) * oset(i,k)-poq * oset(ip1,k)
              km1 = minus1s(ijk,k)
              im1 = minus1s(ijk,i)
              if (km1.gt.0) then
                oset(i,kp1) = oset(i,kp1) + real(indexps(ijk,k),dp) * pprs(zzcd)%hpm1  * oset(i,km1)
              end if
              if (im1.gt.0) then
                oset(i,kp1) = oset(i,kp1) + real(indexps(ijk,i),dp) * pprs(zzcd)%hpm1 * oset(im1,k)
              end if
            end do
          end do
        end do
        ! Then we assemble [ds|ds], which requires [ds|ps], [fs|ps], [ps|ps] and [ds|ss]
        do i = 2,10
          do k = 2,4 
            do ijk = 1,3
              ip1 = plus1(ijk,i)
              kp1 = plus1(ijk,k)
              oset(i,kp1) = delv(ijk) * oset(i,k)-poq * oset(ip1,k)
              km1 = minus1s(ijk,k)
              im1 = minus1s(ijk,i)
              if (km1.gt.0) then
                oset(i,kp1) = oset(i,kp1) + real(indexps(ijk,k),dp) * pprs(zzcd)%hpm1  * oset(i,km1)
              end if
              if (im1.gt.0) then
                oset(i,kp1) = oset(i,kp1) + real(indexps(ijk,i),dp) * pprs(zzcd)%hpm1  * oset(im1,k)
              end if
            end do
          end do
        end do
        osc = osc + oset(1:10,:)
    end do
end do

! Then the HRR. Start with the ket
! Here i Use as input the (ds|ds), (ds|ps), (ps|ds), (ps|ps) i.e. osc(2:10,2:10)
do ijk = 1,3
  do k = 2,4
    kp1 = plus1(ijk,k)
    l = 1
    lp1 = plus1(ijk,l)
    ketmat(:,k-1,lp1-1) = osc(:,kp1)-shprs(cd)%rab(ijk)*osc(:,k)
  end do
end do

! Now the bra
! Here i Use as input the (ds|pp), (ps|pp), i.e. ketmat(2:10,1:3,1:3)
do ijk = 1,3
  do i = 2,4
    ip1 = plus1(ijk,i)
    epppp(i-1,ijk,:,:) = ketmat(ip1,:,:)-shprs(ab)%rab(ijk)*ketmat(i,:,:)
  end do
end do
return

end subroutine i2e_pppp



pure subroutine i2e_sssl(ab,cd,esssl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab, cd
real(dp), intent(out) :: esssl(4)

integer(i4b) :: zzab, zzcd
real(dp) :: ooppq, qpq, rpq2, vec(3)
real(dp) :: bfac(0:1), os(0:1), rqw(3), wx(3), osc(4)

esssl=0._dp
do zzcd=shprs(cd)%zz1,shprs(cd)%zzn
    osc=0._dp
    do zzab=shprs(ab)%zz1,shprs(ab)%zzn
        ooppq=1._dp/(pprs(zzab)%pab + pprs(zzcd)%pab) 
        qpq=pprs(zzab)%pab * pprs(zzcd)%pab * ooppq
        rpq2=sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        call boys_1(qpq*rpq2,bfac)
        ! Build (ss|ss)^m, m=0,1
        os(0:1)=pprs(zzab)%kab * pprs(zzcd)%kab * bfac(0:1)*sqrt(ooppq)
        Wx=(pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw=(Wx-pprs(zzcd)%Px(:))
        ! Build (ss|sp) part
        osc(1)=osc(1)+os(0)
        osc(2:4) = osc(2:4) + pprs(zzcd)%rbp(:) * os(0) + rqw(:)*os(1)
    end do
    esssl(1) = esssl(1) + osc(1)
    esssl(2:4) = esssl(2:4) + osc(2:4) * pprs(zzcd)%djklb
end do
return

end subroutine i2e_sssl



pure subroutine i2e_ssll(ab,cd,essll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version uses standard OS VRR

integer(i4b), intent(in) :: ab, cd
real(dp), intent(out) :: essll(4,4)

integer(i4b) :: zzab, zzcd, m
integer(i4b) :: k, jj
real(dp) :: ooppq,poppq, rpq2, fac, qpq
real(dp) :: bfac(0:2), os(4,4,0:2), osc(4,4), rqw(3), wx(3)

! First assemble the [ss|sx] (x=s,p,d) integrals and contract them
! Loop order ab / cd switched so as to do the key contractions after all the bra ones.

essll=0._dp

do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
    osc=0._dp
    do zzab = shprs(ab)%zz1, shprs(ab)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        call boys_2(qpq * rpq2,bfac)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = (Wx - pprs(zzcd)%Px(:))
        ! Build (ss|ss)^m, m=0,1,2
        os(1,1,0:2) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac(0:2) * sqrt(ooppq)
        ! OS recursion: Build (ss|sp)^m, m=0,1
        do m=0,1
           os(1,2:4,m) = pprs(zzcd)%rbp(:) * os(1,1,m) + rqw(:) * os(1,1,m+1)
           os(2:4,1,m) = pprs(zzcd)%rap(:) * os(1,1,m) + rqw(:) * os(1,1,m+1)
        end do
        ! OS recursion: Build (ss|pp) parts
        fac = (os(1,1,0) - poppq * os(1,1,1)) * pprs(zzcd)%hpm1
        do jj=1,3
           k=1+jj
           os(k,2:4,0) = pprs(zzcd)%rap(jj) * os(1,2:4,0) + rqw(jj) * os(1,2:4,1)
           os(k,k,0) = os(k,k,0) + fac
        end do
        osc = osc + os(:,:,0)
    end do
    essll(1,1) = essll(1,1) + osc(1,1)
    essll(1,2:4) = essll(1,2:4) + osc(1,2:4) * pprs(zzcd)%djklb
    essll(2:4,1) = essll(2:4,1) + osc(2:4,1) * pprs(zzcd)%djkla
    essll(2:4,2:4) = essll(2:4,2:4) + osc(2:4,2:4) * pprs(zzcd)%djklab
end do

end subroutine i2e_ssll




pure subroutine i2e_slsl(ab,cd,eslsl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab, cd
real(dp), intent(out) :: eslsl(4,4)

integer(i4b) :: zzab, zzcd, m
integer(i4b) :: j
real(dp) :: ooppq, qpq, qoppq, rpq2, fac1, wx(3)
real(dp) :: bfac(0:2), osc(4,4), os(4,4,0:2), rpw(3), rqw(3)

! Simply assemble the [sx|sy] (x,y=s,p) integrals and contract them

eslsl=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    osc=0._dp
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        qoppq = pprs(zzcd)%pab * ooppq
        qpq = pprs(zzab)%pab * qoppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rpw = (Wx - pprs(zzab)%Px(:))
        rqw = (Wx - pprs(zzcd)%Px(:))
        ! Build (ss|ss)^m, m=0,1,2
        call boys_2(qpq * rpq2,bfac)
        os(1,1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        ! OS recursion: Build (ss|sp)^m, m=0,1
        do m=0,1
           os(1,2:4,m) = pprs(zzcd)%rbp(:) * os(1,1,m) + rqw(:) * os(1,1,m+1)
        end do
        os(2:4,1,0) = pprs(zzab)%rbp(:) * os(1,1,0) + rpw(:) * os(1,1,1)
        ! OS recursion: Build (sp|sp)
        fac1 = .5_dp * os(1,1,1) * ooppq
        do j=1,3
           os(1+j,2:4,0) = pprs(zzab)%rbp(j) * os(1,2:4,0) + rpw(j) * os(1,2:4,1)
           os(j+1,j+1,0) = os(j+1,j+1,0) + fac1
        end do
        osc(:,1) = osc(:,1) + os(:,1,0)
        osc(:,2:4) = osc(:,2:4) + os(:,2:4,0) * pprs(zzcd)%djklb
    end do
    eslsl(1,:) = eslsl(1,:) + osc(1,:)
    eslsl(2:4,:) = eslsl(2:4,:) + osc(2:4,:) * pprs(zzab)%djklb
end do

end subroutine i2e_slsl



pure subroutine i2e_slll(ab,cd,eslll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version simply uses O-S recursion

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: eslll(4,4,4)

integer(i4b) :: zzab, zzcd, m, jj, k
real(dp) :: ooppq, qpq, poppq, qoppq, rpq2
real(dp) :: fackl(0:1), facjl(0:1), facjk(0:1), vec(3)
real(dp) :: sterm(0:3), ptermj(3,0:2),ptermk(3,0:2), pterml(3,0:2)

real(dp) :: bfac(0:3), os(4,4,4,0:1), osc(4,4,4), rpw(3), rqw(3), wx(3)

eslll=0._dp

do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
    osc=0._dp
    do zzab = shprs(ab)%zz1, shprs(ab)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)  ! 2
        qoppq = pprs(zzcd)%pab * ooppq
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzab)%pab * qoppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rpw = Wx - pprs(zzab)%Px(:)
        rqw = Wx - pprs(zzcd)%Px(:)
        ! Build (ss|ss)^m, m=0,1,2,3
        call boys_n(3, qpq*rpq2,bfac)  ! 4xN
        sterm(:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)  !   1 element out of 64 done
        os(1,1,1,0) = sterm(0)
        ! OS recursion: Build (ss|sp)^m, m=0,2
        do m=0,2
          pterml(:,m) = (pprs(zzcd)%rbp(:) * sterm(m) + rqw(:) *sterm(m+1))
          ptermk(:,m) = (pprs(zzcd)%rap(:) * sterm(m) + rqw(:) *sterm(m+1))
          ptermj(:,m) = (pprs(zzab)%rbp(:) * sterm(m) + rpw(:) *sterm(m+1)) 
        end do
        os(1,1,2:4,0) = pterml(:,0)
        os(1,2:4,1,0) = ptermk(:,0)
        os(2:4,1,1,0) = ptermj(:,0)
        ! OS recursion: Build (ss|pp), (sp|sp) and (sp|ps)
        fackl = (sterm(0:1) - poppq * sterm(1:2)) * pprs(zzcd)%hpm1
        facjl = sterm(1:2) * .5_dp * ooppq
        facjk = sterm(1:2) * .5_dp * ooppq
        do jj=1,3
           k=jj+1
           os(1,k,2:4,0:1) = (pprs(zzcd)%rap(jj) * pterml(:,0:1) + rqw(jj) * pterml(:,1:2)) 
           os(1,k,k,0:1) = os(1,k,k,0:1) + fackl
           os(k,1,2:4,0:1) = (pprs(zzab)%rbp(jj) * pterml(:,0:1) + rpw(jj) * pterml(:,1:2))
           os(k,1,k,0:1) = os(k,1,k,0:1) + facjl
           os(k,2:4,1,0:1) = (pprs(zzab)%rbp(jj) * ptermk(:,0:1) + rpw(jj) * ptermk(:,1:2))
           os(k,k,1,0:1) = os(k,k,1,0:1) + facjk
        end do
        ! Last step: build the (sp|pp) bit
        do jj=1,3
          k = jj + 1
          os(k,2:4,2:4,0) = (os(1,2:4,2:4,0) * pprs(zzab)%rbp(jj) + os(1,2:4,2:4,1) * rpw(jj))
          os(k,2:4,k,0) = os(k,2:4,k,0) + .5_dp * ooppq * ptermk(:,1)
          os(k,k,2:4,0) = os(k,k,2:4,0) + .5_dp * ooppq * pterml(:,1)
        end do
        osc(1,:,:) = osc(1,:,:) + os(1,:,:,0)
        osc(2:4,:,:) = osc(2:4,:,:) + os(2:4,:,:,0) * pprs(zzab)%djklb
    end do
    eslll(:,1,1) = eslll(:,1,1) + osc(:,1,1)
    eslll(:,1,2:4) = eslll(:,1,2:4) + pprs(zzcd)%djklb * osc(:,1,2:4)
    eslll(:,2:4,1) = eslll(:,2:4,1) + pprs(zzcd)%djkla * osc(:,2:4,1)
    eslll(:,2:4,2:4) = eslll(:,2:4,2:4) + pprs(zzcd)%djklab * osc(:,2:4,2:4)
end do

end subroutine i2e_slll



pure subroutine i2e_llll(ab,cd,ellll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version uses only O-S recursion

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: ellll(4,4,4,4)

integer(i4b) :: zzab, zzcd, m, jj, k
real(dp) :: ooppq, hooppq, qpq, poppq, qoppq, rpq2, fac1(3)
real(dp) :: bfac(0:4), osc(4,4,4,4), os(4,4,4,4,0:4), rap(3), rpw(3), rbp(3), rcq(3), rdq(3), rqw(3)
real(dp) :: wx(3)

! First assemble the [sx|sy] (x=s,p; y=s,p,d) integrals and contract them
! We use the matrix os(j1,j2,l1,l2,m) depending on the two angular momenta directions (0 = none,
! 1 = x, 2 = y, 3 = z) at b, the two at d, and the Boys order m.

ellll=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    osc=0._dp
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        hooppq = .5_dp * ooppq
        qoppq = pprs(zzcd)%pab * ooppq
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzab)%pab * qoppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rpw = Wx - pprs(zzab)%Px(:)
        rqw = Wx - pprs(zzcd)%Px(:)
        ! Build (ss|ss)^m, m=0,1,2,3,4
        call boys_n(4,qpq*rpq2,bfac)
        os(1,1,1,1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        ! Now build sssp, ssps, spss and psss, and so on up to pppp.
        !  By increasing angular momentum, these are the m-levels needed:
        !     pppp 0
        !     sppp 0, 1   ;  pspp, ppsp, ppps 0
        !     sspp 0, 1, 2   ;   ppss, spsp, spps 0, 1   ;   pssp, psps 0
        !     sssp 0, 1, 2, 3   ;   ssps, spss 0, 1, 2   ;   psss 0, 1 
        ! OS recursion: Build (ss|sp)^m, m=0,3
        do jj = 1,3
           k = jj+1
           os(1,1,1,k,0:3) = pprs(zzcd)%rbp(jj) * os(1,1,1,1,0:3) + rqw(jj) * os(1,1,1,1,1:4)
           os(1,1,k,1,0:2) = pprs(zzcd)%rap(jj) * os(1,1,1,1,0:2) + rqw(jj) * os(1,1,1,1,1:3)
           os(1,k,1,1,0:2) = pprs(zzab)%rbp(jj) * os(1,1,1,1,0:2) + rpw(jj) * os(1,1,1,1,1:3)
           os(k,1,1,1,0:1) = pprs(zzab)%rap(jj) * os(1,1,1,1,0:1) + rpw(jj) * os(1,1,1,1,1:2)
        end do
        ! OS recursion: Build (sp|sp)^m, m=0,1,2 and other s,s,p,p terms
        fac1 = hooppq * os(1,1,1,1,1:3)
        do jj = 1,3
           k = jj + 1
           os(1,k,1,2:4,0:1) = pprs(zzab)%rbp(jj) * os(1,1,1,2:4,0:1) + rpw(jj) * os(1,1,1,2:4,1:2)
           os(1,k,1,k,0:1) = os(1,k,1,k,0:1) + fac1(1:2)
           os(k,1,1,2:4,0) = pprs(zzab)%rap(jj) * os(1,1,1,2:4,0) + rpw(jj) * os(1,1,1,2:4,1)
           os(k,1,1,k,0) = os(k,1,1,k,0) + fac1(1)
           os(1,k,2:4,1,0:1) = pprs(zzab)%rbp(jj) * os(1,1,2:4,1,0:1) + rpw(jj) * os(1,1,2:4,1,1:2)
           os(1,k,k,1,0:1) = os(1,k,k,1,0:1) + fac1(1:2)
           os(k,1,2:4,1,0) = pprs(zzab)%rap(jj) * os(1,1,2:4,1,0) + rpw(jj) * os(1,1,2:4,1,1)
           os(k,1,k,1,0) = os(k,1,k,1,0) + fac1(1)
 
           os(1,1,k,2:4,0:2) = pprs(zzcd)%rap(jj) * os(1,1,1,2:4,0:2) + rqw(jj) * os(1,1,1,2:4,1:3)
           os(1,1,k,k,0:2) = os(1,1,k,k,0:2) + (os(1,1,1,1,0:2) - poppq * os(1,1,1,1,1:3)) * pprs(zzcd)%hpm1
 
           os(k,2:4,1,1,0:1) = pprs(zzab)%rap(jj) * os(1,2:4,1,1,0:1) + rpw(jj) * os(1,2:4,1,1,1:2)
           os(k,k,1,1,0:1) = os(k,k,1,1,0:1) + (os(1,1,1,1,0:1) - qoppq * os(1,1,1,1,1:2)) * pprs(zzab)%hpm1
        end do
        ! OS recursion: Build 4 different (sp|pp)^m, m=0,1 parts. Only need to build m=1 for sppp
        ! For this I need ssps and sssp as m=1 and 2, and psss and spss as m = 1
        !  Also sspp as m = 0, 1, and 2, and ppss as m = 0 and 1
        do jj=1,3
          k=jj+1
          os(1,k,2:4,2:4,0:1) = os(1,1,2:4,2:4,0:1) * pprs(zzab)%rbp(jj) + os(1,1,2:4,2:4,1:2) * rpw(jj)
          os(1,k,2:4,k,0:1) = os(1,k,2:4,k,0:1) + hooppq * os(1,1,2:4,1,1:2)
          os(1,k,k,2:4,0:1) = os(1,k,k,2:4,0:1) + hooppq * os(1,1,1,2:4,1:2)
          os(k,1,2:4,2:4,0) = os(1,1,2:4,2:4,0) * pprs(zzab)%rap(jj) + os(1,1,2:4,2:4,1) * rpw(jj)
          os(k,1,2:4,k,0) = os(k,1,2:4,k,0) + hooppq * os(1,1,2:4,1,1)
          os(k,1,k,2:4,0) = os(k,1,k,2:4,0) + hooppq * os(1,1,1,2:4,1)
          os(2:4,2:4,k,1,0) = os(2:4,2:4,1,1,0) * pprs(zzcd)%rap(jj) + os(2:4,2:4,1,1,1) * rqw(jj)
          os(k,2:4,k,1,0) = os(k,2:4,k,1,0) + hooppq * os(1,2:4,1,1,1)
          os(2:4,k,k,1,0) = os(2:4,k,k,1,0) + hooppq * os(2:4,1,1,1,1)
          os(2:4,2:4,1,k,0) = os(2:4,2:4,1,1,0) * pprs(zzcd)%rbp(jj) + os(2:4,2:4,1,1,1) * rqw(jj)
          os(k,2:4,1,k,0) = os(k,2:4,1,k,0) + hooppq * os(1,2:4,1,1,1)
          os(2:4,k,1,k,0) = os(2:4,k,1,k,0) + hooppq * os(2:4,1,1,1,1)
        end do
        ! Final recursion: The (pp|pp) part. Needs the m = 0 term for all sppp etc blocks, and m = 1 for sppp, sspp, spsp, spps
        do jj=1,3
          k=jj+1
          os(k,2:4,2:4,2:4,0) = os(1,2:4,2:4,2:4,0) * pprs(zzab)%rap(jj) + os(1,2:4,2:4,2:4,1) * rpw(jj)
          os(k,k,2:4,2:4,0) = os(k,k,2:4,2:4,0) + (os(1,1,2:4,2:4,0) - qoppq * os(1,1,2:4,2:4,1)) * pprs(zzab)%hpm1
          os(k,2:4,k,2:4,0) = os(k,2:4,k,2:4,0) + hooppq * os(1,2:4,1,2:4,1)
          os(k,2:4,2:4,k,0) = os(k,2:4,2:4,k,0) + hooppq * os(1,2:4,2:4,1,1)
        end do
        osc(:,:,1,1) = osc(:,:,1,1) + os(:,:,1,1,0)
        osc(:,:,1,2:4) = osc(:,:,1,2:4) + os(:,:,1,2:4,0) * pprs(zzcd)%djklb
        osc(:,:,2:4,1) = osc(:,:,2:4,1) + os(:,:,2:4,1,0) * pprs(zzcd)%djkla
        osc(:,:,2:4,2:4) = osc(:,:,2:4,2:4) + os(:,:,2:4,2:4,0) * pprs(zzcd)%djklab
    end do
    ellll(1,1,:,:) = ellll(1,1,:,:) + osc(1,1,:,:)
    ellll(1,2:4,:,:) = ellll(1,2:4,:,:) + osc(1,2:4,:,:) * pprs(zzab)%djklb
    ellll(2:4,1,:,:) = ellll(2:4,1,:,:) + osc(2:4,1,:,:) * pprs(zzab)%djkla
    ellll(2:4,2:4,:,:) = ellll(2:4,2:4,:,:) + osc(2:4,2:4,:,:) * pprs(zzab)%djklab
end do

end subroutine i2e_llll


end module s_sp_l_terms









