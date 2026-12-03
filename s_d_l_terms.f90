module s_d_l_terms
use constants
implicit none

! all terms with any of s, d or l (21), EXCEPT the terms with only s and l (no d) (6), so 15
! (ss|sd), (ss|dd), (sd|sd), (sd|dd), (dd|dd)
! (dd|dl), (dd|ll), (dl|dl), (dl|ll)
! (ss|dl), (sd|sl), (sd|dl), (sd|ll), (sl|dd), (sl|dl)

contains

pure subroutine i2e_sssd(ab,cd,esssd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esssd(5)

integer :: zzab, zzcd, m, lp1, l, lm1, jj, jrec
real(dp) :: ooppq, qpq, poppq, rpq2, afac, wx(3)
real(dp) :: bfac(0:2), os(10,0:2), osc(10), rqw(3)

osc=0._dp
do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_2(qpq*rpq2,bfac)
        os(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m=0,1
          os(2:4,m) = pprs(zzcd)%rbp(:) * os(1,m) + rqw(:) * os(1,m+1)
        end do
        afac = (os(1,0) - poppq * os(1,1)) * pprs(zzcd)%hpm1
        do lp1 = 5,10
          jrec = min1b(1,lp1)
          l = min1b(2,lp1)
          os(lp1,0) = os(l,0) * pprs(zzcd)%rbp(jrec) + os(l,1) * rqw(jrec)
          lm1 = minus1(jrec,l)
          if (lm1.eq.0) cycle
          os(lp1,0) = os(lp1,0) + afac
        end do
        osc = osc + os(:,0)
    end do
end do

do jj=1,5
  esssd(jj)=sum(matharmond(:,jj)*osc(5:10))
end do

return

end subroutine i2e_sssd


pure subroutine i2e_ssdd(ab,cd,essdd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: essdd(5,5)

integer :: zzab, zzcd, m, lp1, l, lm1
integer :: kp1, k, jj, kk, jrec
real(dp) :: ooppq, qpq, poppq, rpq2, afac(0:2), wx(3), matl(6,5)
real(dp) :: bfac(0:4), os(35,0:4), osc(35), rqw(3), hgp(10,35), rcd(3)

osc=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_n(4,qpq*rpq2,bfac)
        os(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m=0,3
           os(2:4,m) = pprs(zzcd)%rbp(:) * os(1,m) + rqw(:) * os(1,m+1)
        end do
        afac(0:2) = (os(1,0:2) - poppq * os(1,1:3)) * pprs(zzcd)%hpm1
        do lp1 = 5, 10
           jrec = min1b(1,lp1)
           l = min1b(2,lp1)
           os(lp1,0:2) = os(l,0:2) * pprs(zzcd)%rbp(jrec) + os(l,1:3) * rqw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           os(lp1,0:2) = os(lp1,0:2) + afac(0:2)
        end do
        do lp1 = 11, 20
           jrec = min1b(1,lp1)
           l = min1b(2,lp1)
           os(lp1,0:1) = os(l,0:1) * pprs(zzcd)%rbp(jrec) + os(l,1:2) * rqw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           os(lp1,0:1) = os(lp1,0:1) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * (os(lm1,0:1) - poppq * os(lm1,1:2))
        end do
        do lp1 = 21, 35
           jrec = min1b(1,lp1)
           l = min1b(2,lp1)
           os(lp1,0) = os(l,0) * pprs(zzcd)%rbp(jrec) + os(l,1) * rqw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           os(lp1,0) = os(lp1,0) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * (os(lm1,0) - poppq * os(lm1,1))
        end do
        osc = osc + os(:,0)
    end do
end do

hgp(1,5:35)=osc(5:35)
do l = 5, 20   ! covering (ss|sd) and (ss|sf), with lp1 also covering (ss|sg)
   do jj = 1, 3
      kp1 = plus1(jj,1)
      lp1 = plus1(jj,l)
      hgp(kp1,l) = hgp(1,lp1) + shprs(cd)%rab(jj) * hgp(1,l)
   end do
end do
! Now build the (ss|dd) 
do k = 2, 4
   do l = 5, 10
      do jj = 1, 3
         kp1 = plus1(jj,k)
         lp1 = plus1(jj,l)
         hgp(kp1,l) = hgp(k,lp1) + shprs(cd)%rab(jj) * hgp(k,l)
      end do
   end do
end do

! Finally do contraction to form spherical harmonics

do jj = 1, 6
   do kk = 1, 5
      matl(jj,kk) = sum(matharmond(:,kk) * hgp(jj+4,5:10))
   end do
end do
do jj = 1, 5
   do kk = 1, 5
      essdd(jj,kk) = sum(matharmond(:,jj) * matl(:,kk))
   end do
end do

end subroutine i2e_ssdd





pure subroutine i2e_sdsd(ab,cd,esdsd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esdsd(5,5)

integer :: j,l,jm1,lm1, lp1, jj, jp1, kk, jrec
integer :: zzab, zzcd, m
real(dp) :: ooppq, qpq, poppq, qoppq, rpq2, wx(3)
real(dp) :: bfac(0:4), os(10,10,0:4), rpw(3), rqw(3)
real(dp) :: afac(0:2), matl(6,5)
real(dp) :: osc(6,6)

! This routine uses O-S recursion

osc=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
       ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
       poppq = pprs(zzab)%pab * ooppq
       qoppq = pprs(zzcd)%pab * ooppq
       qpq = pprs(zzab)%pab * qoppq
       rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
       Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
       rpw = Wx - pprs(zzab)%Px(:)
       rqw = Wx - pprs(zzcd)%Px(:)
       call boys_n(4,qpq*rpq2,bfac)
       os(1,1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
       do m=0,3
          os(1,2:4,m) = pprs(zzcd)%rbp(:) * os(1,1,m) + rqw(:) * os(1,1,m+1)
       end do
       afac(0:2) = (os(1,1,0:2) - poppq * os(1,1,1:3)) * pprs(zzab)%hpm1
       do lp1 = 5, 10
          jrec = min1b(1,lp1)
          l = min1b(2,lp1)
          os(1,lp1,0:2) = os(1,l,0:2) * pprs(zzcd)%rbp(jrec) + os(1,l,1:3) * rqw(jrec)
          lm1 = minus1(jrec,l)
          if (lm1.eq.0) cycle
          os(1,lp1,0:2) = os(1,lp1,0:2) + afac(0:2)
       end do
       ! OS recursion: Build (sp|sd)^m, m=0,1
       do jj = 1, 3
          j = jj + 1
          os(j,1:10,0:1) = os(1,1:10,0:1) * pprs(zzab)%rbp(jj) + os(1,1:10,1:2) * rpw(jj)
          do l = 2, 10
             lm1 = minus1(jj,l)
             if (lm1.eq.0) cycle
             os(j,l,0:1) = os(j,l,0:1) + real(indexps(jj,l),dp) * os(1,lm1,1:2) * .5_dp * ooppq
          end do
       end do
       ! OS recursion: Build (sd|sd)^m, m=0
       do jp1 = 5, 10
          jrec = min1b(1,jp1)
          j = min1b(2,jp1)
          os(jp1,1:10,0) = os(j,1:10,0) * pprs(zzab)%rbp(jrec) + os(j,1:10,1) * rpw(jrec)
          jm1 = minus1s(jrec,j)
          if (jm1.ne.0) then
             os(jp1,1:10,0) = os(jp1,1:10,0) + pprs(zzab)%hpm1 * (os(jm1,:,0) - qoppq * os(jm1,:,1))
          end if
          do l = 5, 10
             lm1 = minus1(jrec,l)
             if (lm1.eq.0) cycle
             os(jp1,l,0) = os(jp1,l,0) + os(j,lm1,1) * .5_dp * ooppq * real(indexps(jrec,l),dp)
          end do
       end do
       osc = osc + os(5:10,5:10,0)
   end do
end do

! Finally do contraction to form spherical harmonics
! This is not very efficient but very simple

do jj = 1, 6
  do kk = 1, 5
    matl(jj,kk) = sum(matharmond(:,kk) * osc(jj,:))
  end do
end do
do jj = 1, 5
  do kk = 1, 5
    esdsd(jj,kk) = sum(matharmond(:,jj) * matl(:,kk))
  end do
end do

end subroutine i2e_sdsd



pure subroutine i2e_sddd(ab,cd,esddd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esddd(5,5,5)

integer :: j,l,jm1,lm1,lp1, k, kp1, bigL, jj, jp1, li, lf, jrec
integer :: za, zc, zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:6), osv(84,0:6),oset(10,84), rdq(3), rqw(3)
real(dp) :: osc(6,35), hgp(6,10,35), sdddc(6,6,6), tmpl(6,6,5), tmpkl(6,5,5)
real(dp) :: afac(0:4)
real(dp) :: wx(3), rab(3), rcd(3), delv(3)

! Use the VRR to make [ss|si] (l=6), then ET to make [sd|sg], then HRR

osc=0._dp
oset=0._dp
hgp=0._dp

do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
   do zzab = shprs(ab)%zz1, shprs(ab)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq
      qpq = pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(6,qpq*rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m=0,5
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m+1)
      end do
      afac(0:4) = (osv(1,0:4) - poppq * osv(1,1:5)) * pprs(zzcd)%hpm1
      do lp1 = 5, 10
         jrec = min1b(1,lp1)
         l = min1b(2,lp1)
         osv(lp1,0:4) = osv(l,0:4) * pprs(zzcd)%rbp(jrec) + osv(l,1:5) * rqw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1.eq.0) cycle
         osv(lp1,0:4) = osv(lp1,0:4) + afac(0:4)
      end do
      ! With my new notation, I can write a loop all the way up to (ss|si)
      lf = 10
      do bigL = 3, 6
         li = lf ; lf = li + (bigL+1) * (bigL+2) / 2  ! These go 10-20, 20-35, 35-56 and 56-84
         m = 6 - bigL
         do lp1 = li+1, lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m+1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * &
                  & (osv(lm1,0:m) - poppq * osv(lm1,1:m+1))
         end do
      end do
      qop = pprs(zzcd)%pab * pprs(zzab)%pm1
      delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      do l = 1, 56
         do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj+1
            oset(jp1,l) = -delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
         end do
      end do
      ! Then we assemble [sd|sd], [sd|sf] and [sd|sg] (g means up to 35)
      do l = 1, 35
         do jp1 = 5, 10
            jrec = min1b(1,jp1)
            j = min1b(2,jp1)
            lp1 = plus1(jrec,l) ! This will from 11 to 56
            jm1 = minus1s(jrec,j) ! This will be either 0 or 1
            lm1 = minus1(jrec,l) ! And this will go from 2 to 20
            oset(jp1,l) = -delv(jrec) * oset(j,l) - qop * oset(j,lp1)
            if (jm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l)
            end if
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + indexps(jrec,l) * pprs(zzab)%hpm1 * oset(j,lm1)
            end if
         end do
      end do
      osc = osc + oset(5:10,1:35)
   end do
end do

! Recursion eqs. in ket:
! (sd|dd) = (sd|pf) + (Di-Ci) * (sd|pd)
! (sd|pf) = (sd|sg) + (Di-Ci) * (sd|sf)
! (sd|pd) = (sd|sf) + (Di-Ci) * (sd|sd)
!   So the integrals I use as building blocks are (sd|sd), (sd|sf), and (sd|sg)

! Start by moving the (sg|sg) (ss|ss), (ss|sp), ...(ss|sg), (sp|ss) ... (sg,sg) integrals

hgp(:,1,1:35) = osc(:,1:35)
! Now build the (sd|pf) and (sd|pd)
do l = 5, 20
   do jj = 1, 3
      kp1 = jj+1
      lp1 = plus1(jj,l)
      hgp(:,kp1,l) = hgp(:,1,lp1) + shprs(cd)%rab(jj) * hgp(:,1,l)
   end do
end do
! Now build the (sd|dd) 
do kp1 = 5, 10
   do l = 5, 10
      jj = min1b(1,kp1)
      k = min1b(2,kp1)
      lp1=plus1(jj,l)
      hgp(:,kp1,l) = hgp(:,k,lp1) + shprs(cd)%rab(jj) * hgp(:,k,l)
   end do
end do

! Finally do contraction to form spherical harmonics, using temporary arrays tmp(6,6,6) and tmp2
sdddc = hgp(:,5:10,5:10)
do l = 1, 5
   do k = 1, 6
      do j = 1, 6
         tmpl(j,k,l) = sum(matharmond(:,l) * sdddc(j,k,:))
      end do
   end do
end do
do l = 1, 5
   do k = 1, 5
      do j = 1, 6
         tmpkl(j,k,l) = sum(matharmond(:,k) * tmpl(j,:,l))
      end do
   end do
end do
do l = 1, 5
   do k = 1, 5
      do j = 1, 5
         esddd(j,k,l) = sum(matharmond(:,j) * tmpkl(:,k,l))
      end do
   end do
end do

return
end subroutine i2e_sddd



pure subroutine i2e_dddd(ab,cd,edddd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: edddd(5,5,5,5)

integer :: j,l,jm1,lm1,li,lf, bigL, i, ip1, jj, jp1, k, kp1 , lp1
integer :: za, zc, zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, qop, delv(3), poppq, rpq2
real(dp) :: wx(3)
real(dp) :: bfac(0:8), osv(165,0:8),oset(35,165), rbp(3), rdq(3), rqw(3)
real(dp) :: osc(35,35), hgpk(5:35,10,5:35), hgpb(10,5:35,6,6), ddddc(6,6,6,6)
real(dp) :: afac(0:7), tmpl(6,6,6,5), tmpkl(6,6,5,5), tmpjkl(6,5,5,5)

osc=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq
      qpq = pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(8,qpq*rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m=0,7
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m+1)
      end do
      afac(0:6) = (osv(1,0:6) - poppq * osv(1,1:7)) * pprs(zzcd)%hpm1
      do lp1 = 5, 10
         jrec = min1b(1,lp1)
         l = min1b(2,lp1)
         osv(lp1,0:6) = osv(l,0:6) * pprs(zzcd)%rbp(jrec) + osv(l,1:7) * rqw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1.eq.0) cycle
         osv(lp1,0:6) = osv(lp1,0:6) + afac(0:6)
      end do
      ! With my new notation, I can write a loop all the way up to (ss|sk)
      lf = 10
      do bigL = 3, 8
         li = lf ; lf = li + (bigL + 1) * (bigL + 2) / 2
         m = 8 - bigL
         do lp1 = li+1, lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m+1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * &
                 & (osv(lm1,0:m) - poppq * osv(lm1,1:m+1))
         end do
      end do
      ! So now we have [ss|ss], [ss|sp] ... [ss|sk]; do the ET thing
      qop = pprs(zzcd)%pab * pprs(zzab)%pm1
      delv = -pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      ! Now build up the bra terms. For the HR, I need (sd|sd), (sd|sf), (sd|sg), (sf|sd), (sf|sf), (sf|sg), (sg|sd), (sg|sf), (sg|sg) 
      ! Equation (45) in Giese's HSERILib document becomes here:
      ! [sg|sg] = del_i* [sf|sg] -qop* [sf|sh] + n_i(g)*oo2p* [sf|sf] + n_i(p)*oo2p* [sd|sg]
      !   basically reguiring [sf|sf], [sf|sg], [sf|sh]
      ! Following eq. (45), Giese says we need [sp|sp] to [sp|sj], [sd|sd] to [sd|si], [sf|sf] to [sf|sh]
      ! This assembles [sp|ss] to [sp|sj]
      do l = 1, 120
         do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj + 1
            oset(jp1,l) = delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
         end do
      end do
      ! This assembles [sd|sp] to [sd|si]. It requires [sp|ss]
      do l = 1, 84
         do jp1 = 5, 10
            jrec = min1b(1,jp1)
            j = min1b(2,jp1)
            lp1 = plus1(jrec,l)
            jm1 = minus1(jrec,j)
            lm1 = minus1(jrec,l)
            oset(jp1,l) = delv(jrec) * oset(j,l) - qop * oset(j,lp1)
            if (jm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l)
            end if
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * oset(j,lm1)
            end if
         end do
      end do
      ! This assembles [sf|sd] to [sf|sh]. This requires among others [sd|sp]
      do l = 1, 56
         do jp1 = 11, 20
            jrec = min1b(1,jp1)
            j = min1b(2,jp1)
            lp1 = plus1(jrec,l)
            jm1 = minus1s(jrec,j)
            lm1 = minus1(jrec,l)
            oset(jp1,l) = delv(jrec) * oset(j,l) - qop * oset(j,lp1)
            if (jm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l)
            end if
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * oset(j,lm1)
            end if
         end do
      end do
      ! Finally we assemble [sg|sf] and [sg|sg] (h means up to 35). This requires among others [sf,sd]
      do l = 1, 35
         do jp1 = 21, 35
            jrec = min1b(1,jp1)
            j = min1b(2,jp1)
            lp1 = plus1(jrec,l)
            jm1 = minus1(jrec,j)
            lm1 = minus1(jrec,l)
            oset(jp1,l) = delv(jrec) * oset(j,l) - qop * oset(j,lp1)
            if (jm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l)
            end if
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * oset(j,lm1)
            end if
         end do
      end do
      osc = osc + oset(:,1:35)
   end do
end do

! So now we have (sp|sp) to (sp|sj), (sd|sd) to (sd|si), (sf|sf) to (sf|sh) and (sg|sg)

! For each of the bra and ket terms, the HRR becomes: (here for ket):
! |dd) = |pf) + (Di-Ci) * |pd)
! |pf) = |sg) + (Di-Ci) * |sf)
! |pd) = |sf) + (Di-Ci) * |sd)
! We need as input (sd|sd)*, (sd|sf)*, (sd|sg)*, (sf|sd), (sf|sf), (sf|sg), (sg|sd), (sg|sf), (sg|sg)

hgpk(5:35,1,5:35) = osc(5:35,5:35)
! Now build the (sx|pf) and (sx|pd)
do l =5, 20
   do jj = 1, 3
      kp1 = 1 + jj
      lp1 = plus1(jj,l)
      hgpk(5:35,kp1,l) = hgpk(5:35,1,lp1) + shprs(cd)%rab(jj) * hgpk(5:35,1,l)
   end do
end do
! Now build the (sx|dd) 
do kp1 = 5, 10
   do l = 5, 10
      jrec = min1b(1,kp1)
      k = min1b(2,kp1)
      lp1 = plus1(jrec,l)
      hgpk(5:35,kp1,l) = hgpk(5:35,k,lp1) + shprs(cd)%rab(jrec) * hgpk(5:35,k,l)
   end do
end do
! Now move the resulting (sd|dd), (sf|dd) and (sg|dd) ints
hgpb(1,5:35,:,:) = hgpk(5:35,5:10,5:10)
! Now build the (pf|dd) and (pd|dd)
do j = 5, 20
   do jj = 1, 3
      ip1 = 1 + jj
      jp1 = plus1(jj,j)
      hgpb(ip1,j,:,:) = hgpb(1,jp1,:,:) + shprs(ab)%rab(jj) * hgpb(1,j,:,:) 
   end do
end do
! Now build the (dd|dd) 
do ip1=5,10
   do j=5,10
      jrec = min1b(1,ip1)
      i = min1b(2,ip1)
      jp1 = plus1(jrec,j)
      hgpb(ip1,j,:,:) = hgpb(i,jp1,:,:) + shprs(ab)%rab(jrec) * hgpb(i,j,:,:) 
   end do
end do

! Finally do contraction to form spherical harmonics, using temporary arrays tmp(6,6,6,6) and tmp2
ddddc = hgpb(5:10,5:10,:,:)
do l = 1, 5
   do k = 1, 6
      do j = 1, 6
         do i = 1, 6
            tmpl(i,j,k,l) = sum(matharmond(:,l) * ddddc(i,j,k,:))
         end do
      end do
   end do
end do
do l = 1, 5
   do k = 1, 5
      do j = 1, 6
         do i = 1, 6
            tmpkl(i,j,k,l) = sum(matharmond(:,k)*tmpl(i,j,:,l))
         end do
      end do
   end do
end do
do l = 1, 5
   do k = 1, 5
      do j = 1, 5
         do i = 1, 6
            tmpjkl(i,j,k,l) = sum(matharmond(:,j) * tmpkl(i,:,k,l))
         end do
      end do
   end do
end do
do l = 1, 5
   do k = 1, 5
      do j = 1, 5
         do i = 1, 5
            edddd(i,j,k,l) = sum(matharmond(:,i) * tmpjkl(:,j,k,l))
         end do
      end do
   end do
end do

return
end subroutine i2e_dddd


pure subroutine i2e_dlll(ab,cd,edlll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: edlll(5,4,4,4)

integer :: j,l,jm1,lm1,li,lf, bigL, i, ip1, jj, jp1, k, kp1 , lp1
integer :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, poq, delv(3),qoppq, rpq2
real(dp) :: wx(3)
real(dp) :: bfac(0:5), osv(56,0:5),oset(56,10), rap(3), rpw(3)
real(dp) :: oshb(20,4,10), oshk(6,4,10,4), dlllc(6,4,4,4), oshbc(6,4,10)
real(dp) :: afac(0:3)

! This is my first try at doing the Giese thing - first build [ss|sk] (k has L  =  8)
!   then do electron transfer, then contract, then use the HGP HR

oshb = 0._dp
oshk = 0._dp
oset = 0._dp
dlllc = 0._dp

do zzcd = shprs(cd)%zz1,shprs(cd)%zzn
    oshbc = 0._dp
    do zzab = shprs(ab)%zz1,shprs(ab)%zzn
        ooppq = 1._dp/(pprs(zzab)%pab + pprs(zzcd)%pab)
        qoppq = pprs(zzcd)%pab * ooppq
        qpq = pprs(zzab)%pab * qoppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rpw = Wx - pprs(zzab)%Px(:)
        call boys_n(5,qpq*rpq2,bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        ! OS recursion: Build (ps|ss)^m, m = 0-4
        do m = 0,4
           osv(2:4,m) = pprs(zzab)%rap(:) * osv(1,m) + rpw(:) * osv(1,m+1)
        end do
        ! OS recursion: Build (ds|ss)^m, m = 0-3
        afac(0:3) = pprs(zzab)%hpm1 * (osv(1,0:3) - qoppq*osv(1,1:4))
        do lp1 = 5,10
          jrec = min1b(1,lp1)
          l = min1b(2,lp1)
          osv(lp1,0:3) = osv(l,0:3) * pprs(zzab)%rap(jrec) + osv(l,1:4) * rpw(jrec)
          lm1 = minus1(jrec,l)
          if (lm1.eq.0) cycle
          osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
        end do
        ! With my new notation, I can write a loop all the way up to (ss|sk)
        ! OS recursion: Build (hs|ss)
        lf = 10
        do bigL = 3, 5
           li = lf ; lf = li + (bigL+1) * (bigL+2) / 2
           m = 5 - bigL
           do lp1 = li+1,lf
              jrec = min1b(1,lp1)
              l = min1b(2,lp1)
              osv(lp1,0:m) = osv(l,0:m) * pprs(zzab)%rap(jrec) + osv(l,1:m+1)*rpw(jrec)
              lm1 = minus1(jrec,l)
              if (lm1.eq.0) cycle
              osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * &
                    & (osv(lm1,0:m) - qoppq * osv(lm1,1:m+1))
           end do
        end do
        poq = pprs(zzab)%pab * pprs(zzcd)%pm1
        delv = pprs(zzcd)%pm1 * (pprs(zzab)%zet_b * shprs(ab)%rab + pprs(zzcd)%zet_b * shprs(cd)%rab)
        oset(:,1) = osv(:,0)
        do l = 1,35
           do jj = 1,3
              lm1 = minus1(jj,l)
              lp1 = plus1(jj,l)
              jp1 = jj+1
              oset(l,jp1) = delv(jj)*oset(l,1) - poq*oset(lp1,1)
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + pprs(zzcd)%hpm1 * real(indexps(jj,l),dp) * oset(lm1,1)
              end if
           end do
        end do
        do l = 1,20
           do jp1 = 5,10
              jrec = min1b(1,jp1)
              j = min1b(2,jp1)
              lp1 = plus1(jrec,l)
              jm1 = minus1(jrec,j)
              lm1 = minus1(jrec,l)
              oset(l,jp1) = delv(jrec) * oset(l,j) - poq * oset(lp1,j)
              if (jm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp) * pprs(zzcd)%hpm1 * oset(l,jm1)
              end if
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp)* pprs(zzcd)%hpm1 * oset(lm1,j)
              end if
           end do
        end do
        oshb(:,1,:) = oset(1:20,:)
        do l = 5,10
           do jj = 1,3
              kp1 = 1+jj
              lp1 = plus1(jj,l)
              oshb(l,kp1,:) = oshb(lp1,1,:) - shprs(ab)%rab(jj) * oshb(l,1,:)
           end do
        end do
        oshbc(:,1,:) = oshbc(:,1,:) + oshb(5:10,1,:)
        oshbc(:,2:4,:) = oshbc(:,2:4,:) + oshb(5:10,2:4,:) * pprs(zzab)%djklb
    end do
    oshk(:,:,:,1) = oshbc
    do j = 1,4
       do jj = 1,3
          ip1 = 1+jj
          jp1 = plus1(jj,j)
          oshk(:,:,j,ip1) = oshk(:,:,jp1,1) - shprs(cd)%rab(jj) * oshk(:,:,j,1) 
       end do
    end do
    dlllc(:,:,1,1) = dlllc(:,:,1,1) + oshk(:,:,1,1)
    dlllc(:,:,2:4,1) = dlllc(:,:,2:4,1) + oshk(:,:,2:4,1) * pprs(zzcd)%djkla
    dlllc(:,:,1,2:4) = dlllc(:,:,1,2:4) + oshk(:,:,1,2:4) * pprs(zzcd)%djklb
    dlllc(:,:,2:4,2:4) = dlllc(:,:,2:4,2:4) + oshk(:,:,2:4,2:4) * pprs(zzcd)%djklab
end do

! Then recontract
do l = 1,4
  do k = 1,4
    do j = 1,4
      do i = 1,5
        edlll(i,j,k,l) = sum(matharmond(:,i)*dlllc(:,j,k,l))
      end do
    end do
  end do
end do

return
end subroutine i2e_dlll




pure subroutine i2e_ddll(ab,cd,eddll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: eddll(5,5,4,4)

integer :: j,l,jm1,lm1,li,lf, bigL, i, ip1, jj, jp1, k, kp1 , lp1
integer :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, poq, delv(3), qoppq, rpq2
real(dp) :: wx(3)
real(dp) :: bfac(0:6), osv(84,0:6),oset(84,10), rpw(3)
real(dp) :: oshb(35,10,10), oshk(6,6,10,4), ddllc(6,6,4,4)
real(dp) :: afac(0:4), tmpj(6,5,4,4)

ddllc = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn 
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp/(pprs(zzab)%pab + pprs(zzcd)%pab)
        qoppq = pprs(zzcd)%pab * ooppq
        qpq = pprs(zzab)%pab * qoppq
        rpq2 = sum((pprs(zzab)%Px(:)-pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rpw = Wx - pprs(zzab)%Px(:)
        call boys_n(6,qpq*rpq2,bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m = 0,5
          osv(2:4,m) = pprs(zzab)%rap(:)*osv(1,m)+rpw(:)*osv(1,m+1)
        end do
        ! OS recursion: Build (ss|sd)^m, m = 0-6
        afac(0:4) = pprs(zzab)%hpm1 * (osv(1,0:4) - qoppq * osv(1,1:5))
        do lp1 = 5, 10
          jrec = min1b(1,lp1)
          l = min1b(2,lp1)
          osv(lp1,0:4) = osv(l,0:4)*pprs(zzab)%rap(jrec)+osv(l,1:5)*rpw(jrec)
          lm1 = minus1(jrec,l)
          if (lm1.eq.0) cycle
          osv(lp1,0:4) = osv(lp1,0:4)+afac(0:4)
        end do
        ! OS recursion: Build (ss|sf)
        lf = 10
        do bigL = 3,6
          li = lf ; lf=li+(bigL+1)*(bigL+2)/2
          m = 6-bigL
          do lp1 = li+1,lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m)*pprs(zzab)%rap(jrec)+osv(l,1:m+1)*rpw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m)+real(indexps(jrec,l),dp)*pprs(zzab)%hpm1* &
                   & (osv(lm1,0:m)-qoppq*osv(lm1,1:m+1))
          end do
        end do
        poq = pprs(zzab)%pab * pprs(zzcd)%pm1
        delv = pprs(zzcd)%pm1 * (pprs(zzab)%zet_b * shprs(ab)%rab(:) + pprs(zzcd)%zet_b * shprs(cd)%rab(:))
        oset(:,1) = osv(:,0)
        ! Now build up the bra terms. For the HR, I need (sd|sd), (sd|sf), (sd|sg), (sf|sd), (sf|sf), (sf|sg), (sg|sd), (sg|sf), (sg|sg) 
        ! Equation (45) in Giese's HSERILib document becomes here:
        ! [sg|sg]  =  del_i* [sf|sg] -qop* [sf|sh] + n_i(g)*oo2p* [sf|sf] + n_i(p)*oo2p* [sd|sg]
        !   basically reguiring [sf|sf], [sf|sg], [sf|sh]
        ! Following eq. (45), Giese says we need [sp|sp] to [sp|sj], [sd|sd] to [sd|si], [sf|sf] to [sf|sh]
        ! This assembles [sp|ss] to [sp|sj]
        do l = 1,56
          do jj = 1,3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj+1
            oset(l,jp1) = delv(jj)*oset(l,1)-poq*oset(lp1,1)
            if (lm1.ne.0) then
              oset(l,jp1) = oset(l,jp1)+pprs(zzcd)%hpm1*real(indexps(jj,l),dp)*oset(lm1,1)
            end if
          end do
        end do
        ! This assembles [sd|sp] to [sd|si]. It requires [sp|ss]
        do l = 1,35
          do jp1 = 5,10
            jrec=min1b(1,jp1)
            j=min1b(2,jp1)
            lp1 = plus1(jrec,l)
            jm1 = minus1(jrec,j)
            lm1 = minus1(jrec,l)
            oset(l,jp1) = delv(jrec)*oset(l,j)-poq*oset(lp1,j)
            if (jm1.ne.0) then
              oset(l,jp1) = oset(l,jp1)+real(indexps(jrec,j),dp) * pprs(zzcd)%hpm1*oset(l,jm1)
            end if
            if (lm1.ne.0) then
              oset(l,jp1) = oset(l,jp1)+real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1*oset(lm1,j)
            end if
          end do
        end do
        oshb(:,1,:) = oset(1:35,:)
        do l = 5,20
          do jj = 1,3
            kp1 = 1+jj
            lp1 = plus1(jj,l)
            oshb(l,kp1,:) = oshb(lp1,1,:)-shprs(ab)%rab(jj)*oshb(l,1,:)
          end do
        end do
        ! Now build the (sx|dd) 
        do kp1 = 5,10
          do l = 5,10
            jrec=min1b(1,kp1)
            k=min1b(2,kp1)
            lp1 = plus1(jrec,l)
            oshb(l,kp1,:) = oshb(lp1,k,:)-shprs(ab)%rab(jrec)*oshb(l,k,:)
          end do
        end do
        oshk(:,:,:,1) = oshb(5:10,5:10,:)
        do j = 1,4
          do jj = 1,3
            ip1 = 1+jj
            jp1 = plus1(jj,j)
            oshk(:,:,j,ip1) = oshk(:,:,jp1,1)-shprs(cd)%rab(jj)*oshk(:,:,j,1) 
          end do
        end do
        ddllc(:,:,1,1) = ddllc(:,:,1,1) + oshk(:,:,1,1)
        ddllc(:,:,1,2:4) = ddllc(:,:,1,2:4) + oshk(:,:,1,2:4) * pprs(zzcd)%djklb
        ddllc(:,:,2:4,1) = ddllc(:,:,2:4,1) + oshk(:,:,2:4,1) * pprs(zzcd)%djkla
        ddllc(:,:,2:4,2:4) = ddllc(:,:,2:4,2:4) + oshk(:,:,2:4,2:4) * pprs(zzcd)%djklab
    end do
end do


! Then recontract
do l = 1,4
  do k = 1,4
    do j = 1,5
      do i = 1,6
        tmpj(i,j,k,l) = sum(matharmond(:,j)*ddllc(i,:,k,l))
      end do
    end do
  end do
end do
do l = 1,4
  do k = 1,4
    do j = 1,5
      do i = 1,5
        eddll(i,j,k,l) = sum(matharmond(:,i)*tmpj(:,j,k,l))
      end do
    end do
  end do
end do

return
end subroutine i2e_ddll


pure subroutine i2e_dldl(ab,cd,edldl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: edldl(5,4,5,4)

integer :: j,l,jm1,lm1,li,lf, bigL, i, ip1, jj, jp1, k, kp1 , lp1
integer :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, poq, delv(3), qoppq, rpq2
real(dp) :: wx(3)
real(dp) :: bfac(0:6), osv(84,0:6),oset(84,20), rpw(3)
real(dp) :: oshb(20,4,20), oshk(6,4,20,4), dldlc(6,4,6,4), dldl_kc(6,4,6,4)
real(dp) :: afac(0:4), tmpk(6,4,5,4)

! This is my first try at doing the Giese thing - first build [ss|sk] (k has L  =  8)
!   then do electron transfer, then contract, then use the HGP HR

dldlc = 0._dp ; oset = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    dldl_kc = 0._dp
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        qoppq = pprs(zzcd)%pab * ooppq
        qpq = pprs(zzab)%pab * qoppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rpw = Wx - pprs(zzab)%Px(:)
        ! Build (ss|ss)^m, m = 0,1,2,3,4,5,6,7,8
        call boys_n(6,qpq*rpq2,bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        ! OS recursion: Build (ss|sp)^m, m = 0-7
        do m = 0,5
           osv(2:4,m) = pprs(zzab)%rap(:) * osv(1,m) + rpw(:) * osv(1,m+1)
        end do
        ! OS recursion: Build (ss|sd)^m, m = 0-6
        afac(0:4) = pprs(zzab)%hpm1 * (osv(1,0:4) - qoppq * osv(1,1:5))
        do lp1 = 5, 10
           jrec = min1b(1,lp1)
           l = min1b(2,lp1)
           osv(lp1,0:4) = osv(l,0:4) * pprs(zzab)%rap(jrec) + osv(l,1:5) * rpw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           osv(lp1,0:4) = osv(lp1,0:4) + afac(0:4)
        end do
        ! With my new notation, I can write a loop all the way up to (ss|sk)
        ! OS recursion: Build (ss|sf)
        lf = 10
        do bigL = 3, 6
           li = lf ; lf = li+ (bigL + 1) * (bigL + 2) / 2
           m = 6 - bigL
           do lp1 = li + 1, lf
              jrec = min1b(1,lp1)
              l = min1b(2,lp1)
              osv(lp1,0:m) = osv(l,0:m) * pprs(zzab)%rap(jrec) + osv(l,1:m+1) * rpw(jrec)
              lm1 = minus1(jrec,l)
              if (lm1.eq.0) cycle
              osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * &
                    & (osv(lm1,0:m) - qoppq * osv(lm1,1:m+1))
           end do
        end do
        poq = pprs(zzab)%pab * pprs(zzcd)%pm1
        delv = pprs(zzcd)%pm1 * (pprs(zzab)%zet_b * shprs(ab)%rab(:) + pprs(zzcd)%zet_b * shprs(cd)%rab(:))
        oset(:,1) = osv(:,0)
        ! Now build up the bra terms. For the HR, I need (sd|sd), (sd|sf), (sf|sd), (sf|sf)
        do l = 1, 56 ! First make [sp|ss] to [sp|sh], using [ss|ss] to [ss|si]
           do jj = 1, 3
              lm1 = minus1(jj,l)
              lp1 = plus1(jj,l)
              jp1 = jj + 1
              oset(l,jp1) = delv(jj) * oset(l,1) - poq * oset(lp1,1)
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + pprs(zzcd)%hpm1 * real(indexps(jj,l),dp) * oset(lm1,1)
              end if
           end do
        end do
        ! This assembles [sd|ss] to [sd|sg]. It requires [sp|ss] - so this makes two of the targets, [sd|sd] and [sd|sf]
        do l = 1, 35
           do jp1 = 5, 10
              jrec = min1b(1,jp1)
              j = min1b(2,jp1)
              lp1 = plus1(jrec,l)
              jm1 = minus1(jrec,j)
              lm1 = minus1(jrec,l)
              oset(l,jp1) = delv(jrec)  *  oset(l,j)  -  poq  *  oset(lp1,j) ! This uses from [sp|ss] to [sp|sh]
              if (jm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp) * pprs(zzcd)%hpm1 * oset(l,jm1) ! And this uses [ss|ss] to [ss|sg]
              end if
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * oset(lm1,j) ! And this uses [sp|ss] to [ss|sf]
              end if
           end do
        end do
        ! This assembles [sf|sd] to [sf|sf]
        do l = 5, 20
           do jp1 = 11, 20
              jrec = min1b(1,jp1)
              j = min1b(2,jp1)
              lp1 = plus1(jrec,l)
              jm1 = minus1s(jrec,j)
              lm1 = minus1s(jrec,l)
              oset(l,jp1) = delv(jrec) * oset(l,j) - poq * oset(lp1,j)
              if (jm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp) * pprs(zzcd)%hpm1 * oset(l,jm1)
              end if
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * oset(lm1,j)
              end if
           end do
        end do
        oshb(:,1,:) = oset(1:20,:)
        do l = 5, 10
           do jj = 1, 3
              kp1 = 1 + jj
              lp1 = plus1(jj,l)
              oshb(l,kp1,:) = oshb(lp1,1,:) - shprs(ab)%rab(jj) * oshb(l,1,:)
           end do
        end do
        oshk(:,:,:,1) = oshb(5:10,:,:)
        do j = 5, 10
           do jj = 1, 3
              ip1 = 1 + jj
              jp1 = plus1(jj,j)
              oshk(:,:,j,ip1) = oshk(:,:,jp1,1) - shprs(cd)%rab(jj) * oshk(:,:,j,1) 
           end do
        end do
        dldl_kc(:,:,:,1) = dldl_kc(:,:,:,1) + oshk(:,:,5:10,1)
        dldl_kc(:,:,:,2:4) = dldl_kc(:,:,:,2:4) + oshk(:,:,5:10,2:4) * pprs(zzcd)%djklb
    end do
    dldlc(:,1,:,:) = dldlc(:,1,:,:) + dldl_kc(:,1,:,:)
    dldlc(:,2:4,:,:) = dldlc(:,2:4,:,:) + dldl_kc(:,2:4,:,:) * pprs(zzab)%djklb
end do

! Then recontract
do l = 1, 4
  do k = 1, 5
    do j = 1, 4
      do i = 1, 6
        tmpk(i,j,k,l) = sum(matharmond(:,k)*dldlc(i,j,:,l))
      end do
    end do
  end do
end do
do l = 1,4
  do k = 1,5
    do j = 1,4
      do i = 1,5
        edldl(i,j,k,l) = sum(matharmond(:,i)*tmpk(:,j,k,l))
      end do
    end do
  end do
end do

return
end subroutine i2e_dldl


pure subroutine i2e_dddl(ab,cd,edddl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: edddl(5,5,5,4)

integer :: j, l, jm1, lm1, li, lf, bigL, i, jj, jp1, k, kp1 , lp1
integer :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, poq, delv(3), qoppq, rpq2
real(dp) :: wx(3)
real(dp) :: bfac(0:7), osv(120,0:7),oset(120,20), rpw(3), osetc(35,20)
real(dp) :: hgpb(35,10,6,4), hgpkc(35,6,4), hgpk(35,20,4), dddlc(6,6,6,4)
real(dp) :: afac(0:5), tmpjk(6,5,5,4), tmpk(6,6,5,4)

! This is my first try at doing the Giese thing - first build [ss|sk] (k has L  =  8)
!   then do electron transfer, then contract, then use the HGP HR

hgpkc = 0._dp

do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
    osetc = 0._dp
    do zzab = shprs(ab)%zz1, shprs(ab)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        qoppq = pprs(zzcd)%pab * ooppq
        qpq = pprs(zzab)%pab * qoppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rpw = Wx - pprs(zzab)%Px(:)
        ! Build (ss|ss)^m, m = 0,1,2,3,4,5,6,7,8
        call boys_n(7,qpq*rpq2,bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m = 0,6
          osv(2:4,m) = pprs(zzab)%rap(:) * osv(1,m) + rpw(:) * osv(1,m+1)
        end do
        ! OS recursion: Build (ss|sd)^m, m = 0-6
        afac(0:5) = pprs(zzab)%hpm1 * (osv(1,0:5) - qoppq * osv(1,1:6))
        do lp1 = 5, 10
           jrec = min1b(1,lp1)
           l = min1b(2,lp1)
           osv(lp1,0:5) = osv(l,0:5) * pprs(zzab)%rap(jrec) + osv(l,1:6) * rpw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           osv(lp1,0:5) = osv(lp1,0:5) + afac(0:5)
        end do
        lf = 10
        do bigL = 3, 7
           li = lf ; lf = li + (bigL + 1) * (bigL + 2) / 2
           m = 7 - bigL
           do lp1 = li+1, lf
              jrec = min1b(1,lp1)
              l = min1b(2,lp1)
              osv(lp1,0:m) = osv(l,0:m) * pprs(zzab)%rap(jrec) + osv(l,1:m+1) * rpw(jrec)
              lm1 = minus1(jrec,l)
              if (lm1.eq.0) cycle
              osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * &
                    & (osv(lm1,0:m) - qoppq * osv(lm1,1:m+1))
           end do
        end do
        poq = pprs(zzab)%pab * pprs(zzcd)%pm1
        delv = pprs(zzcd)%pm1 * (pprs(zzab)%zet_b * shprs(ab)%rab(:) + pprs(zzcd)%zet_b * shprs(cd)%rab(:))
        oset(:,1) = osv(:,0)
        do l = 1, 84
           do jj = 1, 3
              lm1 = minus1(jj,l)
              lp1 = plus1(jj,l)
              jp1 = jj + 1
              oset(l,jp1) = delv(jj) * oset(l,1) - poq * oset(lp1,1)
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + pprs(zzcd)%hpm1 * real(indexps(jj,l),dp) * oset(lm1,1)
              end if
           end do
        end do
        ! This assembles [sd|sp] to [sd|si]. It requires [sp|ss]
        do l = 1,56
           do jp1 = 5,10
              jrec = min1b(1,jp1)
              j = min1b(2,jp1)
              lp1 = plus1(jrec,l)
              jm1 = minus1(jrec,j)
              lm1 = minus1(jrec,l)
              oset(l,jp1) = delv(jrec) * oset(l,j) - poq * oset(lp1,j)
              if (jm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp) * pprs(zzcd)%hpm1 * oset(l,jm1)
              end if
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * oset(lm1,j)
              end if
           end do
        end do
        ! This assembles [sf|sd] to [sf|sh]. This requires among others [sd|sp]
        do l = 1, 35
           do jp1 = 11,20
              jrec = min1b(1,jp1)
              j = min1b(2,jp1)
              lp1 = plus1(jrec,l)
              jm1 = minus1s(jrec,j)
              lm1 = minus1(jrec,l)
              oset(l,jp1) = delv(jrec) * oset(l,j) - poq * oset(lp1,j)
              if (jm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp) * pprs(zzcd)%hpm1 * oset(l,jm1)
              end if
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * oset(lm1,j)
              end if
           end do
        end do
        osetc = osetc + oset(1:35,:)
    end do
    hgpk(:,:,1) = osetc
    do l = 5, 10
      do jj = 1, 3
        kp1 = 1 + jj
        lp1 = plus1(jj,l)
        hgpk(:,l,kp1) = hgpk(:,lp1,1) - shprs(cd)%rab(jj) * hgpk(:,l,1)
      end do
    end do
    hgpkc(:,:,1) = hgpkc(:,:,1) + hgpk(:,5:10,1)
    hgpkc(:,:,2:4) = hgpkc(:,:,2:4) + hgpk(:,5:10,2:4) * pprs(zzcd)%djklb
end do

hgpb(:,1,:,:) = hgpkc
do l = 5,20
  do jj = 1,3
    kp1 = 1+jj
    lp1 = plus1(jj,l)
    hgpb(l,kp1,:,:) = hgpb(lp1,1,:,:) - shprs(ab)%rab(jj) * hgpb(l,1,:,:)
  end do
end do
do kp1 = 5,10
  do l = 5,10
    jrec = min1b(1,kp1)
    k = min1b(2,kp1)
    lp1 = plus1(jrec,l)
    hgpb(l,kp1,:,:) = hgpb(lp1,k,:,:) - shprs(ab)%rab(jrec) * hgpb(l,k,:,:)
  end do
end do

dddlc = hgpb(5:10,5:10,:,:)

! Then recontract
do l = 1,4
  do k = 1,5
    do j = 1,6
      do i = 1,6
        tmpk(i,j,k,l) = sum(matharmond(:,k)*dddlc(i,j,:,l))
      end do
    end do
  end do
end do
do l = 1,4
  do k = 1,5
    do j = 1,5
      do i = 1,6
        tmpjk(i,j,k,l) = sum(matharmond(:,j)*tmpk(i,:,k,l))
      end do
    end do
  end do
end do
do l = 1,4
  do k = 1,5
    do j = 1,5
      do i = 1,5
        edddl(i,j,k,l) = sum(matharmond(:,i)*tmpjk(:,j,k,l))
      end do
    end do
  end do
end do

return
end subroutine i2e_dddl




pure subroutine i2e_ssdl(ab,cd,essdl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: essdl(5,4)

integer :: zzab, zzcd, m
integer :: kp1, k, jj, kk, jrec, km1
real(dp) :: ooppq, qpq, poppq, rpq2, afac(0:1), wx(3)
real(dp) :: bfac(0:3), os(10,4,0:3), eterm(6,4),osc(6,4), rqw(3)

! First assemble the [ss|sx] (x = s,p,d) integrals and contract them

osc = 0._dp
do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
    eterm = 0._dp
    do zzab = shprs(ab)%zz1, shprs(ab)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_n(3,qpq*rpq2,bfac)
        os(1,1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        ! OS recursion: Build (ss|sp)^m, m = 0,1
        do m = 0, 2
           os(1,2:4,m) = pprs(zzcd)%rbp(:) * os(1,1,m) + rqw(:) * os(1,1,m+1)
        end do
        afac(0:1) = pprs(zzcd)%hpm1 * (os(1,1,0:1) - poppq * os(1,1,1:2))
        do jj = 1, 3
          kp1 = jj+1
          os(kp1,:,0:1) = pprs(zzcd)%rap(jj) * os(1,:,0:1) + rqw(jj) * os(1,:,1:2)
          os(kp1,kp1,0:1) = os(kp1,kp1,0:1) + afac(0:1)
        end do
        do kp1 = 5, 10
           jrec = min1b(1,kp1)
           k = min1b(2,kp1)
           os(kp1,:,0) = os(k,:,0) * pprs(zzcd)%rap(jrec) + os(k,:,1) * rqw(jrec)
           km1 = minus1(jrec,k)
           if (km1.ne.0) then
              os(kp1,:,0) = os(kp1,:,0) + pprs(zzcd)%hpm1 * (os(km1,:,0) - poppq * os(km1,:,1))
           end if
           os(kp1,jrec+1,0) = os(kp1,jrec+1,0) + pprs(zzcd)%hpm1 * (os(k,1,0) - poppq * os(k,1,1))
        end do
        eterm = eterm+os(5:10,:,0)
    end do
    osc(:,1) = osc(:,1) + eterm(:,1)
    osc(:,2:4) = osc(:,2:4) + eterm(:,2:4) * pprs(zzcd)%djklb
end do


! Finally do contraction to form spherical harmonics

do jj = 1, 5
   do kk = 1, 4
      essdl(jj,kk) = sum(matharmond(:,jj) * osc(:,kk))
   end do
end do

end subroutine i2e_ssdl





pure subroutine i2e_sdsl(ab,cd,esdsl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esdsl(5,4)

integer :: j, l, jm1, jj, jp1, kk, jrec
integer :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qoppq, rpq2, wx(3)
real(dp) :: bfac(0:3), os(10,4,0:3), rpw(3), rqw(3)
real(dp) :: afac(0:1)
real(dp) :: ketc(6,4), osc(6,4)

osc = 0._dp
do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
      ketc = 0._dp
      do zzab = shprs(ab)%zz1, shprs(ab)%zzn
            ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
            qoppq = pprs(zzcd)%pab * ooppq
            qpq = pprs(zzab)%pab * qoppq
            rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
            Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
            rpw = Wx - pprs(zzab)%Px(:)
            rqw = Wx - pprs(zzcd)%Px(:)
            call boys_n(3,qpq*rpq2,bfac)
            os(1,1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
            do m = 0,2
              os(1,2:4,m) = pprs(zzcd)%rbp(:) * os(1,1,m) + rqw(:) * os(1,1,m+1)
            end do
            afac = .5_dp * ooppq * os(1,1,1:2)
            do jj = 1, 3
              jp1 = jj+1
              os(jp1,:,0:1) = os(1,:,0:1) * pprs(zzab)%rbp(jj) + os(1,:,1:2) * rpw(jj)
              os(jp1,jp1,0:1) = os(jp1,jp1,0:1) + afac
            end do
            ! OS recursion: Build (sd|sl)
            do jp1 = 5, 10
              jrec = min1b(1,jp1)
              j = min1b(2,jp1)
              os(jp1,:,0) = pprs(zzab)%rbp(jrec) * os(j,:,0) + rpw(jrec) * os(j,:,1)
              jm1 = minus1s(jrec,j)
              if (jm1.ne.0) then
                os(jp1,:,0) = os(jp1,:,0) + pprs(zzab)%hpm1 * (os(jm1,:,0) - qoppq * os(jm1,:,1))
              end if
              l = jrec+1
              os(jp1,l,0) = os(jp1,l,0)+ .5_dp * ooppq * os(j,1,1)
            end do
            ketc = ketc + os(5:10,:,0)
      end do
      osc(:,1) = osc(:,1) + ketc(:,1)
      osc(:,2:4) = osc(:,2:4) + ketc(:,2:4) * pprs(zzcd)%djklb
end do

! Finally do contraction to form spherical harmonics
! This is not very efficient but very simple

do jj = 1,5
  do kk = 1,4
    esdsl(jj,kk) = sum(matharmond(:,jj)*osc(:,kk))
  end do
end do

end subroutine i2e_sdsl



pure subroutine i2e_sldl(ab,cd,esldl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esldl(4,5,4)

integer :: j,l,lm1,lp1, k, kp1, bigL, jj, jp1, li, lf, jrec
integer :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:4), osv(35,0:4),oset(4,35),osh(4,20,4), rqw(3)
real(dp) :: osc(4,6,4)
real(dp) :: afac(0:2)
real(dp) :: wx(3), delv(3)

! Use the VRR to make [ss|si] (l = 6), then ET to make [sd|sg], then HRR

osc = 0._dp
oset = 0._dp
osh = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_n(4,qpq*rpq2,bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m = 0,3
          osv(2:4,m) = pprs(zzcd)%rap(:) * osv(1,m) + rqw(:) * osv(1,m+1)
        end do
        afac(0:2) = (osv(1,0:2) - poppq * osv(1,1:3)) * pprs(zzcd)%hpm1
        do lp1 = 5,10
          jrec = min1b(1,lp1)
          l = min1b(2,lp1)
          osv(lp1,0:2) = osv(l,0:2)*pprs(zzcd)%rap(jrec)+osv(l,1:3)*rqw(jrec)
          lm1 = minus1(jrec,l)
          if (lm1.eq.0) cycle
          osv(lp1,0:2) = osv(lp1,0:2)+afac(0:2)
        end do
        ! With my new notation, I can write a loop all the way up to (ss|si)
        lf = 10
        do bigL = 3,4
          li = lf ; lf=li+(bigL+1)*(bigL+2)/2  ! These go 10-20, 20-35, 35-56
          m = 4-bigL
          do lp1 = li+1,lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m)*pprs(zzcd)%rap(jrec)+osv(l,1:m+1)*rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m)+real(indexps(jrec,l),dp)*pprs(zzcd)%hpm1* &
                   & (osv(lm1,0:m)-poppq*osv(lm1,1:m+1))
          end do
        end do
        qop = pprs(zzcd)%pab*pprs(zzab)%pm1
        delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) - pprs(zzcd)%zet_b*shprs(cd)%rab(:))
        oset(1,:) = osv(:,0)
        do l = 1,20
          do jj = 1,3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj+1
            oset(jp1,l) = -delv(jj)*oset(1,l)-qop*oset(1,lp1)
            if (lm1.ne.0) then
              oset(jp1,l) = oset(jp1,l)+pprs(zzab)%hpm1*real(indexps(jj,l),dp)*oset(1,lm1)
            end if
            oset(jp1,l) = oset(jp1,l)*pprs(zzab)%djklb
          end do
        end do
        ! Now use HRR, (sx|dp) = (sx|fs)+rdc*(sx|ds)
        osh(:,:,1) = oset(:,1:20)
        do k = 5,10
          do jj = 1,3
            lp1 = jj+1
            kp1 = plus1(jj,k)
            osh(:,k,lp1) = pprs(zzcd)%djklb * (osh(:,kp1,1) - shprs(cd)%rab(jj)*osh(:,k,1))
          end do
        end do
        osc = osc+osh(:,5:10,:)
    end do
end do

do l = 1,4
  do k = 1,5
    do j = 1,4
      esldl(j,k,l) = sum(matharmond(:,k)*osc(j,:,l))
    end do
  end do
end do

return
end subroutine i2e_sldl


pure subroutine i2e_sdll(ab,cd,esdll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esdll(5,4,4)

integer :: j,l,jm1,ip1, k, bigL, jj, jp1, li, lf, lp1, lm1
integer :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:4), osv(35,0:4),oset(10,35), rqw(3)
real(dp) :: osh(6,4,10), osc(6,4,4), osctmp(6,4,4)
real(dp) :: afac(0:2)
real(dp) :: wx(3), delv(3)

! Use the VRR to make [ss|si] (l = 6), then ET to make [sd|sg], then HRR

osh = 0._dp
oset = 0._dp
osc = 0._dp

do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
    osctmp = 0._dp
    do zzab = shprs(ab)%zz1, shprs(ab)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_n(4,qpq*rpq2,bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m = 0,3
          osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m+1)
        end do
        ! OS recursion: Build (ss|sd)^m, m = 0-4
        afac(0:2) = (osv(1,0:2) - poppq * osv(1,1:3)) * pprs(zzcd)%hpm1
        do lp1 = 5,10
          l = min1b(2,lp1)
          jrec = min1b(1,lp1)
          osv(lp1,0:2) = osv(l,0:2) * pprs(zzcd)%rbp(jrec) + osv(l,1:3) * rqw(jrec)
          lm1 = minus1(jrec,l)
          if (lm1.eq.0) cycle
          osv(lp1,0:2) = osv(lp1,0:2) + afac(0:2)
        end do
        ! With my new notation, I can write a loop all the way up to (ss|si)
        lf = 10
        do bigL = 3,4
          li = lf ; lf=li+(bigL+1)*(bigL+2)/2  ! These go 10-20, 20-35, 35-56
          m = 4-bigL
          do lp1 = li+1,lf
            l = min1b(2,lp1)
            jrec = min1b(1,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m+1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m+1))
          end do
        end do
        qop = pprs(zzcd)%pab * pprs(zzab)%pm1
        delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + pprs(zzcd)%zet_a * shprs(cd)%rab(:))
        oset(1,:) = osv(:,0)
        do l = 1,20
          do jj = 1,3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj+1
            oset(jp1,l) = -delv(jj)*oset(1,l)-qop*oset(1,lp1)
            if (lm1.ne.0) then
              oset(jp1,l) = oset(jp1,l)+pprs(zzab)%hpm1*real(indexps(jj,l),dp)*oset(1,lm1)
            end if
          end do
        end do
        do l = 1,10
          do jp1 = 5,10
            jrec = min1b(1,jp1)
            j = min1b(2,jp1)
            lp1 = plus1(jrec,l) ! This will from 11 to 56
            jm1 = minus1s(jrec,j) ! This will be either 0 or 1
            lm1 = minus1(jrec,l) ! And this will go from 2 to 20
            oset(jp1,l) = -delv(jrec)*oset(j,l)-qop*oset(j,lp1)
            if (jm1.ne.0) then
              oset(jp1,l) = oset(jp1,l)+real(indexps(jrec,j),dp) * pprs(zzab)%hpm1*oset(jm1,l)
            end if
            if (lm1.ne.0) then
              oset(jp1,l) = oset(jp1,l)+ real(indexps(jrec,l),dp) * pprs(zzab)%hpm1*oset(j,lm1)
            end if
          end do
        end do
        osh(:,1,:) = oset(5:10,1:10)
        do j = 1,4
          do jj = 1,3
            ip1 = jj+1
            jp1 = plus1(jj,j)
            osh(:,ip1,j) = osh(:,1,jp1)+shprs(cd)%rab(jj)*osh(:,1,j)
          end do
        end do
        osctmp = osctmp + osh(:,:,1:4) 
    end do
    osc(:,1,1) = osc(:,1,1) + osctmp(:,1,1)
    osc(:,2:4,1) = osc(:,2:4,1) + osctmp(:,2:4,1) * pprs(zzcd)%djkla
    osc(:,1,2:4) = osc(:,1,2:4) + osctmp(:,1,2:4) * pprs(zzcd)%djklb
    osc(:,2:4,2:4) = osc(:,2:4,2:4) + osctmp(:,2:4,2:4) * pprs(zzcd)%djklab
end do


! Finally do contraction to form spherical harmonics, using temporary arrays tmp(6,6,6) and tmp2
! This is not very efficient but very simple
!First take only the Cartesians:

do l = 1,4
  do k = 1,4
    do j = 1,5
      esdll(j,k,l) = sum(matharmond(:,j)*osc(:,k,l))
    end do
  end do
end do

return
end subroutine i2e_sdll



pure subroutine i2e_sldd(ab,cd,esldd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esldd(4,5,5)

integer :: j,l, lm1,lp1, k, kp1, bigL, jj, jp1, li, lf, jrec
integer :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:5), osv(56,0:5),oset(4,56), rqw(3)
real(dp) :: osc(4,35), hgp(4,10,35), slddc(4,6,6), tmpl(4,6,5)
real(dp) :: afac(0:3)
real(dp) :: wx(3), delv(3)

! Use the VRR to make [ss|si] (l = 6), then ET to make [sd|sg], then HRR

osc = 0._dp
oset = 0._dp
hgp = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_n(5,qpq*rpq2,bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m = 0,4
          osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m+1)
        end do
        afac(0:3) = (osv(1,0:3) - poppq * osv(1,1:4)) * pprs(zzcd)%hpm1
        do lp1 = 5, 10
          jrec = min1b(1,lp1)
          l = min1b(2,lp1)
          osv(lp1,0:3) = osv(l,0:3) * pprs(zzcd)%rbp(jrec) + osv(l,1:4) * rqw(jrec)
          lm1 = minus1(jrec,l)
          if (lm1.eq.0) cycle
          osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
        end do
        ! With my new notation, I can write a loop all the way up to (ss|si)
        lf = 10
        do bigL = 3, 5
          li = lf ; lf = li + (bigL+1) * (bigL+2) / 2  ! These go 10-20, 20-35, 35-56
          m = 5 - bigL
          do lp1 = li+1, lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m+1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m+1))
          end do
        end do
        qop = pprs(zzcd)%pab * pprs(zzab)%pm1
        delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + pprs(zzcd)%zet_a * shprs(cd)%rab(:))
        oset(1,:) = osv(:,0)
        do l = 1,35
          do jj = 1,3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj+1
            oset(jp1,l) = -delv(jj)*oset(1,l)-qop*oset(1,lp1)
            if (lm1.ne.0) then
              oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
          end do
        end do
        osc(1,:) = osc(1,:) + oset(1,1:35)
        osc(2:4,:) = osc(2:4,:) + oset(2:4,1:35) * pprs(zzab)%djklb
    end do
end do

hgp(:,1,1:35)  =  osc(:,1:35)
do l = 5,20
  do jj = 1,3
    kp1 = jj+1
    lp1 = plus1(jj,l)
    hgp(:,kp1,l) = hgp(:,1,lp1)+shprs(cd)%rab(jj)*hgp(:,1,l)
  end do
end do
do kp1 = 5,10
  do l = 5,10
    jrec=min1b(1,kp1)
    k=min1b(2,kp1)
    lp1 = plus1(jrec,l)
    hgp(:,kp1,l) = hgp(:,k,lp1)+shprs(cd)%rab(jrec)*hgp(:,k,l)
  end do
end do


! Finally do contraction to form spherical harmonics, using temporary arrays tmp(6,6,6) and tmp2
! This is not very efficient but very simple
!First take only the Cartesians:
slddc = hgp(:,5:10,5:10)

do l = 1,5
  do k = 1,6
    do j = 1,4
      tmpl(j,k,l) = sum(matharmond(:,l)*slddc(j,k,:))
    end do
  end do
end do
do l = 1,5
  do k = 1,5
    do j = 1,4
      esldd(j,k,l) = sum(matharmond(:,k)*tmpl(j,:,l))
    end do
  end do
end do

return
end subroutine i2e_sldd




pure subroutine i2e_sddl(ab,cd,esddl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esddl(5,5,4)

integer :: j,l,jm1,lm1,lp1, k, kp1, bigL, jj, jp1, li, lf, jrec
integer :: za, zc, zd, zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:5), osv(56,0:5),oset(10,56), rqw(3)
real(dp) :: osh(6,20,4), sddlc(6,6,4), tmpl(6,5,4)
real(dp) :: afac(0:3)
real(dp) :: wx(3), delv(3)

! Use the VRR to make [ss|si] (l = 6), then ET to make [sd|sg], then HRR

sddlc = 0._dp
oset = 0._dp
osh = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_n(5,qpq*rpq2,bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m = 0,4
          osv(2:4,m) = pprs(zzcd)%rap(:) * osv(1,m) + rqw(:) * osv(1,m+1)
        end do
        ! OS recursion: Build (ss|sd)^m, m = 0-4
        afac(0:3) = (osv(1,0:3) - poppq * osv(1,1:4)) * pprs(zzcd)%hpm1
        do lp1 = 5,10
          jrec = min1b(1,lp1)
          l = min1b(2,lp1)
          osv(lp1,0:3) = osv(l,0:3) * pprs(zzcd)%rap(jrec) + osv(l,1:4) * rqw(jrec)
          lm1 = minus1(jrec,l)
          if (lm1.eq.0) cycle
          osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
        end do
        ! With my new notation, I can write a loop all the way up to (ss|si)
        lf = 10
        do bigL = 3, 5
          li = lf ; lf = li + (bigL+1) * (bigL+2) / 2  ! These go 10-20, 20-35, 35-56 and 56-84
          m = 5 - bigL
          do lp1 = li+1, lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rap(jrec) + osv(l,1:m+1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m+1))
          end do
        end do
        qop = pprs(zzcd)%pab * pprs(zzab)%pm1
        delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) - pprs(zzcd)%zet_b * shprs(cd)%rab(:))
        oset(1,:) = osv(:,0)
        do l = 1, 35
          do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj+1
            oset(jp1,l) = -delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1.ne.0) then
              oset(jp1,l) = oset(jp1,l)+ pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
          end do
        end do
        ! Then we assemble [sd|sd], [sd|sf] and [sd|sg] (g means up to 35)
        do l = 1,20
          do jp1 = 5,10
            jrec = min1b(1,jp1)
            j = min1b(2,jp1)
            lp1 = plus1(jrec,l) ! This will from 11 to 56
            jm1 = minus1s(jrec,j) ! This will be either 0 or 1
            lm1 = minus1(jrec,l) ! And this will go from 2 to 20
            oset(jp1,l) = -delv(jrec) * oset(j,l) - qop * oset(j,lp1)
            if (jm1.ne.0) then
              oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l)
            end if
            if (lm1.ne.0) then
              oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * oset(j,lm1)
            end if
          end do
        end do
        osh(:,:,1) = oset(5:10,1:20)
        do k = 5,10
          do jj = 1,3
            lp1 = jj+1
            kp1 = plus1(jj,k)
            osh(:,k,lp1) = osh(:,kp1,1) - shprs(cd)%rab(jj) * osh(:,k,1)
          end do
        end do
        sddlc(:,:,1) = sddlc(:,:,1) + osh(:,5:10,1)
        sddlc(:,:,2:4) = sddlc(:,:,2:4) + osh(:,5:10,2:4) * pprs(zzcd)%djklb
    end do
end do


do l = 1,4
  do k = 1,5
    do j = 1,6
      tmpl(j,k,l) = sum(matharmond(:,k)*sddlc(j,:,l))
    end do
  end do
end do
do l = 1,4
  do k = 1,5
    do j = 1,5
      esddl(j,k,l) = sum(matharmond(:,j)*tmpl(:,k,l))
    end do
  end do
end do

return
end subroutine i2e_sddl

end module s_d_l_terms

