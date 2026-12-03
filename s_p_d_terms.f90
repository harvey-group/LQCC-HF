module s_p_d_terms
use constants
implicit none

! terms with s, p, and d (21) - but NOT those with only s & p (6) or only s & d (another 5), so 10.
! (ss|pd), (sp|sd), (sp|pd), (sp|dd), (sd|pp), (sd|pd), (pp|pd), (pp|dd), (pd|pd), (pd|dd)

contains


pure subroutine i2e_sspd(ab,cd,esspd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version exploits the horizontal relation, eq. 18 of HG & P 1988

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: esspd(3,5)

integer(i4b) :: zzab, zzcd, m, lp1, l, lm1
integer(i4b) :: kp1, jj, kk, jrec
real(dp) :: ooppq, qpq, poppq, rpq2, afac(0:1), wx(3)
real(dp) :: bfac(0:3), os(20,0:3), osc(20), rqw(3), hgp(4,20)

! First assemble the [ss|sx] (x=s,p,d) integrals and contract them

osc=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzcd)%pab * poppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_n(3,qpq * rpq2,bfac)
        os(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m = 0,2
           os(2:4,m) = pprs(zzcd)%rbp(:) * os(1,m) + rqw(:) * os(1,m + 1)
        end do
        afac(0:1) = (os(1,0:1) - poppq * os(1,1:2)) * pprs(zzcd)%hpm1
        do lp1 = 5, 10
           jrec = min1b(1,lp1)
           l = min1b(2,lp1)
           os(lp1,0:1) = os(l,0:1) * pprs(zzcd)%rbp(jrec) + os(l,1:2) * rqw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           os(lp1,0:1) = os(lp1,0:1) + afac(0:1)
        end do
        do lp1 = 11,20
           jrec = min1b(1,lp1)
           l = min1b(2,lp1)
           os(lp1,0) = os(l,0) * pprs(zzcd)%rbp(jrec) + os(l,1) * rqw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           os(lp1,0) = os(lp1,0) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 &
                       & * (os(lm1,0) - poppq * os(lm1,1))
        end do
        osc = osc + os(:,0)
    end do
end do

hgp(1,:) = osc
do l = 5,10   ! covering (ss|sd) and (ss|sf), with lp1 also covering (ss|sg)
   do jj = 1,3
      kp1 = jj + 1
      lp1 = plus1(jj,l)
      hgp(kp1,l) = hgp(1,lp1) + shprs(cd)%rab(jj) * hgp(1,l)
   end do
end do

! Finally do contraction to form spherical harmonics

do jj = 1,3
   do kk = 1,5
      esspd(jj,kk) = sum(matharmond(:,kk) * hgp(jj + 1,5:10))
   end do
end do

end subroutine i2e_sspd


pure subroutine i2e_spsd(ab,cd,espsd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: espsd(3,5)

integer(i4b) :: j,l,lm1, lp1, jj, kk, jrec
integer(i4b) :: zzab, zzcd, m
real(dp) :: ooppq, qpq, poppq, rpq2, wx(3)
real(dp) :: bfac(0:3), os(4,10,0:3), rpw(3), rqw(3)
real(dp) :: afac(0:1)
real(dp) :: osc(3,6)

! This routine uses O - S recursion

osc = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd =  shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab  +  pprs(zzcd)%pab)
      poppq  =  pprs(zzab)%pab  *  ooppq
      qpq =  pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))** 2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rpw = Wx - pprs(zzab)%Px(:)
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(3,qpq * rpq2,bfac)
      os(1,1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      ! OS recursion: Build (ss|sp)^m, m = 0,3
      do m = 0,2
         os(1,2:4,m) = pprs(zzcd)%rbp(:) * os(1,1,m) + rqw(:) * os(1,1,m + 1)
      end do
      ! OS recursion: Build (ss|sd)^m, m = 0,1,2
      afac(0:1) = (os(1,1,0:1) - poppq * os(1,1,1:2)) * pprs(zzab)%hpm1
      do lp1 = 5, 10
         jrec = min1b(1,lp1)
         l = min1b(2,lp1)
         os(1,lp1,0:1) = os(1,l,0:1) * pprs(zzcd)%rbp(jrec) + os(1,l,1:2) * rqw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1.eq.0) cycle
         os(1,lp1,0:1) = os(1,lp1,0:1) + afac(0:1)
      end do
      ! OS recursion: Build (sp|sd)^m, m = 0,1
      do jj = 1, 3
         j = jj + 1
         os(j,1:10,0) = os(1,1:10,0) * pprs(zzab)%rbp(jj) + os(1,1:10,1) * rpw(jj)
         do l = 2, 10
            lm1 = minus1(jj,l)
            if (lm1.eq.0) cycle
            os(j,l,0) = os(j,l,0) + real(indexps(jj,l),dp) * os(1,lm1,1) * .5_dp * ooppq
        end do
      end do
      osc = osc + os(2:4,5:10,0)
   end do
end do

! Finally do contraction to form spherical harmonics
! This is not very efficient but very simple

do jj = 1,3
  do kk = 1,5
    espsd(jj,kk) = sum(matharmond(:,kk) * osc(jj,:))
  end do
end do

end subroutine i2e_spsd



pure subroutine i2e_sppd(ab,cd,esppd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: esppd(3,3,5)

integer(i4b) :: j,l, lm1,lp1, k, kp1, bigL, jj, jp1, li, lf, jrec
integer(i4b) :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:4), osv(35,0:4),oset(4,35), rqw(3)
real(dp) :: osc(3,20), hgp(3,4,20), sppdc(3,3,6)
real(dp) :: afac(0:2)
real(dp) :: wx(3), delv(3)

osc = 0._dp
oset = 0._dp
hgp = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd =  shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab  +  pprs(zzcd)%pab)
      poppq  =  pprs(zzab)%pab * ooppq
      qpq =  pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:)) ** 2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(4,qpq * rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0,3
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m + 1)
      end do
      afac(0:2) = (osv(1,0:2) - poppq * osv(1,1:3)) * pprs(zzcd)%hpm1
      do lp1 = 5, 10
         jrec = min1b(1,lp1)
         l = min1b(2,lp1)
         osv(lp1,0:2) = osv(l,0:2) * pprs(zzcd)%rbp(jrec) + osv(l,1:3) * rqw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1.eq.0) cycle
         osv(lp1,0:2) = osv(lp1,0:2) + afac(0:2)
      end do
      ! With my new notation, I can write a loop all the way up to (ss|si)
      lf = 10
      do bigL = 3,4
         li = lf ; lf=li + (bigL + 1) * (bigL + 2)/2  ! These go 10 - 20, 20 - 35, 35 - 56
         m = 4 - bigL
         do lp1 = li + 1, lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m + 1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m + 1))
         end do
      end do
      qop =  pprs(zzcd)%pab * pprs(zzab)%pm1
      delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      do l = 1, 20
         do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj + 1
            oset(jp1,l) =  -delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
         end do
      end do
      osc = osc + oset(2:4,1:20)
   end do
end do

hgp(:,1,1:20)  =  osc(:,1:20)
! Build the (sp|pd)
do l = 5, 10
   do jj = 1, 3
      kp1 = jj + 1
      lp1 = plus1(jj,l)
      hgp(:,kp1,l) = hgp(:,1,lp1) + shprs(cd)%rab(jj) * hgp(:,1,l)
   end do
end do

sppdc = hgp(:,2:4,5:10)
do l = 1, 5
   do k = 1, 3
      do j = 1, 3
         esppd(j,k,l) = sum(matharmond(:,l) * sppdc(j,k,:))
      end do
   end do
end do

return
end subroutine i2e_sppd


pure subroutine i2e_sdpp(ab,cd,esdpp)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: esdpp(5,3,3)

integer(i4b) :: j,l,jm1,ip1, k, bigL, jj, jp1, li, lf, lp1, lm1
integer(i4b) :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:4), osv(35,0:4),oset(10,35), rqw(3)
real(dp) :: osc(10,10), hgp(6,4,10), sdppc(6,3,3)
real(dp) :: afac(0:2)
real(dp) :: wx(3), delv(3)

! Use the VRR to make [ss|si] (l = 6), then ET to make [sd|sg], then HRR

osc = 0._dp
oset = 0._dp
hgp = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd =  shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq  =  pprs(zzab)%pab  *  ooppq
      qpq =  pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:)) ** 2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(4,qpq * rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0,3
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m + 1)
      end do
      ! OS recursion: Build (ss|sd)^m, m = 0 - 4
      afac(0:2) = (osv(1,0:2) - poppq * osv(1,1:3)) * pprs(zzcd)%hpm1
      do lp1 = 5, 10
         l = min1b(2,lp1)
         jrec = min1b(1,lp1)
         osv(lp1,0:2) = osv(l,0:2) * pprs(zzcd)%rbp(jrec) + osv(l,1:3) * rqw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1.eq.0) cycle
         osv(lp1,0:2) = osv(lp1,0:2) + afac(0:2)
      end do
      ! With my new notation, I can write a loop all the way up to (ss|si)
      lf = 10
      do bigL = 3, 4
         li = lf ; lf = li + (bigL + 1) * (bigL + 2)/2  ! These go 10 - 20, 20 - 35, 35 - 56
         m = 4 - bigL
         do lp1 = li + 1, lf
            l = min1b(2,lp1)
            jrec = min1b(1,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m + 1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                  & (osv(lm1,0:m) - poppq * osv(lm1,1:m + 1))
         end do
      end do
      qop =  pprs(zzcd)%pab * pprs(zzab)%pm1
      delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + &
                 & pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      do l = 1, 20
         do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj + 1
            oset(jp1,l) =  - delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
         end do
      end do
      do l = 1, 10
         do jp1 = 5, 10
            j = min1b(2,jp1) ! This will range from 2 to 4
            jrec = min1b(1,jp1) ! This will range from 2 to 4
            lp1 = plus1(jrec,l) ! This will from 11 to 56
            jm1 = minus1s(jrec,j) ! This will be either 0 or 1
            lm1 = minus1(jrec,l) ! And this will go from 2 to 20
            oset(jp1,l) =  - delv(jrec) * oset(j,l) - qop * oset(j,lp1)
            if (jm1.ne.0) then
                oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l)
            end if
            if (lm1.ne.0) then
                oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * oset(j,lm1)
            end if
         end do
      end do
      osc = osc + oset(:,1:10)
   end do
end do

hgp(:,1,:)  =  osc(5:10,:)
do j = 2,4
   do jj = 1,3
      ip1 = jj + 1
      jp1 = plus1(jj,j)
      hgp(:,ip1,j) = hgp(:,1,jp1) + shprs(cd)%rab(jj) * hgp(:,1,j)
   end do
end do

sdppc = hgp(:,2:4,2:4)

do l = 1,3
   do k = 1,3
      do j = 1,5
         esdpp(j,k,l) = sum(matharmond(:,j) * sdppc(:,k,l))
      end do
   end do
end do

return
end subroutine i2e_sdpp


pure subroutine i2e_spdd(ab,cd,espdd)
use constants ; use molprops ; use boys; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: espdd(3,5,5)

integer(i4b) :: j, l, lm1, lp1, k, kp1, bigL, jj, jp1, li, lf, jrec
integer(i4b) :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:5), osv(56,0:5), oset(4,56), rqw(3)
real(dp) :: osc(3,35), hgp(3,10,35), spddc(3,6,6), tmpl(3,6,5)
real(dp) :: afac(0:3), wx(3), delv(3)

osc = 0._dp ; oset = 0._dp ; hgp = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd =  shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq  =  pprs(zzab)%pab  *  ooppq
      qpq =  pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:)) ** 2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(5,qpq * rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0, 4
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m + 1)
      end do
      afac(0:3) = (osv(1,0:3) - poppq * osv(1,1:4)) * pprs(zzcd)%hpm1
      do lp1 = 5, 10
         l = min1b(2,lp1)
         jrec = min1b(1,lp1)
         osv(lp1,0:3) = osv(l,0:3) * pprs(zzcd)%rbp(jrec) + osv(l,1:4) * rqw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1.eq.0) cycle
         osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
      end do
      ! With my new notation, I can write a loop all the way up to (ss|si)
      lf = 10
      do bigL = 3, 5
         li = lf ; lf = li + (bigL + 1) * (bigL + 2) / 2  ! These go 10 - 20, 20 - 35, 35 - 56
         m = 5 - bigL
         do lp1 = li + 1, lf
            l = min1b(2,lp1)
            jrec = min1b(1,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m + 1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m + 1))
         end do
      end do
      qop =  pprs(zzcd)%pab * pprs(zzab)%pm1
      delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + &
                                & pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      do l = 1, 35
         do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj + 1
            oset(jp1,l) =  - delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
         end do
      end do
      osc = osc + oset(2:4,1:35)
   end do
end do

hgp(:,1,1:35)  =  osc(:,1:35)
do l = 5,20
   do jj = 1,3
      kp1 = jj + 1
      lp1 = plus1(jj,l)
      hgp(:,kp1,l) = hgp(:,1,lp1) + shprs(cd)%rab(jj) * hgp(:,1,l)
   end do
end do
do kp1 = 5,10
   do l = 5,10
      k = min1b(2,kp1)
      jrec = min1b(1,kp1)
      lp1 = plus1(jrec,l)
      hgp(:,kp1,l) = hgp(:,k,lp1) + shprs(cd)%rab(jrec) * hgp(:,k,l)
   end do
end do

spddc = hgp(:,5:10,5:10)
do l = 1,5
   do k = 1,6
      do j = 1,3
         tmpl(j,k,l) = sum(matharmond(:,l) * spddc(j,k,:))
      end do
   end do
end do
do l = 1,5
   do k = 1,5
      do j = 1,3
         espdd(j,k,l) = sum(matharmond(:,k) * tmpl(j,:,l))
      end do
   end do
end do

return
end subroutine i2e_spdd



pure subroutine i2e_sdpd(ab,cd,esdpd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: esdpd(5,3,5)

integer(i4b) :: j, l, jm1, lm1, lp1, k, kp1, bigL, jj, jp1, li, lf, jrec
integer(i4b) :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:5), osv(56,0:5), oset(10,56), rqw(3)
real(dp) :: osc(6,20), hgp(6,4,20), sdpdc(6,3,6), tmpl(6,3,5)
real(dp) :: afac(0:3), wx(3), delv(3)

osc = 0._dp ; oset = 0._dp ; hgp = 0._dp
do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq
      qpq =  pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:)) ** 2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(5,qpq * rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0,4
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m + 1)
      end do
      afac(0:3) = (osv(1,0:3) - poppq * osv(1,1:4)) * pprs(zzcd)%hpm1
      do lp1 = 5, 10
         l = min1b(2,lp1)
         jrec = min1b(1,lp1)
         osv(lp1,0:3) = osv(l,0:3) * pprs(zzcd)%rbp(jrec) + osv(l,1:4) * rqw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1 .eq. 0) cycle
         osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
      end do
      lf = 10
      do bigL = 3, 5
         li = lf ; lf = li + (bigL + 1) * (bigL + 2) / 2
         m = 5 - bigL
         do lp1 = li + 1, lf
            l = min1b(2,lp1)
            jrec = min1b(1,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m + 1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m + 1))
         end do
      end do
      qop =  pprs(zzcd)%pab * pprs(zzab)%pm1
      delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + &
                             & pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      do l = 1, 35
         do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj + 1
            oset(jp1,l) =  - delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
         end do
      end do
      ! Then we assemble [sd|sd], [sd|sf] and [sd|sg] (g means up to 35)
      do l = 1, 20
         do jp1 = 5, 10
            j = min1b(2,jp1)
            jrec = min1b(1,jp1)
            lp1 = plus1(jrec,l) ! This will from 11 to 56
            jm1 = minus1s(jrec,j) ! This will be either 0 or 1
            lm1 = minus1(jrec,l) ! And this will go from 2 to 20
            oset(jp1,l) =  -delv(jrec) * oset(j,l) - qop * oset(j,lp1)
            if (jm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l)
            end if
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * oset(j,lm1)
            end if
         end do
      end do
      osc = osc + oset(5:10,1:20)
   end do
end do

hgp(:,1,1:20)  =  osc(:,1:20)
do l = 5, 10
   do jj = 1, 3
      kp1 = jj + 1
      lp1 = plus1(jj,l)
      hgp(:,kp1,l) = hgp(:,1,lp1) + shprs(cd)%rab(jj) * hgp(:,1,l)
   end do
end do

sdpdc = hgp(:,2:4,5:10)
do l = 1,5
   do k = 1,3
      do j = 1,6
         tmpl(j,k,l) = sum(matharmond(:,l) * sdpdc(j,k,:))
      end do
   end do
end do
do l = 1,5
   do k = 1,3
      do j = 1,5
         esdpd(j,k,l) = sum(matharmond(:,j) * tmpl(:,k,l))
      end do
   end do
end do

return
end subroutine i2e_sdpd


pure subroutine i2e_pppd(ab,cd,epppd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: epppd(3,3,3,5)

integer(i4b) :: j,l,jm1,lm1,li,lf, bigL, i, ip1, jj, jp1, k, kp1 , lp1, jrec
integer(i4b) :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, delv(3), poppq, rpq2, wx(3)
real(dp) :: bfac(0:5), osv(56,0:5),oset(10,56), rqw(3)
real(dp) :: osc(10,20), hgpk(10,4,20), hgpb(4,10,3,6), pppdc(3,3,3,6)
real(dp) :: afac(0:3)

osc = 0._dp
do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd =  shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq
      qpq =  pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:)) ** 2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(5,qpq * rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0,4
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m + 1)
      end do
      ! OS recursion: Build (ss|sd)^m, m = 0 - 6
      afac(0:3) = (osv(1,0:3) - poppq * osv(1,1:4)) * pprs(zzcd)%hpm1
      do lp1 = 5, 10
         jrec = min1b(1,lp1)
         l = min1b(2,lp1)
         osv(lp1,0:3) = osv(l,0:3) * pprs(zzcd)%rbp(jrec) + osv(l,1:4) * rqw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1 .eq. 0) cycle
         osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
      end do
      lf = 10
      do bigL = 3, 5
         li = lf ; lf = li + (bigL + 1) * (bigL + 2)/2
         m = 5 - bigL
         do lp1 = li + 1, lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m + 1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m + 1))
         end do
      end do
      qop =  pprs(zzcd)%pab * pprs(zzab)%pm1
      delv =  -pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + &
                                        & pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      do l = 1, 35
         do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj + 1
            oset(jp1,l) = delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1 .ne. 0) then
               oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
         end do
      end do
      do l = 1, 20
         do jp1 = 5, 10
            jrec = min1b(1,jp1)
            j = min1b(2,jp1)
            lp1 = plus1(jrec,l)
            jm1 = minus1(jrec,j)
            lm1 = minus1(jrec,l)
            oset(jp1,l) = delv(jrec) * oset(j,l) - qop * oset(j,lp1)
            if (jm1 .ne. 0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l)
            end if
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * oset(j,lm1)
            end if
         end do
      end do
      osc = osc + oset(:,1:20)
   end do
end do

! For each of the bra and ket terms, the HRR becomes: (here for ket):
! |dd)  =  |pf)  +  (Di - Ci)  *  |pd)
! |pf)  =  |sg)  +  (Di - Ci)  *  |sf)
! |pd)  =  |sf)  +  (Di - Ci)  *  |sd)
! We need as input (sd|sd) * , (sd|sf) * , (sd|sg) * , (sf|sd), (sf|sf), (sf|sg), (sg|sd), (sg|sf), (sg|sg)

hgpk(:,1,:) = osc
do l = 5, 10
   do jj = 1, 3
      kp1 = 1 + jj
      lp1 = plus1(jj,l)
      hgpk(:,kp1,l) = hgpk(:,1,lp1) + shprs(cd)%rab(jj) * hgpk(:,1,l)
   end do
end do
hgpb(1,:,:,:) = hgpk(:,2:4,5:10)
do j = 2, 4
   do jj = 1, 3
      ip1 = 1 + jj
      jp1 = plus1(jj,j)
      hgpb(ip1,j,:,:) = hgpb(1,jp1,:,:) + shprs(ab)%rab(jj) * hgpb(1,j,:,:) 
   end do
end do

pppdc = hgpb(2:4,2:4,:,:)
do l = 1,5
   do k = 1,3
      do j = 1,3
         do i = 1,3
            epppd(i,j,k,l) = sum(matharmond(:,l) * pppdc(i,j,k,:))
         end do
      end do
   end do
end do

return
end subroutine i2e_pppd




pure subroutine i2e_ppdd(ab,cd,eppdd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: eppdd(3,3,5,5)

integer(i4b) :: j, l, jm1, lm1, li, lf, bigL, i, ip1, jj, jp1, k, kp1 , lp1
integer(i4b) :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, qop, delv(3), poppq, rpq2
real(dp) :: bfac(0:6), osv(84,0:6), oset(10,84), rqw(3), wx(3)
real(dp) :: osc(10,35), hgpk(10,10,35), hgpb(4,10,6,6), ppddc(3,3,6,6)
real(dp) :: afac(0:4), tmpl(3,3,6,5)

osc = 0._dp ; oset = 0._dp
do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp/(pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq
      qpq = pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:)) ** 2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(6,qpq * rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0,5
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m + 1)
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
      lf = 10
      do bigL = 3, 6
         li = lf ; lf = li + (bigL + 1) * (bigL + 2)/2
         m = 6 - bigL
         do lp1 = li + 1, lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m + 1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m + 1))
         end do
      end do
      ! So now we have [ss|ss], [ss|sp] ... [ss|sk]
      qop =  pprs(zzcd)%pab * pprs(zzab)%pm1
      delv = -pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + &
                                 & pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      ! Now build up the bra terms. For the HR, I need (sd|sd), (sd|sf), (sd|sg), (sf|sd), (sf|sf), (sf|sg), (sg|sd), (sg|sf), (sg|sg) 
      ! Equation (45) in Giese's HSERILib document becomes here:
      ! [sg|sg]  =  del_i *  [sf|sg]  - qop *  [sf|sh]  +  n_i(g) * oo2p *  [sf|sf]  +  n_i(p) * oo2p *  [sd|sg]
      !   basically reguiring [sf|sf], [sf|sg], [sf|sh]
      ! Following eq. (45), Giese says we need [sp|sp] to [sp|sj], [sd|sd] to [sd|si], [sf|sf] to [sf|sh]
      ! This assembles [sp|ss] to [sp|sj]
      do l = 1, 56
         do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj + 1
            oset(jp1,l) = delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1 .ne. 0) then
               oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
         end do
      end do
      do l = 1, 35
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
      osc = osc + oset(:,1:35)
   end do
end do

! So now we have (sd|sg) to (sp|sj), (sd|sd) to (sd|si), (sf|sf) to (sf|sh) and (sg|sg)
hgpk(:,1,:)  =  osc(:,:)
! Now build the (sx|pf) and (sx|pd)
do l = 5, 20
   do jj = 1, 3
      kp1 = 1 + jj
      lp1 = plus1(jj,l)
      hgpk(:,kp1,l) = hgpk(:,1,lp1) + shprs(cd)%rab(jj) * hgpk(:,1,l)
   end do
end do
! Now build the (sx|dd) 
do kp1 = 5,10
   do l = 5,10
      k = min1b(2,kp1)
      jrec = min1b(1,kp1)
      lp1 = plus1(jrec,l)
      hgpk(:,kp1,l) = hgpk(:,k,lp1) + shprs(cd)%rab(jrec) * hgpk(:,k,l)
   end do
end do
hgpb(1,:,:,:) = hgpk(:,5:10,5:10)
do j = 2,4
   do jj = 1,3
      ip1 = 1 + jj
      jp1 = plus1(jj,j)
      hgpb(ip1,j,:,:) = hgpb(1,jp1,:,:) + shprs(ab)%rab(jj) * hgpb(1,j,:,:) 
   end do
end do

ppddc = hgpb(2:4,2:4,:,:)
do l = 1,5
   do k = 1,6
      do j = 1,3
         do i = 1,3
            tmpl(i,j,k,l) = sum(matharmond(:,l) * ppddc(i,j,k,:))
         end do
      end do
   end do
end do
do l = 1,5
   do k = 1,5
      do j = 1,3
         do i = 1,3
            eppdd(i,j,k,l) = sum(matharmond(:,k) * tmpl(i,j,:,l))
         end do
      end do
   end do
end do

return
end subroutine i2e_ppdd



!pure subroutine i2e_pdpd(ab,cd,epdpd)
subroutine i2e_pdpd(ab,cd,epdpd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: epdpd(3,5,3,5)

integer(i4b) :: j, l, jm1, lm1, li, lf, bigL, i, ip1, jj, jp1, k, kp1 , lp1
integer(i4b) :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, qop, delv(3), poppq, rpq2
real(dp) :: bfac(0:6), osv(84,0:6), oset(20,84), rqw(3), wx(3)
real(dp) :: osc(20,20), hgpk(20,4,20), hgpb(4,20,3,6), pdpdc(3,6,3,6)
real(dp) :: afac(0:4), tmpl(3,6,3,5)

osc = 0._dp ; oset = 0._dp
do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq
      qpq = pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:)) ** 2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(6,qpq * rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0,5
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m + 1)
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
      lf = 10
      do bigL = 3, 6
         li = lf ; lf = li + (bigL + 1) * (bigL + 2) / 2
         m = 6 - bigL
         do lp1 = li + 1, lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m + 1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m + 1))
         end do
      end do
      qop =  pprs(zzcd)%pab * pprs(zzab)%pm1
      delv =  -pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      ! Now build up the bra terms. For the HR, I need (sd|sd), (sd|sf), (sf|sd), (sf|sf)
      do l = 1, 56 ! First make [sp|ss] to [sp|sh], using [ss|ss] to [ss|si]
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
      ! This assembles [sd|ss] to [sd|sg]. It requires [sp|ss]  -  so this makes two of the targets, [sd|sd] and [sd|sf]
      do l = 1, 35
         do jp1 = 5, 10
            jrec = min1b(1,jp1)
            j = min1b(2,jp1)
            lp1 = plus1(jrec,l)
            jm1 = minus1(jrec,j)
            lm1 = minus1(jrec,l)
            oset(jp1,l) = delv(jrec) * oset(j,l) - qop * oset(j,lp1) ! This uses from [sp|ss] to [sp|sh]
            if (jm1 .ne. 0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l) ! And this uses [ss|ss] to [ss|sg]
            end if
            if (lm1 .ne. 0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * oset(j,lm1) ! And this uses [sp|ss] to [ss|sf]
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
            lm1 = minus1(jrec,l)
            oset(jp1,l) = delv(jrec) * oset(j,l) - qop * oset(j,lp1)
            if (jm1 .ne. 0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp) * pprs(zzab)%hpm1 * oset(jm1,l)
            end if
            if (lm1.ne.0) then
               oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * oset(j,lm1)
            end if
         end do
      end do
      osc = osc + oset(:,1:20)
   end do
end do

! We need as input for HRR: (sf|sf), (sd|sf), (sf|sd), (sd|sd)
! We have (xx|pd)  =  (xx|sf)  +  rcd * (xx|sd) and same for bra
hgpk(:,1,:)  =  osc
do l = 5, 10
   do jj = 1, 3
      kp1 = 1 + jj
      lp1 = plus1(jj,l)
      hgpk(:,kp1,l) = hgpk(:,1,lp1) + shprs(cd)%rab(jj) * hgpk(:,1,l)
   end do
end do
hgpb(1,:,:,:) = hgpk(:,2:4,5:10)
do j = 5,10
   do jj = 1,3
      ip1 = 1 + jj
      jp1 = plus1(jj,j)
      hgpb(ip1,j,:,:) = hgpb(1,jp1,:,:) + shprs(ab)%rab(jj) * hgpb(1,j,:,:) 
   end do
end do

! Finally do contraction to form spherical harmonics, using temporary arrays tmp(6,6,6,6) and tmp2
pdpdc = hgpb(2:4,5:10,:,:)
do l = 1, 5
   do k = 1, 3
      do j = 1, 6
         do i = 1, 3
            tmpl(i,j,k,l) = sum(matharmond(:,l) * pdpdc(i,j,k,:))
         end do
      end do
   end do
end do
do l = 1, 5
   do k = 1, 3
      do j = 1, 5
         do i = 1, 3
            epdpd(i,j,k,l) = sum(matharmond(:,j) * tmpl(i,:,k,l))
         end do
      end do
   end do
end do

return
end subroutine i2e_pdpd


pure subroutine i2e_pddd(ab,cd,epddd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab, cd
real(dp), intent(out) :: epddd(3,5,5,5)

integer(i4b) :: j, l, jm1, lm1, li, lf, bigL, i, ip1, jj, jp1, k, kp1 , lp1
integer(i4b) :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, qop, delv(3), poppq, rpq2
real(dp) :: bfac(0:7), osv(120,0:7), oset(20,120), rqw(3), wx(3)
real(dp) :: osc(20,35), hgpk(20,10,35), hgpb(4,20,6,6), pdddc(3,6,6,6)
real(dp) :: afac(0:5), tmpl(3,6,6,5), tmpkl(3,6,5,5)

osc = 0._dp
do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq
      qpq = pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:)) ** 2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      call boys_n(7,qpq * rpq2,bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0,6
         osv(2:4,m) = pprs(zzcd)%rbp(:) * osv(1,m) + rqw(:) * osv(1,m + 1)
      end do
      ! OS recursion: Build (ss|sd)^m, m = 0 - 6
      afac(0:5) = (osv(1,0:5) - poppq * osv(1,1:6)) * pprs(zzcd)%hpm1
      do lp1 = 5, 10
         jrec = min1b(1,lp1)
         l = min1b(2,lp1)
         osv(lp1,0:5) = osv(l,0:5) * pprs(zzcd)%rbp(jrec) + osv(l,1:6) * rqw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1.eq.0) cycle
         osv(lp1,0:5) = osv(lp1,0:5) + afac(0:5)
      end do
      lf = 10
      do bigL = 3, 7
         li = lf ; lf = li + (bigL + 1) * (bigL + 2) / 2
         m = 7 - bigL
         do lp1 = li + 1, lf
            jrec = min1b(1,lp1)
            l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzcd)%rbp(jrec) + osv(l,1:m + 1) * rqw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                   & (osv(lm1,0:m) - poppq * osv(lm1,1:m + 1))
         end do
      end do
      qop = pprs(zzcd)%pab * pprs(zzab)%pm1
      delv = -pprs(zzab)%pm1 * (pprs(zzab)%zet_a * shprs(ab)%rab(:) + pprs(zzcd)%zet_a * shprs(cd)%rab(:))
      oset(1,:) = osv(:,0)
      do l = 1, 84
         do jj = 1, 3
            lm1 = minus1(jj,l)
            lp1 = plus1(jj,l)
            jp1 = jj + 1
            oset(jp1,l) = delv(jj) * oset(1,l) - qop * oset(1,lp1)
            if (lm1 .ne. 0) then
               oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1 * real(indexps(jj,l),dp) * oset(1,lm1)
            end if
         end do
      end do
      do l = 1,56
         do jp1 = 5,10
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
      do l = 1, 35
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
      osc = osc + oset(:,1:35)
   end do
end do

hgpk(:,1,:)  =  osc
! Now build the (sx|pf) and (sx|pd)
do l = 5, 20
   do jj = 1, 3
      kp1 = 1 + jj
      lp1 = plus1(jj,l)
      hgpk(:,kp1,l) = hgpk(:,1,lp1) + shprs(cd)%rab(jj) * hgpk(:,1,l)
   end do
end do
! Now build the (sx|dd) 
do kp1 = 5, 10
   do l = 5, 10
      k = min1b(2,kp1)
      jrec = min1b(1,kp1)
      lp1 = plus1(jrec,l)
      hgpk(:,kp1,l) = hgpk(:,k,lp1) + shprs(cd)%rab(jrec) * hgpk(:,k,l)
   end do
end do
hgpb(1,:,:,:) = hgpk(:,5:10,5:10)
do j = 5, 10
   do jj = 1, 3
      ip1 = 1 + jj
      jp1 = plus1(jj,j)
      hgpb(ip1,j,:,:) = hgpb(1,jp1,:,:) + shprs(ab)%rab(jj) * hgpb(1,j,:,:) 
   end do
end do

pdddc = hgpb(2:4,5:10,:,:)
do l = 1, 5
   do k = 1, 6
      do j = 1, 6
         do i = 1, 3
            tmpl(i,j,k,l) = sum(matharmond(:,l) * pdddc(i,j,k,:))
         end do
      end do
   end do
end do
do l = 1, 5
   do k = 1, 5
      do j = 1, 6
         do i = 1, 3
            tmpkl(i,j,k,l) = sum(matharmond(:,k) * tmpl(i,j,:,l))
         end do
      end do
   end do
end do
do l = 1, 5
   do k = 1, 5
      do j = 1, 5
         do i = 1, 3
            epddd(i,j,k,l) = sum(matharmond(:,j) * tmpkl(i,:,k,l))
         end do
      end do
   end do
end do

return
end subroutine i2e_pddd


end module s_p_d_terms


