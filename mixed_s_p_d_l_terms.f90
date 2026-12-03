Module mixed_s_p_d_l_terms
use constants
implicit none

! Other modules have many combinations, but none of those where p & l are both present:
! (ss|ss), (ss|sp), (ss|pp), (sp|sp), (sp|pp), (pp|pp), (ss|sl), (ss|ll), (sl|sl), (sl|ll), (ll|ll)
! (ss|sd), (ss|dd), (sd|sd), (sd|dd), (dd|dd)
! (dd|dl), (dd|ll), (dl|dl), (dl|ll)
! (ss|dl), (sd|sl), (sd|dl), (sd|ll), (sl|dd), (sl|dl)
! (ss|pd), (sp|sd), (sp|pd), (sp|dd), (sd|pp), (sd|pd), (pp|pd), (pp|dd), (pd|pd), (pd|dd)
! So here we will have:
! (ss|pl), (sp|sl), (sp|pl), (sp|ll), (sd|pl), (sl|pp), (sl|pd), (sl|pl), (pp|pl), (pp|dl), (pp|ll)
! (pd|pl), (pd|dl), (pd|ll), (pl|pl), (pl|dd), (pl|dl), (pl|ll)

contains

pure subroutine i2e_sspl(ab,cd,esspl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version uses normal Obara-Saika recursion to build (ss|ps) then (ss|pp)

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esspl(3,4)

integer :: i, m, l, lp1, lm1, jj, k, zzab, zzcd
real(dp) :: ooppq, qpq, poppq, qoppq, rpq2, fac1
real(dp) :: bfac(0:2), os(4,4,0:2), osc(3,4), rqw(3), wx(3)

! First assemble the [ss|sx] (x=s,p,d) integrals and contract them

esspl = 0._dp
do zzcd=shprs(cd)%zz1,shprs(cd)%zzn
   osc = 0._dp
   do zzab=shprs(ab)%zz1, shprs(ab)%zzn
      ooppq = 1._dp/(pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq 
      qoppq = pprs(zzcd)%pab * ooppq 
      qpq = pprs(zzab)%pab * qoppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
      call boys_2(qpq*rpq2,bfac)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rqw = Wx - pprs(zzcd)%Px(:)
      os(1,1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac(:) * sqrt(ooppq)
      do m=0,1
         os(1,2:4,m) = os(1,1,m) * pprs(zzcd)%rbp(:) + rqw(:) * os(1,1,m+1)
      end do
      fac1 = (os(1,1,0) - poppq * os(1,1,1)) * pprs(zzcd)%hpm1  ! 3, 3
      do k = 1, 3
         os(k+1,:,0) = os(1,:,0) * pprs(zzcd)%rap(k) + rqw(k) * os(1,:,1)
         os(k+1,k+1,0) = os(k+1,k+1,0) + fac1
      end do
      osc=osc+os(2:4,:,0)
   end do
   esspl(:,1) = esspl(:,1) + osc(:,1)
   esspl(:,2:4) = esspl(:,2:4) + osc(:,2:4) * pprs(zzcd)%djklb
end do

end subroutine i2e_sspl


pure subroutine i2e_spsl(ab,cd,espsl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab, cd
real(dp), intent(out) :: espsl(3,4)

integer(i4b) :: zzab, zzcd, m
integer(i4b) :: j
real(dp) :: ooppq, qpq, qoppq, rpq2, fac1, wx(3)
real(dp) :: bfac(0:2), osc(3,4), os(4,4,0:2), rpw(3), rqw(3)

espsl=0._dp
do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
   osc=0._dp
   do zzab = shprs(ab)%zz1, shprs(ab)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      qoppq = pprs(zzcd)%pab * ooppq
      qpq = pprs(zzab)%pab * qoppq
      rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
      Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rpw = (Wx - pprs(zzab)%Px(:))
      rqw = (Wx - pprs(zzcd)%Px(:))
      call boys_2(qpq * rpq2,bfac)
      os(1,1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0, 1
         os(1,2:4,m) = pprs(zzcd)%rbp(:) * os(1,1,m) + rqw(:) * os(1,1,m+1)
      end do
      os(2:4,1,0) = pprs(zzab)%rbp(:) * os(1,1,0) + rpw(:) * os(1,1,1)
      fac1 = .5_dp * os(1,1,1) * ooppq
      do j = 1, 3
         os(1+j,2:4,0) = pprs(zzab)%rbp(j) * os(1,2:4,0) + rpw(j) * os(1,2:4,1)
         os(j+1,j+1,0) = os(j+1,j+1,0) + fac1
      end do
      osc(:,:) = osc(:,:) + os(2:4,:,0)
   end do
   espsl(:,1) = espsl(:,1) + osc(:,1)
   espsl(:,2:4) = espsl(:,2:4) + osc(:,2:4) * pprs(zzcd)%djklb
end do
return
end subroutine i2e_spsl

pure subroutine i2e_sppl(ab,cd,esppl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esppl(3,3,4)

integer :: zzab, zzcd, m, jrec, l, lm1, lp1, jj, jp1
real(dp) :: ooppq, qpq, poppq, rpq2
real(dp) :: bfac(0:3), os(20,0:3), oset(4,20), rpw(3), rqw(3)
real(dp) :: wx(3), fac1(0:1), osc(3,10), delv(3), qop, vec(3)

! As for (sp|pp) integrals, first assemble the [ss|sy] (y=s,p,d,f) integrals and contract them
! The use ET and HRR

esppl = 0._dp
do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
   osc = 0._dp
   do zzab = shprs(ab)%zz1, shprs(ab)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      poppq = pprs(zzab)%pab * ooppq
      qpq = pprs(zzcd)%pab * poppq
      rpq2 = sum((pprs(zzab)%Px - pprs(zzcd)%Px)**2)
      Wx = (pprs(zzab)%ppx + pprs(zzcd)%ppx) * ooppq
      rqw = Wx - pprs(zzcd)%Px
      call boys_n(3,qpq * rpq2,bfac)
      os(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0,2
        os(2:4,m) = pprs(zzcd)%rbp(:) * os(1,m) + rqw(:) * os(1,m+1)
      end do
      fac1(0:1) = (os(1,0:1) - poppq * os(1,1:2)) * pprs(zzcd)%hpm1
      os(5,0:1) = os(2,0:1) * pprs(zzcd)%rbp(1) + os(2,1:2) * rqw(1) + fac1
      os(6,0:1) = os(2,0:1) * pprs(zzcd)%rbp(2) + os(2,1:2) * rqw(2)
      os(7,0:1) = os(2,0:1) * pprs(zzcd)%rbp(3) + os(2,1:2) * rqw(3)
      os(8,0:1) = os(3,0:1) * pprs(zzcd)%rbp(2) + os(3,1:2) * rqw(2) + fac1
      os(9,0:1) = os(3,0:1) * pprs(zzcd)%rbp(3) + os(3,1:2) * rqw(3)
      os(10,0:1) = os(4,0:1) * pprs(zzcd)%rbp(3) + os(4,1:2) * rqw(3) + fac1
      do lp1 = 11, 20
        jrec = min1b(1,lp1)
        l = min1b(2,lp1)
        os(lp1,0) = os(l,0) * pprs(zzcd)%rbp(jrec) + os(l,1) * rqw(jrec)
        lm1 = minus1(jrec,l)
        if (lm1.eq.0) cycle
        os(lp1,0) = os(lp1,0) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 *  &
                 & (os(lm1,0) - poppq * os(lm1,1))
      end do
      qop = pprs(zzcd)%pab * pprs(zzab)%pm1
      delv = (pprs(zzab)%zet_a * shprs(ab)%rab + pprs(zzcd)%zet_a * shprs(cd)%rab) * pprs(zzab)%pm1
      oset(1,:) = os(:,0)
      do l = 1, 10
        do jj = 1, 3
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
   do jrec = 1, 3
      esppl(:,jrec,1) = esppl(:,jrec,1) + osc(:,jrec+1) + shprs(cd)%rab(jrec) * osc(:,1)  ! (sp|ps) = (sp|sp) + rcd * (sp|ss)
      do l = 1, 3
         lp1 = plus1(jrec,l+1)
         vec = osc(:,lp1) + shprs(cd)%rab(jrec) * osc(:,l+1)
         esppl(:,jrec,l+1) = esppl(:,jrec,l+1) + vec * pprs(zzcd)%djklb
      end do
   end do
end do
end subroutine i2e_sppl

pure subroutine i2e_spll(ab,cd,espll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version simply uses O-S recursion

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: espll(3,4,4)

integer(i4b) :: zzab, zzcd, m, jj, k
real(dp) :: ooppq, qpq, poppq, qoppq, rpq2
real(dp) :: fackl(0:1), facjl(0:1), facjk(0:1), vec(3)
real(dp) :: sterm(0:3), ptermj(3,0:2),ptermk(3,0:2), pterml(3,0:2)

real(dp) :: bfac(0:3), os(4,4,4,0:1), osc(3,4,4), rpw(3), rqw(3), wx(3)

espll=0._dp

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
        osc(:,:,:) = osc(:,:,:) + os(2:4,:,:,0)
    end do
    espll(:,1,1) = espll(:,1,1) + osc(:,1,1)
    espll(:,1,2:4) = espll(:,1,2:4) + pprs(zzcd)%djklb * osc(:,1,2:4)
    espll(:,2:4,1) = espll(:,2:4,1) + pprs(zzcd)%djkla * osc(:,2:4,1)
    espll(:,2:4,2:4) = espll(:,2:4,2:4) + pprs(zzcd)%djklab * osc(:,2:4,2:4)
end do

end subroutine i2e_spll

pure subroutine i2e_slpp(ab,cd,eslpp)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version simply uses O-S recursion

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: eslpp(4,3,3)

integer(i4b) :: zzab, zzcd, m, jj, k
real(dp) :: ooppq, qpq, poppq, qoppq, rpq2
real(dp) :: fackl(0:1), facjl(0:1), facjk(0:1), vec(3)
real(dp) :: sterm(0:3), ptermj(3,0:2),ptermk(3,0:2), pterml(3,0:2)

real(dp) :: bfac(0:3), os(4,4,4,0:1), osc(4,3,3), rpw(3), rqw(3), wx(3)

eslpp=0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    osc=0._dp
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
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
        osc(:,:,:) = osc(:,:,:) + os(:,2:4,2:4,0)
    end do
    eslpp(1,:,:) = eslpp(1,:,:) + osc(1,:,:)
    eslpp(2:4,:,:) = eslpp(2:4,:,:) + osc(2:4,:,:) * pprs(zzab)%djklb 
end do

end subroutine i2e_slpp

pure subroutine i2e_slpd(ab,cd,eslpd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: eslpd(4,3,5)

integer(i4b) :: j,l, lm1,lp1, k, kp1, bigL, jj, jp1, li, lf, jrec
integer(i4b) :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:4), osv(35,0:4),oset(4,35), rqw(3) 
real(dp) :: osc(4,20), hgp(4,4,20), slpdc(4,3,6)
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
      ! With my new notation, I can write a loop all the way up to (ss|sg)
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
      osc(1,:) = osc(1,:) + oset(1,1:20)
      osc(2:4,:) = osc(2:4,:) + oset(2:4,1:20) * pprs(zzab)%djklb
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

slpdc = hgp(:,2:4,5:10)
do l = 1, 5
   do k = 1, 3
      do j = 1, 4
         eslpd(j,k,l) = sum(matharmond(:,l) * slpdc(j,k,:))
      end do
   end do
end do

return
end subroutine i2e_slpd

pure subroutine i2e_sdpl(ab,cd,esdpl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab,cd
real(dp), intent(out) :: esdpl(5,3,4)

integer :: j,l,jm1,ip1, k, bigL, jj, jp1, li, lf, lp1, lm1
integer :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:4), osv(35,0:4),oset(10,35), rqw(3)
real(dp) :: osh(6,4,10), osc(6,3,4), osctmp(6,3,4)
real(dp) :: afac(0:2)
real(dp) :: wx(3), delv(3)

! Use the VRR to make [ss|sg] (l = 4), then ET to make [sd|sd], then HRR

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
        ! With my new notation, I can write a loop all the way up to (ss|sg)
        lf = 10
        do bigL = 3,4
          li = lf ; lf=li+(bigL+1)*(bigL+2)/2  ! These go 10-20, 20-35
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
        osctmp = osctmp + osh(:,2:4,1:4)
    end do
    osc(:,:,1) = osc(:,:,1) + osctmp(:,:,1)
    osc(:,:,2:4) = osc(:,:,2:4) + osctmp(:,:,2:4) * pprs(zzcd)%djklb
end do

do l = 1,4
  do k = 1,3
    do j = 1,5
      esdpl(j,k,l) = sum(matharmond(:,j)*osc(:,k,l))
    end do
  end do
end do

return
end subroutine i2e_sdpl

pure subroutine i2e_slpl(ab,cd,eslpl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version simply uses O-S recursion

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: eslpl(4,3,4)

integer(i4b) :: zzab, zzcd, m, jj, k
real(dp) :: ooppq, qpq, poppq, qoppq, rpq2
real(dp) :: fackl(0:1), facjl(0:1), facjk(0:1), vec(3)
real(dp) :: sterm(0:3), ptermj(3,0:2),ptermk(3,0:2), pterml(3,0:2)

real(dp) :: bfac(0:3), os(4,4,4,0:1), osc(4,3,4), rpw(3), rqw(3), wx(3)

eslpl=0._dp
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
        osc(1,:,:) = osc(1,:,:) + os(1,2:4,:,0)
        osc(2:4,:,:) = osc(2:4,:,:) + os(2:4,2:4,:,0) * pprs(zzab)%djklb
    end do
    eslpl(:,:,1) = eslpl(:,:,1) + osc(:,:,1)
    eslpl(:,:,2:4) = eslpl(:,:,2:4) + pprs(zzcd)%djklb * osc(:,:,2:4)
end do

end subroutine i2e_slpl

pure subroutine i2e_spdl(ab,cd,espdl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none
  
integer, intent(in) :: ab,cd
real(dp), intent(out) :: espdl(3,5,4)

integer :: j,l,lm1,lp1, k, kp1, bigL, jj, jp1, li, lf, jrec
integer :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, poppq, rpq2
real(dp) :: bfac(0:4), osv(35,0:4),oset(4,35),osh(4,20,4), rqw(3)
real(dp) :: osc(3,6,4)
real(dp) :: afac(0:2)
real(dp) :: wx(3), delv(3)

! Use the VRR to make [ss|sg] (l = 4), then ET to make [sp|sf], then HRR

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
        ! With my new notation, I can write a loop all the way up to (ss|sg)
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
        osc = osc+osh(2:4,5:10,:)
    end do
end do

do l = 1,4
  do k = 1,5
    do j = 1,3
      espdl(j,k,l) = sum(matharmond(:,k)*osc(j,:,l))
    end do
  end do
end do

return
end subroutine i2e_spdl

pure subroutine i2e_plpl(ab,cd,eplpl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version uses only O-S recursion

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: eplpl(3,4,3,4)

integer(i4b) :: zzab, zzcd, m, jj, k
real(dp) :: ooppq, hooppq, qpq, poppq, qoppq, rpq2, fac1(3)
real(dp) :: bfac(0:4), osc(4,4,4,4), os(4,4,4,4,0:4), rap(3), rpw(3), rbp(3), rcq(3), rdq(3), rqw(3)
real(dp) :: wx(3)

! First assemble the [sx|sy] (x=s,p; y=s,p,d) integrals and contract them
! We use the matrix os(j1,j2,l1,l2,m) depending on the two angular momenta directions (0 = none,
! 1 = x, 2 = y, 3 = z) at b, the two at d, and the Boys order m.

eplpl=0._dp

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
        osc(:,:,:,1) = osc(:,:,:,1) + os(:,:,:,1,0)
        osc(:,:,:,2:4) = osc(:,:,:,2:4) + os(:,:,:,2:4,0) * pprs(zzcd)%djklb
    end do
    eplpl(:,1,:,:) = eplpl(:,1,:,:) + osc(2:4,1,2:4,:)
    eplpl(:,2:4,:,:) = eplpl(:,2:4,:,:) + osc(2:4,2:4,2:4,:) * pprs(zzab)%djklb
end do

end subroutine i2e_plpl

pure subroutine i2e_pppl(ab,cd,epppl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version uses only O-S recursion

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: epppl(3,3,3,4)

integer(i4b) :: zzab, zzcd, m, jj, k
real(dp) :: ooppq, hooppq, qpq, poppq, qoppq, rpq2, fac1(3)
real(dp) :: bfac(0:4), osc(3,3,3,4), os(4,4,4,4,0:4), rap(3), rpw(3), rbp(3), rcq(3), rdq(3), rqw(3)
real(dp) :: wx(3)

! First assemble the [sx|sy] (x=s,p; y=s,p,d) integrals and contract them
! We use the matrix os(j1,j2,l1,l2,m) depending on the two angular momenta directions (0 = none,
! 1 = x, 2 = y, 3 = z) at b, the two at d, and the Boys order m.

epppl=0._dp
do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
    osc=0._dp
    do zzab = shprs(ab)%zz1, shprs(ab)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        hooppq = .5_dp * ooppq
        qoppq = pprs(zzcd)%pab * ooppq
        poppq = pprs(zzab)%pab * ooppq
        qpq = pprs(zzab)%pab * qoppq
        rpq2 = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rpw = Wx - pprs(zzab)%Px(:)
        rqw = Wx - pprs(zzcd)%Px(:)
        call boys_n(4,qpq*rpq2,bfac)
        os(1,1,1,1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do jj = 1,3
           k = jj+1
           os(1,1,1,k,0:3) = pprs(zzcd)%rbp(jj) * os(1,1,1,1,0:3) + rqw(jj) * os(1,1,1,1,1:4)
           os(1,1,k,1,0:2) = pprs(zzcd)%rap(jj) * os(1,1,1,1,0:2) + rqw(jj) * os(1,1,1,1,1:3)
           os(1,k,1,1,0:2) = pprs(zzab)%rbp(jj) * os(1,1,1,1,0:2) + rpw(jj) * os(1,1,1,1,1:3)
           os(k,1,1,1,0:1) = pprs(zzab)%rap(jj) * os(1,1,1,1,0:1) + rpw(jj) * os(1,1,1,1,1:2)
        end do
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
        do jj=1,3
          k=jj+1
          os(k,2:4,2:4,2:4,0) = os(1,2:4,2:4,2:4,0) * pprs(zzab)%rap(jj) + os(1,2:4,2:4,2:4,1) * rpw(jj)
          os(k,k,2:4,2:4,0) = os(k,k,2:4,2:4,0) + (os(1,1,2:4,2:4,0) - qoppq * os(1,1,2:4,2:4,1)) * pprs(zzab)%hpm1
          os(k,2:4,k,2:4,0) = os(k,2:4,k,2:4,0) + hooppq * os(1,2:4,1,2:4,1)
          os(k,2:4,2:4,k,0) = os(k,2:4,2:4,k,0) + hooppq * os(1,2:4,2:4,1,1)
        end do
        osc = osc + os(2:4,2:4,2:4,:,0)
    end do
    epppl(:,:,:,1) = epppl(:,:,:,1) + osc(:,:,:,1)
    epppl(:,:,:,2:4) = epppl(:,:,:,2:4) + osc(:,:,:,2:4) * pprs(zzcd)%djklb
end do

end subroutine i2e_pppl

pure subroutine i2e_pdpl(ab,cd,epdpl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! (PD|PL) integral. Bra: P(sh1,l=1) x D(sh2,l=2). Ket: P(sh1,l=1) x L(sh2,l<=1).
! Total AM = 1+2+1+1 = 5.  Bra AM = 3, Ket AM = 2.
!
! Strategy (following dlll pattern):
!   1. OS: build all AM on bra composite centre, up to l=5 (using rap/rpw)
!   2. ET: transfer 2 units to ket, giving [compound_l3 | compound_l2]
!   3. Bra HRR level 1: [compound, s | ket] -> [compound, p_k | ket]
!   4. Bra HRR level 2: [compound, p_k | ket] -> [P_a, D_b | ket]
!   5. Ket HRR: separate P(sh1) and L(sh2) on the ket PL pair
!   6. Contract ket L-shell djklb
!   7. matharmond on D index (Cartesian 6 -> spherical 5)
!
! Note: D is on sh2 (centre B) of the bra, so the bra HRR needs TWO levels
! to transfer l=2 from the compound (centred on P) onto centre B. It would be more efficient
! to build AM first on centre B, but for convenience the present approach is used instead.

integer, intent(in) :: ab, cd
real(dp), intent(out) :: epdpl(3,5,3,4)

integer :: j, l, jm1, lm1, li, lf, bigL, i, ip1, jj, jp1, kp1, lp1, dp1
integer :: zzab, zzcd, m, jrec, k
real(dp) :: ooppq, qpq, poq, delv(3), qoppq, rpq2
real(dp) :: wx(3), rpw(3)
real(dp) :: bfac(0:5), osv(56,0:5), oset(56,10)
real(dp) :: afac(0:3)
! Bra HRR level 1: (compound up to l=2, b_comp 1..4, ket up to l=2)
real(dp) :: oshb1(10,4,10)
! Bra-separated result accumulated over bra prims: (P_a=3, D_cart_b=6, ket=10)
real(dp) :: oshbc(3,6,10)
! Ket HRR: (P_bra=3, D_cart_bra=6, ket_func up to l=2 = 10, L_ket_comp=4)
real(dp) :: oshk(3,6,10,4)
! Contracted result: (P_bra=3, D_cart_bra=6, P_ket=3, L_ket=4)
real(dp) :: pdplc(3,6,3,4)

pdplc = 0._dp

do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
   oshbc = 0._dp
   do zzab = shprs(ab)%zz1, shprs(ab)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      qoppq = pprs(zzcd)%pab * ooppq
      qpq   = pprs(zzab)%pab * qoppq
      rpq2  = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
      Wx    = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rpw   = Wx - pprs(zzab)%Px(:)

      ! OS: build (ss|ss)^m up to m=5
      call boys_n(5, qpq*rpq2, bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)

      ! OS: (ps|ss)^m, m=0..4
      do m = 0, 4
         osv(2:4,m) = pprs(zzab)%rap(:) * osv(1,m) + rpw(:) * osv(1,m+1)
      end do

      ! OS: (ds|ss)^m, m=0..3
      afac(0:3) = pprs(zzab)%hpm1 * (osv(1,0:3) - qoppq * osv(1,1:4))
      do lp1 = 5, 10
         jrec = min1b(1,lp1)
         l    = min1b(2,lp1)
         osv(lp1,0:3) = osv(l,0:3) * pprs(zzab)%rap(jrec) + osv(l,1:4) * rpw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1.eq.0) cycle
         osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
      end do

      ! OS: (fs|ss) through (hs|ss)
      lf = 10
      do bigL = 3, 5
         li = lf ; lf = li + (bigL+1)*(bigL+2)/2
         m = 5 - bigL
         do lp1 = li+1, lf
            jrec = min1b(1,lp1)
            l    = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m) * pprs(zzab)%rap(jrec) + osv(l,1:m+1) * rpw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp) * pprs(zzab)%hpm1 * &
                  & (osv(lm1,0:m) - qoppq * osv(lm1,1:m+1))
         end do
      end do

      ! ET: transfer 2 units from bra to ket
      poq  = pprs(zzab)%pab * pprs(zzcd)%pm1
      delv = pprs(zzcd)%pm1 * (pprs(zzab)%zet_b * shprs(ab)%rab &
                              + pprs(zzcd)%zet_b * shprs(cd)%rab)
      oset(:,1) = osv(:,0)

      ! ET level 1: [compound | sp], bra up to l=4 (35 funcs)
      do l = 1, 35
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

      ! ET level 2: [compound | sd], bra up to l=3 (20 funcs)
      do l = 1, 20
         do jp1 = 5, 10
            jrec = min1b(1,jp1)
            j    = min1b(2,jp1)
            lp1  = plus1(jrec,l)
            jm1  = minus1(jrec,j)
            lm1  = minus1(jrec,l)
            oset(l,jp1) = delv(jrec) * oset(l,j) - poq * oset(lp1,j)
            if (jm1.ne.0) then
               oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp) * pprs(zzcd)%hpm1 * oset(l,jm1)
            end if
            if (lm1.ne.0) then
               oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp) * pprs(zzcd)%hpm1 * oset(lm1,j)
            end if
         end do
      end do

      ! --------------------------------------------------------
      ! Bra HRR level 1: [compound, s | ket] -> [compound, p_k | ket]
      ! oshb1(compound, b_comp, ket): compound up to l=2 (1..10),
      ! b_comp: 1=s,2=px,3=py,4=pz, ket up to l=2 (1..10)
      ! Need compound up to l=2 for the P functions AND D functions
      ! (D on compound is needed for level 2 HRR)
      ! --------------------------------------------------------
      oshb1(:,1,:) = oset(1:10,:)
      do l = 2, 10   ! P(2:4) and D(5:10) on the compound
         do jj = 1, 3
            kp1 = 1 + jj
            lp1 = plus1(jj,l)   ! gives f(11:20) from d(5:10), d(5:10) from p(2:4)
            oshb1(l,kp1,:) = oset(lp1,:) - shprs(ab)%rab(jj) * oset(l,:)
         end do
      end do

      ! --------------------------------------------------------
      ! Bra HRR level 2: [compound, p_k | ket] -> [P_a, D_b | ket]
      ! D on b is built by: [p_i, d_dp1 | ket] =
      !     oshb1(plus1(m, p_i), k, :) - rab(m) * oshb1(p_i, k, :)
      ! where dp1 decomposes as: m = min1b(1,dp1), k = min1b(2,dp1)
      ! Accumulate into oshbc over bra primitives (zzab loop).
      ! --------------------------------------------------------
      do dp1 = 5, 10
         m = min1b(1,dp1)    ! direction of second increment (1..3)
         k = min1b(2,dp1)    ! parent p function on b (2..4)
         do i = 1, 3         ! P_a: i=1..3 maps to p function index l=i+1
            l = i + 1
            oshbc(i, dp1-4, :) = oshbc(i, dp1-4, :) &
               + oshb1(plus1(m,l), k, :) - shprs(ab)%rab(m) * oshb1(l, k, :)
         end do
      end do

   end do ! zzab

   ! --------------------------------------------------------
   ! Ket HRR: separate P(sh1) and L(sh2) on the ket PL pair
   ! oshk(P_bra, D_cart_bra, ket_func, L_ket_comp)
   ! [bra | p_j, p_k_L] = [bra | p_{j+k}, s_L] - rab_cd(k) * [bra | p_j, s_L]
   ! --------------------------------------------------------
   oshk(:,:,:,1) = oshbc
   do j = 2, 4    ! P functions on ket sh1
      do jj = 1, 3
         ip1 = 1 + jj
         jp1 = plus1(jj,j)
         oshk(:,:,j,ip1) = oshk(:,:,jp1,1) - shprs(cd)%rab(jj) * oshk(:,:,j,1)
      end do
   end do

   ! Contract ket L-shell djklb (sh2 of PL pair)
   pdplc(:,:,:,1)   = pdplc(:,:,:,1)   + oshk(:,:,2:4,1)
   pdplc(:,:,:,2:4) = pdplc(:,:,:,2:4) + oshk(:,:,2:4,2:4) * pprs(zzcd)%djklb

end do ! zzcd

! matharmond: D Cartesian (6) -> D spherical (5) on second index
do l = 1, 4
   do k = 1, 3
      do j = 1, 5
         do i = 1, 3
            epdpl(i,j,k,l) = sum(matharmond(:,j) * pdplc(i,:,k,l))
         end do
      end do
   end do
end do

return
end subroutine i2e_pdpl

pure subroutine i2e_plll(ab,cd,eplll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version uses only O-S recursion

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: eplll(3,4,4,4)

integer(i4b) :: zzab, zzcd, m, jj, k
real(dp) :: ooppq, hooppq, qpq, poppq, qoppq, rpq2, fac1(3)
real(dp) :: bfac(0:4), osc(3,4,4,4), os(4,4,4,4,0:4), rap(3), rpw(3), rbp(3), rcq(3), rdq(3), rqw(3)
real(dp) :: wx(3)

! First assemble the [sx|sy] (x=s,p; y=s,p,d) integrals and contract them
! We use the matrix os(j1,j2,l1,l2,m) depending on the two angular momenta directions (0 = none,
! 1 = x, 2 = y, 3 = z) at b, the two at d, and the Boys order m.

eplll=0._dp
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
        osc(:,:,1,1) = osc(:,:,1,1) + os(2:4,:,1,1,0)
        osc(:,:,1,2:4) = osc(:,:,1,2:4) + os(2:4,:,1,2:4,0) * pprs(zzcd)%djklb
        osc(:,:,2:4,1) = osc(:,:,2:4,1) + os(2:4,:,2:4,1,0) * pprs(zzcd)%djkla
        osc(:,:,2:4,2:4) = osc(:,:,2:4,2:4) + os(2:4,:,2:4,2:4,0) * pprs(zzcd)%djklab
    end do
    eplll(:,1,:,:) = eplll(:,1,:,:) + osc(:,1,:,:)
    eplll(:,2:4,:,:) = eplll(:,2:4,:,:) + osc(:,2:4,:,:) * pprs(zzab)%djklb
end do

end subroutine i2e_plll

pure subroutine i2e_ppll(ab,cd,eppll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! This version uses only O-S recursion

integer(i4b), intent(in) :: ab,cd
real(dp), intent(out) :: eppll(3,3,4,4)

integer(i4b) :: zzab, zzcd, m, jj, k
real(dp) :: ooppq, hooppq, qpq, poppq, qoppq, rpq2, fac1(3)
real(dp) :: bfac(0:4), osc(3,3,4,4), os(4,4,4,4,0:4), rap(3), rpw(3), rbp(3), rcq(3), rdq(3), rqw(3)
real(dp) :: wx(3)

! First assemble the [sx|sy] (x=s,p; y=s,p,d) integrals and contract them
! We use the matrix os(j1,j2,l1,l2,m) depending on the two angular momenta directions (0 = none,
! 1 = x, 2 = y, 3 = z) at b, the two at d, and the Boys order m.

eppll=0._dp
do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
    osc=0._dp
    do zzab = shprs(ab)%zz1, shprs(ab)%zzn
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
        osc = osc + os(2:4,2:4,:,:,0)
    end do
    eppll(:,:,1,1) = eppll(:,:,1,1) + osc(:,:,1,1)
    eppll(:,:,2:4,1) = eppll(:,:,2:4,1) + osc(:,:,2:4,1) * pprs(zzcd)%djkla
    eppll(:,:,1,2:4) = eppll(:,:,1,2:4) + osc(:,:,1,2:4) * pprs(zzcd)%djklb
    eppll(:,:,2:4,2:4) = eppll(:,:,2:4,2:4) + osc(:,:,2:4,2:4) * pprs(zzcd)%djklab
end do

end subroutine i2e_ppll

pure subroutine i2e_pldd(ab,cd,epldd)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! (PL|DD) integral, computed as (DD|PL) then transposed.
! ab = PL pair (sh1=P, sh2=L).  cd = DD pair (sh1=D, sh2=D).
! Internally: OS builds on DD centre (pair cd = "real bra"),
! ET transfers 2 units to PL centre (pair ab = "real ket").
! Bra HRR separates D x D.  Ket HRR separates P x L.
! Template: i2e_ddll with ab<->cd swapped throughout.

integer, intent(in) :: ab,cd
real(dp), intent(out) :: epldd(3,4,5,5)

integer :: j,l,jm1,lm1,li,lf,bigL,jj,jp1,kp1,lp1,i,k
integer :: zzab, zzcd, m, jrec
real(dp) :: ooppq, qpq, poq, delv(3), qoppq, rpq2
real(dp) :: wx(3), rpw(3)
real(dp) :: bfac(0:6), osv(84,0:6), oset(84,10)
real(dp) :: oshb(35,10,10), oshk(6,6,10,4)
real(dp) :: afac(0:4)
! (DD|PL) accumulated result: (D1_cart, D2_cart, P, L)
real(dp) :: ddplc(6,6,3,4), oshbc(6,6,3,4)
! matharmond intermediates
real(dp) :: tmpj(6,5,3,4), ddpl_sph(5,5,3,4)

ddplc = 0._dp

! Outer loop: PL pair (ab) — has L shell, djklb applied here
do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    oshbc = 0._dp
    ! Inner loop: DD pair (cd) — no L shell
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzcd)%pab + pprs(zzab)%pab)
        ! NB: qoppq uses "real ket" = PL = pair ab
        qoppq = pprs(zzab)%pab * ooppq
        qpq   = pprs(zzcd)%pab * qoppq
        rpq2  = sum((pprs(zzcd)%Px(:) - pprs(zzab)%Px(:))**2)
        Wx    = (pprs(zzcd)%ppx(:) + pprs(zzab)%ppx(:)) * ooppq
        ! rpw from W to "real bra" centre = DD
        rpw   = Wx - pprs(zzcd)%Px(:)

        ! -----------------------------------------------------------
        ! OS recursion on DD centre (pair cd), up to l=6
        ! -----------------------------------------------------------
        call boys_n(6, qpq*rpq2, bfac)
        osv(1,:) = pprs(zzcd)%kab * pprs(zzab)%kab * bfac * sqrt(ooppq)
        do m = 0, 5
           osv(2:4,m) = pprs(zzcd)%rap(:)*osv(1,m) + rpw(:)*osv(1,m+1)
        end do
        afac(0:4) = pprs(zzcd)%hpm1 * (osv(1,0:4) - qoppq*osv(1,1:5))
        do lp1 = 5, 10
           jrec = min1b(1,lp1) ; l = min1b(2,lp1)
           osv(lp1,0:4) = osv(l,0:4)*pprs(zzcd)%rap(jrec) + osv(l,1:5)*rpw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           osv(lp1,0:4) = osv(lp1,0:4) + afac(0:4)
        end do
        lf = 10
        do bigL = 3, 6
           li = lf ; lf = li + (bigL+1)*(bigL+2)/2
           m = 6 - bigL
           do lp1 = li+1, lf
              jrec = min1b(1,lp1) ; l = min1b(2,lp1)
              osv(lp1,0:m) = osv(l,0:m)*pprs(zzcd)%rap(jrec) + osv(l,1:m+1)*rpw(jrec)
              lm1 = minus1(jrec,l)
              if (lm1.eq.0) cycle
              osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp)*pprs(zzcd)%hpm1 * &
                    & (osv(lm1,0:m) - qoppq*osv(lm1,1:m+1))
           end do
        end do

        ! -----------------------------------------------------------
        ! ET: transfer 2 units to "real ket" = PL (pair ab)
        ! Uses pprs(zzab) for ket-side quantities
        ! -----------------------------------------------------------
        poq  = pprs(zzcd)%pab * pprs(zzab)%pm1
        delv = pprs(zzab)%pm1 * (pprs(zzcd)%zet_b * shprs(cd)%rab(:) &
                                + pprs(zzab)%zet_b * shprs(ab)%rab(:))
        oset(:,1) = osv(:,0)
        ! [compound|sp], compound up to l=5
        do l = 1, 56
           do jj = 1, 3
              lm1 = minus1(jj,l) ; lp1 = plus1(jj,l) ; jp1 = jj + 1
              oset(l,jp1) = delv(jj)*oset(l,1) - poq*oset(lp1,1)
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + pprs(zzab)%hpm1*real(indexps(jj,l),dp)*oset(lm1,1)
              end if
           end do
        end do
        ! [compound|sd], compound up to l=4
        do l = 1, 35
           do jp1 = 5, 10
              jrec = min1b(1,jp1) ; j = min1b(2,jp1)
              lp1 = plus1(jrec,l) ; jm1 = minus1(jrec,j) ; lm1 = minus1(jrec,l)
              oset(l,jp1) = delv(jrec)*oset(l,j) - poq*oset(lp1,j)
              if (jm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp)*pprs(zzab)%hpm1*oset(l,jm1)
              end if
              if (lm1.ne.0) then
                 oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp)*pprs(zzab)%hpm1*oset(lm1,j)
              end if
           end do
        end do

        ! -----------------------------------------------------------
        ! Bra HRR: separate D(sh1) x D(sh2) from compound bra
        ! Uses shprs(cd)%rab (the DD pair's AB vector)
        ! Same 2-step HRR as DD|LL
        ! -----------------------------------------------------------
        oshb(1:35,1,:) = oset(1:35,:)
        ! Step 1: build D-sh2 p-components (for compound d through g)
        do l = 5, 20
           do jj = 1, 3
              kp1 = 1 + jj ; lp1 = plus1(jj,l)
              oshb(l,kp1,:) = oshb(lp1,1,:) - shprs(cd)%rab(jj)*oshb(l,1,:)
           end do
        end do
        ! Step 2: build D-sh2 d-components (for compound d through d)
        do kp1 = 5, 10
           do l = 5, 10
              jrec = min1b(1,kp1) ; k = min1b(2,kp1)
              lp1 = plus1(jrec,l)
              oshb(l,kp1,:) = oshb(lp1,k,:) - shprs(cd)%rab(jrec)*oshb(l,k,:)
           end do
        end do

        ! -----------------------------------------------------------
        ! Ket HRR: separate P(sh1) x L(sh2) from compound ket
        ! Uses shprs(ab)%rab (the PL pair's AB vector)
        ! -----------------------------------------------------------
        oshk(:,:,:,1) = oshb(5:10, 5:10, :)
        do j = 2, 4  ! P ket functions
           do jj = 1, 3
              kp1 = 1 + jj ; jp1 = plus1(jj,j)
              oshk(:,:,j,kp1) = oshk(:,:,jp1,1) - shprs(ab)%rab(jj)*oshk(:,:,j,1)
           end do
        end do

        ! Accumulate over DD primitives (no djkl on DD pair)
        oshbc(:,:,:,:) = oshbc(:,:,:,:) + oshk(:,:,2:4,1:4)

    end do  ! zzcd

    ! L-shell contraction on PL ket (pprs(zzab)%djklb)
    ddplc(:,:,:,1)   = ddplc(:,:,:,1)   + oshbc(:,:,:,1)
    ddplc(:,:,:,2:4) = ddplc(:,:,:,2:4) + oshbc(:,:,:,2:4) * pprs(zzab)%djklb

end do  ! zzab

! -----------------------------------------------------------
! matharmond on both D indices: D1 and D2 (6 cart -> 5 sph)
! -----------------------------------------------------------
do l = 1, 4
   do k = 1, 3
      do j = 1, 5
         do i = 1, 6
            tmpj(i,j,k,l) = sum(matharmond(:,j)*ddplc(i,:,k,l))
         end do
      end do
   end do
end do
do l = 1, 4
   do k = 1, 3
      do j = 1, 5
         do i = 1, 5
            ddpl_sph(i,j,k,l) = sum(matharmond(:,i)*tmpj(:,j,k,l))
         end do
      end do
   end do
end do

! -----------------------------------------------------------
! Transpose: (DD|PL) -> (PL|DD)
! epldd(P,L,D1,D2) = ddpl_sph(D1,D2,P,L)
! -----------------------------------------------------------
do l = 1, 5
   do k = 1, 5
      do j = 1, 4
         do i = 1, 3
            epldd(i,j,k,l) = ddpl_sph(k,l,i,j)
         end do
      end do
   end do
end do

return
end subroutine i2e_pldd



pure subroutine i2e_ppdl(ab,cd,eppdl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! (PP|DL) integral. Total AM = 5.
! Computed as (DL|PP) with ab<->cd swap, then transposed.
! Internally: OS on DL bra sh1=D (pair cd) using rap.
! ET bra->ket standard (+zet_b). All HRR use -rab.

integer, intent(in) :: ab,cd
real(dp), intent(out) :: eppdl(3,3,5,4)

integer :: j,l,jm1,lm1,li,lf,bigL,jj,jp1,kp1,lp1,i,k,ip1,jrec
integer :: zzab, zzcd, m
real(dp) :: ooppq, qpq, poq, delv(3), qoppq, rpq2, wx(3), rpw(3)
real(dp) :: bfac(0:5), osv(56,0:5), oset(56,10)
real(dp) :: afac(0:3)
! Bra HRR (DL pair = cd): (compound=20, L_comp=4, ket=10)
real(dp) :: oshb(20,4,10)
! Ket HRR (PP pair = ab): (D_cart=6, L=4, ket_compound=10, P_sh2=4)
real(dp) :: oshk(6,4,10,4)
! Contracted: (D_cart=6, L=4, P=3, P=3)
real(dp) :: dlppc(6,4,3,3)
! After bra DL L contraction: (D_cart=6, L=4, P=3, P=3) intermediate
real(dp) :: dlpp_kc(6,4,3,3)
real(dp) :: dlpp_sph(5,4,3,3)

dlppc = 0._dp

! Outer: DL "bra" (pair cd, has L -> djklb)
do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
    dlpp_kc = 0._dp
    ! Inner: PP "ket" (pair ab, no L)
    do zzab = shprs(ab)%zz1, shprs(ab)%zzn
        ! NB: cd is "bra", ab is "ket" internally
        ooppq = 1._dp / (pprs(zzcd)%pab + pprs(zzab)%pab)
        qoppq = pprs(zzab)%pab * ooppq
        qpq   = pprs(zzcd)%pab * qoppq
        rpq2  = sum((pprs(zzcd)%Px(:) - pprs(zzab)%Px(:))**2)
        Wx    = (pprs(zzcd)%ppx(:) + pprs(zzab)%ppx(:)) * ooppq
        rpw   = Wx - pprs(zzcd)%Px(:)

        ! OS on "bra" sh1=D (pair cd) using rap
        call boys_n(5, qpq*rpq2, bfac)
        osv(1,:) = pprs(zzcd)%kab * pprs(zzab)%kab * bfac * sqrt(ooppq)
        do m = 0, 4
           osv(2:4,m) = pprs(zzcd)%rap(:)*osv(1,m) + rpw(:)*osv(1,m+1)
        end do
        afac(0:3) = pprs(zzcd)%hpm1 * (osv(1,0:3) - qoppq*osv(1,1:4))
        do lp1 = 5, 10
           jrec = min1b(1,lp1) ; l = min1b(2,lp1)
           osv(lp1,0:3) = osv(l,0:3)*pprs(zzcd)%rap(jrec) + osv(l,1:4)*rpw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
        end do
        lf = 10
        do bigL = 3, 5
           li = lf ; lf = li + (bigL+1)*(bigL+2)/2
           m = 5 - bigL
           do lp1 = li+1, lf
              jrec = min1b(1,lp1) ; l = min1b(2,lp1)
              osv(lp1,0:m) = osv(l,0:m)*pprs(zzcd)%rap(jrec) + osv(l,1:m+1)*rpw(jrec)
              lm1 = minus1(jrec,l)
              if (lm1.eq.0) cycle
              osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp)*pprs(zzcd)%hpm1 * &
                    & (osv(lm1,0:m) - qoppq*osv(lm1,1:m+1))
           end do
        end do

        ! ET "bra"->""ket" standard (+zet_b), cd->ab
        poq  = pprs(zzcd)%pab * pprs(zzab)%pm1
        delv = pprs(zzab)%pm1 * (pprs(zzcd)%zet_b * shprs(cd)%rab(:) + &
                                  pprs(zzab)%zet_b * shprs(ab)%rab(:))
        oset(:,1) = osv(:,0)
        do l = 1, 35
           do jj = 1, 3
              lm1 = minus1(jj,l) ; lp1 = plus1(jj,l) ; jp1 = jj + 1
              oset(l,jp1) = delv(jj)*oset(l,1) - poq*oset(lp1,1)
              if (lm1.ne.0) oset(l,jp1) = oset(l,jp1) + pprs(zzab)%hpm1*real(indexps(jj,l),dp)*oset(lm1,1)
           end do
        end do
        do l = 1, 20
           do jp1 = 5, 10
              jrec = min1b(1,jp1) ; j = min1b(2,jp1)
              lp1 = plus1(jrec,l) ; jm1 = minus1(jrec,j) ; lm1 = minus1(jrec,l)
              oset(l,jp1) = delv(jrec)*oset(l,j) - poq*oset(lp1,j)
              if (jm1.ne.0) oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp)*pprs(zzab)%hpm1*oset(l,jm1)
              if (lm1.ne.0) oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp)*pprs(zzab)%hpm1*oset(lm1,j)
           end do
        end do

        ! "Bra" HRR: DL pair (cd), compound at sh1=D. -rab_cd.
        oshb(1:20,1,:) = oset(1:20,:)
        do l = 5, 10
           do jj = 1, 3
              kp1 = 1 + jj ; lp1 = plus1(jj,l)
              oshb(l,kp1,:) = oshb(lp1,1,:) - shprs(cd)%rab(jj)*oshb(l,1,:)
           end do
        end do

        ! "Ket" HRR: PP pair (ab). -rab_ab.
        oshk(:,:,:,1) = oshb(5:10,1:4,:)
        do j = 2, 4
           do jj = 1, 3
              ip1 = 1 + jj ; jp1 = plus1(jj,j)
              oshk(:,:,j,ip1) = oshk(:,:,jp1,1) - shprs(ab)%rab(jj)*oshk(:,:,j,1)
           end do
        end do

        ! Accumulate: no L on PP "ket"
        dlpp_kc = dlpp_kc + oshk(:,:,2:4,2:4)

    end do  ! zzab

    ! DL "bra" L-shell djklb contraction
    dlppc(:,1,:,:)   = dlppc(:,1,:,:)   + dlpp_kc(:,1,:,:)
    dlppc(:,2:4,:,:) = dlppc(:,2:4,:,:) + dlpp_kc(:,2:4,:,:) * pprs(zzcd)%djklb

end do  ! zzcd

! matharmond on D (first index)
do l = 1, 3
   do k = 1, 3
      do j = 1, 4
         do i = 1, 5
            dlpp_sph(i,j,k,l) = sum(matharmond(:,i) * dlppc(:,j,k,l))
         end do
      end do
   end do
end do

! Transpose (DL|PP) -> (PP|DL)
do l = 1, 4
   do k = 1, 5
      do j = 1, 3
         do i = 1, 3
            eppdl(i,j,k,l) = dlpp_sph(k,l,i,j)
         end do
      end do
   end do
end do

return
end subroutine i2e_ppdl

pure subroutine i2e_pddl(ab,cd,epddl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! (PD|DL) integral. Total AM = 6.
! Bra: PD -> sh1=P(3), sh2=D(6/5). AM=3.
! Ket: DL -> sh1=D(6/5), sh2=L(4). AM=3.
! OS on bra sh1=P using rap. ET bra->ket (3 steps, standard +zet_b).
! All compounds at sh1 -> all HRRs use -rab.
! Bra HRR: 2-step for D (same as PD|PL).
! Ket HRR: DL pair, 1-step for L.
! matharmond on both D indices.

integer, intent(in) :: ab,cd
real(dp), intent(out) :: epddl(3,5,5,4)

integer :: j,l,jm1,lm1,li,lf,bigL,jj,jp1,kp1,lp1,i,k,ip1,jrec,d_idx
integer :: zzab, zzcd, m
real(dp) :: ooppq, qpq, poq, delv(3), qoppq, rpq2, wx(3), rpw(3)
real(dp) :: bfac(0:6), osv(84,0:6), oset(84,20)
real(dp) :: afac(0:4)
real(dp) :: oshb(20,10,20)
real(dp) :: oshk(3,6,20,4)
real(dp) :: pddl_kc(3,6,6,4), pddlc(3,6,6,4)
real(dp) :: tmpk(3,6,5,4)

pddlc = 0._dp ; oset = 0.d0

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    pddl_kc = 0._dp
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        qoppq = pprs(zzcd)%pab * ooppq
        qpq   = pprs(zzab)%pab * qoppq
        rpq2  = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx    = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rpw   = Wx - pprs(zzab)%Px(:)

        ! OS on bra sh1=P using rap, up to l=6
        call boys_n(6, qpq*rpq2, bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m = 0, 5
           osv(2:4,m) = pprs(zzab)%rap(:)*osv(1,m) + rpw(:)*osv(1,m+1)
        end do
        afac(0:4) = pprs(zzab)%hpm1 * (osv(1,0:4) - qoppq*osv(1,1:5))
        do lp1 = 5, 10
           jrec = min1b(1,lp1) ; l = min1b(2,lp1)
           osv(lp1,0:4) = osv(l,0:4)*pprs(zzab)%rap(jrec) + osv(l,1:5)*rpw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           osv(lp1,0:4) = osv(lp1,0:4) + afac(0:4)
        end do
        lf = 10
        do bigL = 3, 6
           li = lf ; lf = li + (bigL+1)*(bigL+2)/2
           m = 6 - bigL
           do lp1 = li+1, lf
              jrec = min1b(1,lp1) ; l = min1b(2,lp1)
              osv(lp1,0:m) = osv(l,0:m)*pprs(zzab)%rap(jrec) + osv(l,1:m+1)*rpw(jrec)
              lm1 = minus1(jrec,l)
              if (lm1.eq.0) cycle
              osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp)*pprs(zzab)%hpm1 * &
                    & (osv(lm1,0:m) - qoppq*osv(lm1,1:m+1))
           end do
        end do

        ! ET bra->ket, 3 steps (standard +zet_b)
        poq  = pprs(zzab)%pab * pprs(zzcd)%pm1
        delv = pprs(zzcd)%pm1 * (pprs(zzab)%zet_b * shprs(ab)%rab(:) + &
                                  pprs(zzcd)%zet_b * shprs(cd)%rab(:))
        oset(:,1) = osv(:,0)
        ! Step 1: compound up to l=5
        do l = 1, 56
           do jj = 1, 3
              lm1 = minus1(jj,l) ; lp1 = plus1(jj,l) ; jp1 = jj + 1
              oset(l,jp1) = delv(jj)*oset(l,1) - poq*oset(lp1,1)
              if (lm1.ne.0) oset(l,jp1) = oset(l,jp1) + pprs(zzcd)%hpm1*real(indexps(jj,l),dp)*oset(lm1,1)
           end do
        end do
        ! Step 2: compound up to l=4
        do l = 1, 35
           do jp1 = 5, 10
              jrec = min1b(1,jp1) ; j = min1b(2,jp1)
              lp1 = plus1(jrec,l) ; jm1 = minus1(jrec,j) ; lm1 = minus1(jrec,l)
              oset(l,jp1) = delv(jrec)*oset(l,j) - poq*oset(lp1,j)
              if (jm1.ne.0) oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp)*pprs(zzcd)%hpm1*oset(l,jm1)
              if (lm1.ne.0) oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp)*pprs(zzcd)%hpm1*oset(lm1,j)
           end do
        end do
        ! Step 3: compound up to l=3
        do l = 2, 20
           do jp1 = 11, 20
              jrec = min1b(1,jp1) ; j = min1b(2,jp1)
              lp1 = plus1(jrec,l) ; jm1 = minus1s(jrec,j) ; lm1 = minus1s(jrec,l)
              oset(l,jp1) = delv(jrec)*oset(l,j) - poq*oset(lp1,j)
              if (jm1.ne.0) oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp)*pprs(zzcd)%hpm1*oset(l,jm1)
              if (lm1.ne.0) oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp)*pprs(zzcd)%hpm1*oset(lm1,j)
           end do
        end do

        ! Bra HRR: PD pair, compound at sh1. 2-step, -rab_ab.
        oshb = 0._dp
        oshb(1:20, 1, :) = oset(1:20, :)
        ! Step 1: build p on sh2
        do l = 1, 10
           do jj = 1, 3
              kp1 = jj + 1 ; lp1 = plus1(jj, l)
              oshb(l, kp1, :) = oshb(lp1, 1, :) - shprs(ab)%rab(jj)*oshb(l, 1, :)
           end do
        end do
        ! Step 2: build d on sh2
        do k = 2, 4
           do jj = 1, 3
              d_idx = plus1(jj, k)
              do l = 2, 4
                 lp1 = plus1(jj, l)
                 oshb(l, d_idx, :) = oshb(lp1, k, :) - shprs(ab)%rab(jj)*oshb(l, k, :)
              end do
           end do
        end do

        ! Ket HRR: DL pair, compound at sh1=D (from standard ET). -rab_cd.
        oshk(:,:,:,1) = oshb(2:4, 5:10, :)
        do l = 5, 10
           do jj = 1, 3
              kp1 = 1 + jj ; lp1 = plus1(jj,l)
              oshk(:,:,l,kp1) = oshk(:,:,lp1,1) - shprs(cd)%rab(jj)*oshk(:,:,l,1)
           end do
        end do

        ! Ket DL djklb contraction (inner loop)
        pddl_kc(:,:,:,1)   = pddl_kc(:,:,:,1)   + oshk(:,:,5:10,1)
        pddl_kc(:,:,:,2:4) = pddl_kc(:,:,:,2:4) + oshk(:,:,5:10,2:4) * pprs(zzcd)%djklb

    end do  ! zzcd
    pddlc = pddlc + pddl_kc
end do  ! zzab

! matharmond on both D indices
! First: ket D (third index)
do l = 1, 4
   do k = 1, 5
      do j = 1, 6
         do i = 1, 3
            tmpk(i,j,k,l) = sum(matharmond(:,k) * pddlc(i,j,:,l))
         end do
      end do
   end do
end do
! Second: bra D (second index)
do l = 1, 4
   do k = 1, 5
      do j = 1, 5
         do i = 1, 3
            epddl(i,j,k,l) = sum(matharmond(:,j) * tmpk(i,:,k,l))
         end do
      end do
   end do
end do

return
end subroutine i2e_pddl

pure subroutine i2e_pldl(ab,cd,epldl)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! (PL|DL) integral. Total AM = 5.
! Bra: PL -> sh1=P(3), sh2=L(4). AM=2.
! Ket: DL -> sh1=D(6/5), sh2=L(4). AM=3 (higher -> OS on ket sh1=D using rap).
! ET ket->bra. Compound at sh1 -> +zet_b delv.
! Both HRRs: -rab (compound at sh1 in both cases).
! Both pairs have L shells: bra djklb outer, ket djklb inner.

integer, intent(in) :: ab,cd
real(dp), intent(out) :: epldl(3,4,5,4)

integer :: j,l,jm1,lm1,li,lf,bigL,jj,jp1,kp1,lp1,i,k,ip1,jrec
integer :: zzab, zzcd, m
real(dp) :: ooppq, qpq, qop, delv(3), poppq, rpq2, wx(3), rqw(3)
real(dp) :: bfac(0:5), osv(56,0:5), oset(10,56)
real(dp) :: afac(0:3)
real(dp) :: hgpk(10,4,20)
real(dp) :: hgpb(4,10,6,4)
real(dp) :: pldl_kc(3,4,6,4), pldlc(3,4,6,4)

pldlc = 0._dp

! Outer: PL bra (L shell -> djklb_bra)
do zzab = shprs(ab)%zz1, shprs(ab)%zzn
    pldl_kc = 0._dp
    ! Inner: DL ket (L shell -> djklb_ket)
    do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
        ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
        poppq = pprs(zzab)%pab * ooppq
        qpq   = pprs(zzcd)%pab * poppq
        rpq2  = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
        Wx    = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
        rqw   = Wx - pprs(zzcd)%Px(:)

        ! OS on ket sh1=D using rap
        call boys_n(5, qpq*rpq2, bfac)
        osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
        do m = 0, 4
           osv(2:4,m) = pprs(zzcd)%rap(:)*osv(1,m) + rqw(:)*osv(1,m+1)
        end do
        afac(0:3) = (osv(1,0:3) - poppq*osv(1,1:4)) * pprs(zzcd)%hpm1
        do lp1 = 5, 10
           jrec = min1b(1,lp1) ; l = min1b(2,lp1)
           osv(lp1,0:3) = osv(l,0:3)*pprs(zzcd)%rap(jrec) + osv(l,1:4)*rqw(jrec)
           lm1 = minus1(jrec,l)
           if (lm1.eq.0) cycle
           osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
        end do
        lf = 10
        do bigL = 3, 5
           li = lf ; lf = li + (bigL+1)*(bigL+2)/2
           m = 5 - bigL
           do lp1 = li+1, lf
              jrec = min1b(1,lp1) ; l = min1b(2,lp1)
              osv(lp1,0:m) = osv(l,0:m)*pprs(zzcd)%rap(jrec) + osv(l,1:m+1)*rqw(jrec)
              lm1 = minus1(jrec,l)
              if (lm1.eq.0) cycle
              osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp)*pprs(zzcd)%hpm1 * &
                    & (osv(lm1,0:m) - poppq*osv(lm1,1:m+1))
           end do
        end do

        ! ET ket->bra. Compound at sh1 -> +zet_b.
        qop  = pprs(zzcd)%pab * pprs(zzab)%pm1
        delv = pprs(zzab)%pm1 * (pprs(zzab)%zet_b * shprs(ab)%rab(:) + &
                                  pprs(zzcd)%zet_b * shprs(cd)%rab(:))
        oset(1,:) = osv(:,0)
        do l = 1, 35
           do jj = 1, 3
              lm1 = minus1(jj,l) ; lp1 = plus1(jj,l) ; jp1 = jj + 1
              oset(jp1,l) = delv(jj)*oset(1,l) - qop*oset(1,lp1)
              if (lm1.ne.0) oset(jp1,l) = oset(jp1,l) + pprs(zzab)%hpm1*real(indexps(jj,l),dp)*oset(1,lm1)
           end do
        end do
        do l = 1, 20
           do jp1 = 5, 10
              jrec = min1b(1,jp1) ; j = min1b(2,jp1)
              lp1 = plus1(jrec,l) ; jm1 = minus1(jrec,j) ; lm1 = minus1(jrec,l)
              oset(jp1,l) = delv(jrec)*oset(j,l) - qop*oset(j,lp1)
              if (jm1.ne.0) oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,j),dp)*pprs(zzab)%hpm1*oset(jm1,l)
              if (lm1.ne.0) oset(jp1,l) = oset(jp1,l) + real(indexps(jrec,l),dp)*pprs(zzab)%hpm1*oset(j,lm1)
           end do
        end do

        ! Ket HRR: DL pair, compound at sh1=D, build sh2=L. Sign: -rab_cd.
        hgpk(:,1,:) = oset(:,1:20)
        do l = 5, 10
           do jj = 1, 3
              kp1 = 1 + jj ; lp1 = plus1(jj,l)
              hgpk(:,kp1,l) = hgpk(:,1,lp1) - shprs(cd)%rab(jj)*hgpk(:,1,l)
           end do
        end do
        ! Extract D(5:10) x L(1:4), reorganise
        do k = 1, 4
           hgpb(1,:,:,k) = hgpk(:,k,5:10)
        end do

        ! Bra HRR: PL pair, compound at sh1. Sign: -rab_ab.
        ! Build sh2=L components (S already in compound, P via 1-step HRR)
        do l = 1, 4
           do jj = 1, 3
              ip1 = 1 + jj ; lp1 = plus1(jj,l)
              hgpb(ip1,l,:,:) = hgpb(1,lp1,:,:) - shprs(ab)%rab(jj)*hgpb(1,l,:,:)
           end do
        end do

        ! Ket DL djklb (inner loop)
        do jj = 1, 3
           pldl_kc(jj,:,:,1)   = pldl_kc(jj,:,:,1)   + hgpb(1:4,jj+1,:,1)
           pldl_kc(jj,:,:,2:4) = pldl_kc(jj,:,:,2:4) + hgpb(1:4,jj+1,:,2:4) * pprs(zzcd)%djklb
        end do
    end do  ! zzcd

    ! Bra PL djklb (outer loop)
    pldlc(:,1,:,:)   = pldlc(:,1,:,:)   + pldl_kc(:,1,:,:)
    pldlc(:,2:4,:,:) = pldlc(:,2:4,:,:) + pldl_kc(:,2:4,:,:) * pprs(zzab)%djklb

end do  ! zzab

! matharmond on D (third index)
do l = 1, 4
   do k = 1, 5
      do j = 1, 4
         do i = 1, 3
            epldl(i,j,k,l) = sum(matharmond(:,k) * pldlc(i,j,:,l))
         end do
      end do
   end do
end do

return
end subroutine i2e_pldl


pure subroutine i2e_pdll(ab,cd,epdll)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! (PD|LL) integral. Total AM = 5.
! Bra: PD -> sh1=P(3), sh2=D(6/5). AM=3 (higher -> OS on bra sh1=P using rap).
! Ket: LL -> sh1=L(4), sh2=L(4). AM=2.
! ET bra->ket (standard, +zet_b delv). All compounds at sh1 -> all HRRs use -rab.
! Bra HRR: 2-step to build D on sh2 (same as PD|PL).
! Ket HRR: LL pair. LL contraction: djkla/djklb/djklab.

integer, intent(in) :: ab,cd
real(dp), intent(out) :: epdll(3,5,4,4)

integer :: j,l,jm1,lm1,li,lf,bigL,jj,jp1,kp1,lp1,i,k,ip1,jrec,d_idx
integer :: zzab, zzcd, m
real(dp) :: ooppq, qpq, poq, delv(3), qoppq, rpq2, wx(3), rpw(3)
real(dp) :: bfac(0:5), osv(56,0:5), oset(56,10)
real(dp) :: afac(0:3)
real(dp) :: oshb(20,10,10)
real(dp) :: oshk(3,6,10,4)
real(dp) :: pdllc(3,6,4,4)

pdllc = 0._dp

do zzab = shprs(ab)%zz1, shprs(ab)%zzn
   do zzcd = shprs(cd)%zz1, shprs(cd)%zzn
      ooppq = 1._dp / (pprs(zzab)%pab + pprs(zzcd)%pab)
      qoppq = pprs(zzcd)%pab * ooppq
      qpq   = pprs(zzab)%pab * qoppq
      rpq2  = sum((pprs(zzab)%Px(:) - pprs(zzcd)%Px(:))**2)
      Wx    = (pprs(zzab)%ppx(:) + pprs(zzcd)%ppx(:)) * ooppq
      rpw   = Wx - pprs(zzab)%Px(:)

      ! OS on bra sh1=P using rap
      call boys_n(5, qpq*rpq2, bfac)
      osv(1,:) = pprs(zzab)%kab * pprs(zzcd)%kab * bfac * sqrt(ooppq)
      do m = 0, 4
         osv(2:4,m) = pprs(zzab)%rap(:)*osv(1,m) + rpw(:)*osv(1,m+1)
      end do
      afac(0:3) = pprs(zzab)%hpm1 * (osv(1,0:3) - qoppq*osv(1,1:4))
      do lp1 = 5, 10
         jrec = min1b(1,lp1) ; l = min1b(2,lp1)
         osv(lp1,0:3) = osv(l,0:3)*pprs(zzab)%rap(jrec) + osv(l,1:4)*rpw(jrec)
         lm1 = minus1(jrec,l)
         if (lm1.eq.0) cycle
         osv(lp1,0:3) = osv(lp1,0:3) + afac(0:3)
      end do
      lf = 10
      do bigL = 3, 5
         li = lf ; lf = li + (bigL+1)*(bigL+2)/2
         m = 5 - bigL
         do lp1 = li+1, lf
            jrec = min1b(1,lp1) ; l = min1b(2,lp1)
            osv(lp1,0:m) = osv(l,0:m)*pprs(zzab)%rap(jrec) + osv(l,1:m+1)*rpw(jrec)
            lm1 = minus1(jrec,l)
            if (lm1.eq.0) cycle
            osv(lp1,0:m) = osv(lp1,0:m) + real(indexps(jrec,l),dp)*pprs(zzab)%hpm1 * &
                  & (osv(lm1,0:m) - qoppq*osv(lm1,1:m+1))
         end do
      end do

      ! ET bra->ket (standard, +zet_b)
      poq  = pprs(zzab)%pab * pprs(zzcd)%pm1
      delv = pprs(zzcd)%pm1 * (pprs(zzab)%zet_b * shprs(ab)%rab(:) + &
                                pprs(zzcd)%zet_b * shprs(cd)%rab(:))
      oset(:,1) = osv(:,0)
      do l = 1, 35
         do jj = 1, 3
            lm1 = minus1(jj,l) ; lp1 = plus1(jj,l) ; jp1 = jj + 1
            oset(l,jp1) = delv(jj)*oset(l,1) - poq*oset(lp1,1)
            if (lm1.ne.0) oset(l,jp1) = oset(l,jp1) + pprs(zzcd)%hpm1*real(indexps(jj,l),dp)*oset(lm1,1)
         end do
      end do
      do l = 1, 20
         do jp1 = 5, 10
            jrec = min1b(1,jp1) ; j = min1b(2,jp1)
            lp1 = plus1(jrec,l) ; jm1 = minus1(jrec,j) ; lm1 = minus1(jrec,l)
            oset(l,jp1) = delv(jrec)*oset(l,j) - poq*oset(lp1,j)
            if (jm1.ne.0) oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,j),dp)*pprs(zzcd)%hpm1*oset(l,jm1)
            if (lm1.ne.0) oset(l,jp1) = oset(l,jp1) + real(indexps(jrec,l),dp)*pprs(zzcd)%hpm1*oset(lm1,j)
         end do
      end do

      ! Bra HRR: PD pair, compound at sh1. 2-step, -rab_ab.
      ! Same as i2e_pdpl.
      oshb = 0._dp
      oshb(1:20, 1, :) = oset(1:20, :)
      ! Step 1: build p on sh2
      do l = 1, 10
         do jj = 1, 3
            kp1 = jj + 1 ; lp1 = plus1(jj, l)
            oshb(l, kp1, :) = oshb(lp1, 1, :) - shprs(ab)%rab(jj)*oshb(l, 1, :)
         end do
      end do
      ! Step 2: build d on sh2
      do k = 2, 4
         do jj = 1, 3
            d_idx = plus1(jj, k)
            do l = 2, 4
               lp1 = plus1(jj, l)
               oshb(l, d_idx, :) = oshb(lp1, k, :) - shprs(ab)%rab(jj)*oshb(l, k, :)
            end do
         end do
      end do

      ! Ket HRR: LL pair, compound at sh1 (from standard ET). -rab_cd.
      oshk(:,:,:,1) = oshb(2:4, 5:10, :)
      do j = 1, 4
         do jj = 1, 3
            ip1 = 1 + jj ; jp1 = plus1(jj,j)
            oshk(:,:,j,ip1) = oshk(:,:,jp1,1) - shprs(cd)%rab(jj)*oshk(:,:,j,1)
         end do
      end do

      ! LL contraction
      pdllc(:,:,1,1)     = pdllc(:,:,1,1)     + oshk(:,:,1,1)
      pdllc(:,:,2:4,1)   = pdllc(:,:,2:4,1)   + oshk(:,:,2:4,1)   * pprs(zzcd)%djkla
      pdllc(:,:,1,2:4)   = pdllc(:,:,1,2:4)   + oshk(:,:,1,2:4)   * pprs(zzcd)%djklb
      pdllc(:,:,2:4,2:4) = pdllc(:,:,2:4,2:4) + oshk(:,:,2:4,2:4) * pprs(zzcd)%djklab
   end do
end do

! matharmond on D (second index)
do l = 1, 4
   do k = 1, 4
      do j = 1, 5
         do i = 1, 3
            epdll(i,j,k,l) = sum(matharmond(:,j) * pdllc(i,:,k,l))
         end do
      end do
   end do
end do

return
end subroutine i2e_pdll

end module mixed_s_p_d_l_terms
