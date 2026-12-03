module one_electron_terms
! One-electron integral routines: overlap (S), kinetic energy (T),
! and nuclear attraction (V) for all shell-pair type combinations:
! SS, SP, SD, SL, PP, PD, PL, DD, DL, LL.
!
! Each subroutine receives a shell-pair index ab into the unified shprs(:)
! array and loops over significant primitive pairs pprs_tmp(shprs_tmp(ab)%zz1..zzn).
! Output arrays are in the spherical harmonic basis for d functions,
! Cartesian for s/p/L, matching the two-electron integral conventions.
use constants
implicit none

contains

pure subroutine s_s_1e_terms(ab, s, t, v)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab
real(dp), intent(out) :: s, t, v

integer :: nuc, zzab
real(dp) :: sterm, tterm, vterm
real(dp) :: fac1, fac3, fac5
real(dp) :: Cx(3),zc, rpc2, qr2

sterm=0._dp
tterm=0._dp
vterm=0._dp
do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn
    fac1 = pi32 / (pprs_tmp(zzab)%pab)**1.5_dp * pprs_tmp(zzab)%ddab
    sterm = sterm + fac1 * pprs_tmp(zzab)%expfac
    fac3 = 3._dp - 2._dp * pprs_tmp(zzab)%qr2
    tterm = tterm + pprs_tmp(zzab)%qab * fac3 * fac1 * pprs_tmp(zzab)%expfac
    fac3 = -fourpi * pprs_tmp(zzab)%hpm1 * pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab
    do nuc =1,natom
       Cx=atcoords(nuc,:)
       zc=nuccharges(nuc)
       rpc2=sum((Cx-pprs_tmp(zzab)%Px(:))**2)
       call boys_0(pprs_tmp(zzab)%pab*rpc2,fac5)
       vterm=vterm+fac3*zc*fac5
    end do
end do
s=sterm
t=tterm
v=vterm

end subroutine s_s_1e_terms


pure subroutine s_p_1e_terms(ab,s,t,v)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! Here the p function is assumed to be on the second atom
! For overlap, we use the simple recurrence in 1 dimension: S_sp=S_ss * R_ap

integer, intent(in) :: ab
real(dp), intent(out) :: s(3), t(3), v(3)

integer :: nuc, zzab
real(dp) :: sss, ssp(3),tss, vssm(0:1)
real(dp) :: fac1, fac2, fac3, bfuncs(0:1)
real(dp) :: Cx(3), zc, rcp(3), rcp2, vterm(3)

s=0._dp
t=0._dp
v=0._dp
do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn
    ! Start with the s-s overlap
    fac1 = pi32 / (pprs_tmp(zzab)%pab)**1.5_dp * pprs_tmp(zzab)%ddab
    sss = fac1 * pprs_tmp(zzab)%expfac

    ! Then use recursion to get the s-p overlaps from the ss overlaps
    ssp(:) = sss * pprs_tmp(zzab)%rbp
    s=s+ssp

    ! Then use recursion to get s-p kinetic integrals from s-s and s-p overlaps and s-s kinetic
    fac2 = pprs_tmp(zzab)%qab * (3._dp - 2._dp*pprs_tmp(zzab)%qr2)
    tss = fac2 * sss
    t = t + pprs_tmp(zzab)%rbp * tss + 2._dp * pprs_tmp(zzab)%qab * ssp

    ! Then use recursion to get s-p nuclear Coulomb integrals from s-s m=1 and m=0 integrals
    fac3 = -2._dp * sqrt(pprs_tmp(zzab)%pab / pi) * sss
    vterm=0._dp
    do nuc=1,natom
      Cx = atcoords(nuc,:)
      zc = nuccharges(nuc)
      rcp = pprs_tmp(zzab)%Px - Cx
      rcp2 = sum(rcp**2)
      call boys_1(pprs_tmp(zzab)%pab * rcp2,bfuncs)
      vssm = fac3 * bfuncs
      vterm = vterm + zc * (pprs_tmp(zzab)%rbp * vssm(0) - rcp * vssm(1))
    end do
    v=v+vterm
end do

end subroutine s_p_1e_terms


pure subroutine s_d_1e_terms(ab,s,t,v)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab
real(dp), intent(out) :: s(5), t(5), v(5)

integer :: nuc, zzab, ii, jj, j, jm1, jp1, m, jrec
real(dp) :: fac1, fac2, fac3, efac
real(dp) :: Cx(3),zc, rcp(3), rcp2, qr2, q
real(dp) :: smat(10), tmat(10),vmat(10,0:2), csmat(6),ctmat(6),cvmat(6)
real(dp) :: rbp(3), bfac(0:2)

csmat=0._dp
ctmat=0._dp
cvmat=0._dp

do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn
    ! Start as usual with the S-S overlap
    fac1 = pi32 * pprs_tmp(zzab)%pm1**1.5_dp
    efac = pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab
    smat(1) = efac * fac1

    ! Use recursion to get the s-d overlaps from the ss and sp overlaps
    smat(2:4) = smat(1) * pprs_tmp(zzab)%rbp(:)
    fac2 = pprs_tmp(zzab)%hpm1 * smat(1)
    do jp1 = 5, 10
       jrec = min1b(1,jp1)
       j = min1b(2,jp1)
       smat(jp1) = smat(j) * pprs_tmp(zzab)%rbp(jrec)
       jm1 = minus1s(jrec,j)
       if (jm1.eq.0) cycle
       smat(jp1) = smat(jp1) + fac2
    end do
    csmat = csmat + smat(5:10)

    ! Now use recursion for the s-d kinetic integrals
    fac3 = pprs_tmp(zzab)%qab * (3._dp - 2._dp * pprs_tmp(zzab)%qr2)
    tmat(1) = fac3 * smat(1)
    tmat(2:4) = pprs_tmp(zzab)%rbp(:) * tmat(1) + 2._dp * pprs_tmp(zzab)%qab * smat(2:4)
    q = pprs_tmp(zzab)%qab
    tmat(5) = pprs_tmp(zzab)%rbp(1) * tmat(2) + pprs_tmp(zzab)%hpm1 * tmat(1) +  &
        & 2._dp * q * (smat(5) - smat(1) / (2._dp * pprs_tmp(zzab)%zet_b))
    tmat(6) = pprs_tmp(zzab)%rbp(2) * tmat(2) + 2._dp * q * smat(6)
    tmat(7) = pprs_tmp(zzab)%rbp(3) * tmat(2) + 2._dp * q * smat(7)
    tmat(8) = pprs_tmp(zzab)%rbp(2) * tmat(3) + pprs_tmp(zzab)%hpm1 * tmat(1) +  &
        & 2._dp * q * (smat(8) - smat(1) / (2._dp * pprs_tmp(zzab)%zet_b))
    tmat(9) = pprs_tmp(zzab)%rbp(3) * tmat(3) + 2._dp * q * smat(9)
    tmat(10) = pprs_tmp(zzab)%rbp(3) * tmat(4) + pprs_tmp(zzab)%hpm1 * tmat(1) +  &
        & 2._dp * q * (smat(10) - smat(1) / (2._dp * pprs_tmp(zzab)%zet_b))
    ctmat = ctmat + tmat(5:10)

    ! Finally use recursion to get s-d nuclear Coulomb integrals
    fac1 = 2._dp * sqrt(pprs_tmp(zzab)%pab / PI)
    do nuc = 1, natom
      vmat = 0._dp
      Cx = atcoords(nuc,:)
      zc = nuccharges(nuc)
      rcp = pprs_tmp(zzab)%Px(:) - Cx
      rcp2 = sum(rcp**2)
      call boys_2(pprs_tmp(zzab)%pab * rcp2,bfac)
      vmat(1,:) = -zc * fac1 * smat(1) * bfac(:)
      do m = 0, 1
        vmat(2:4,m) = pprs_tmp(zzab)%rbp(:) * vmat(1,m) - rcp(:) * vmat(1,m+1)
      end do
      fac2 = (vmat(1,0) - vmat(1,1)) * pprs_tmp(zzab)%hpm1
      do jp1 = 5, 10
         jj = min1b(1,jp1)
         j = min1b(2,jp1)
         vmat(jp1,0) = pprs_tmp(zzab)%rbp(jj) * vmat(j,0) - rcp(jj) * vmat(j,1)
         jm1 = minus1s(jj,j)
         if (jm1.eq.0) cycle
         vmat(jp1,0) = vmat(jp1,0) + fac2
      end do
      cvmat = cvmat + vmat(5:10,0)
    end do
end do

! now contract to form spherical harmonics. Rem: Cartesians:
!     0    1    2    3    4    5    6    7    8    9   10
!     /    s    x    y    z   xx   xy   xz   yy   yz   zz
! Spherical harmonics: 1=z2,2=xz,3=yz,4=x2-y2,5=xy
do ii = 1, 5
  s(ii) = sum(csmat(:) * matharmond(:,ii))
  t(ii) = sum(ctmat(:) * matharmond(:,ii))
  v(ii) = sum(cvmat(:) * matharmond(:,ii))
end do

end subroutine s_d_1e_terms


pure subroutine s_l_1e_terms(ab,s,t,v)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

! Here the l shell is assumed to be on the second atom
! (s|s) (s|T|s) and (s|V|s) integrals output first, then px, py, pz
! For overlap, we use the simple recurrence in 1 dimension: S_sp=S_ss * R_ap

integer, intent(in) :: ab
real(dp), intent(out) :: s(4), t(4), v(4)

integer :: nuc, zzab
real(dp) :: sss, ssp(3),tss, rbp(3), vssm(0:1)
real(dp) :: fac1, fac2, fac3, bfuncs(0:1), gg
real(dp) :: Cx(3),zc, rcp(3), rcp2, efac, qr2,vterm(4)

s=0._dp ; t=0._dp ; v=0._dp
do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn
    ! Start with the s-s overlap
    fac1 = pi32 / (pprs_tmp(zzab)%pab)**1.5_dp        
    efac = pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab
    sss = efac * fac1
    s(1) = s(1) + sss

    ! Then use recursion to get the s-p overlaps from the ss overlaps
    ssp(:) = sss * pprs_tmp(zzab)%rbp(:) * pprs_tmp(zzab)%djklb
    s(2:4) = s(2:4) + ssp

    ! Then use recursion to get s-p kinetic integrals from s-s and s-p overlaps and s-s kinetic
    fac2 = pprs_tmp(zzab)%qab * (3._dp - 2._dp*pprs_tmp(zzab)%qr2)
    tss = fac2 * sss
    t(1) = t(1) + tss
    t(2:4) = t(2:4) + (pprs_tmp(zzab)%djklb * pprs_tmp(zzab)%rbp(:) * tss + 2._dp * pprs_tmp(zzab)%qab * ssp)

    ! Then use recursion to get s-p nuclear Coulomb integrals from s-s m=1 and m=0 integrals
    fac3 = -2._dp * sqrt(pprs_tmp(zzab)%pab / pi) * sss
    vterm = 0._dp
    do nuc = 1, natom
      Cx = atcoords(nuc,:)
      zc = nuccharges(nuc)
      rcp = pprs_tmp(zzab)%Px(:) - Cx
      rcp2 = sum(rcp**2)
      call boys_1(pprs_tmp(zzab)%pab * rcp2,bfuncs)
      vssm = fac3 * bfuncs
      vterm(1) = vterm(1) + zc * vssm(0)
      vterm(2:4) = vterm(2:4) + zc * pprs_tmp(zzab)%djklb * (pprs_tmp(zzab)%rbp(:) * vssm(0) - rcp * vssm(1))
    end do
    v=v+vterm
end do

end subroutine s_l_1e_terms


pure subroutine p_p_1e_terms(ab,s,t,v)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab
real(dp), intent(out) :: s(3,3), t(3,3), v(3,3)

integer :: nuc, zzab, ii, jj
real(dp) :: fac1, fac2, fac3
real(dp) :: Cx(3),zc, rcp(3), rcp2, efac, qr2
real(dp) :: sss, ssp(3),tss,tsp(3), spp(3,3), vsp0(3),vsp1(3),vpp(3,3)
real(dp) :: vssm(0:2)

s=0._dp
t=0._dp
v=0._dp
do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn
    fac1 = pi32 / (pprs_tmp(zzab)%pab)**1.5_dp * pprs_tmp(zzab)%ddab
    sss = fac1 * pprs_tmp(zzab)%expfac

    ! Use recursion to get the p-p overlaps from the ss and sp overlaps
    ! First recurse over ket, then bra
    ssp(:) = sss * pprs_tmp(zzab)%rbp
    fac1 = pprs_tmp(zzab)%hpm1 * sss
    do jj=1,3
      spp(:,jj) = ssp(jj) * pprs_tmp(zzab)%rap(:)
      spp(jj,jj) = spp(jj,jj) + fac1
    end do
    s = s + spp

    ! Then use recursion to get p-p kinetic integrals from s-s and s-p overlaps and s-s kinetic
    ! First recurse over ket, then bra
    fac2 = pprs_tmp(zzab)%qab * (3._dp - 2._dp * pprs_tmp(zzab)%qr2)
    tss = fac2 * sss
    tsp = pprs_tmp(zzab)%rbp * tss + 2._dp * pprs_tmp(zzab)%qab * ssp

    fac3 = fac2 * fac1
    do ii=1,3
      do jj=1,3
        t(ii,jj) = t(ii,jj) + tsp(jj) * pprs_tmp(zzab)%rap(ii)
      end do
      t(ii,ii) = t(ii,ii) + fac3
    end do
    t = t + 2._dp * pprs_tmp(zzab)%qab * spp

    ! Finally use recursion to get p-p nuclear Coulomb integrals
    vpp=0._dp
    do nuc = 1, natom
      Cx = atcoords(nuc,:)
      zc = nuccharges(nuc)
      rcp = pprs_tmp(zzab)%Px - Cx
      rcp2 = sum(rcp**2)
      call boys_2(pprs_tmp(zzab)%pab * rcp2,vssm)
      vsp0 = pprs_tmp(zzab)%rbp * vssm(0) - rcp * vssm(1)
      vsp1 = pprs_tmp(zzab)%rbp * vssm(1) - rcp * vssm(2)
      do ii=1,3
        do jj=1,3
          vpp(ii,jj) = vpp(ii,jj) + zc * (pprs_tmp(zzab)%rap(ii) * vsp0(jj) - rcp(ii) * vsp1(jj))
        end do
        vpp(ii,ii) = vpp(ii,ii) + zc * pprs_tmp(zzab)%hpm1 * (vssm(0) - vssm(1))
      end do
    end do
    fac3 = -fourpi * pprs_tmp(zzab)%hpm1 * pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab
    v = v + vpp * fac3
end do

end subroutine p_p_1e_terms


pure subroutine p_d_1e_terms(ab,s,t,v)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab
real(dp), intent(out) :: s(3,5), t(3,5), v(3,5)

integer :: nuc, zzab, ii, jj, jp1, j, jm1, ip1,i,im1, m
real(dp) :: fac1, fac2, fac3, q
real(dp) :: Cx(3),zc, rcp(3), rcp2
real(dp) :: smat(4,10), tmat(4,10),vmat(4,10,0:3), csmat(3,6),ctmat(3,6),cvmat(3,6)
real(dp) :: bfac(0:3)

csmat=0._dp
ctmat=0._dp
cvmat=0._dp

do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn
    fac1 = pi32 * pprs_tmp(zzab)%pm1**1.5_dp
    smat(1,1) = pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab * fac1

    ! Use recursion to get the s-d overlaps from the ss and sp overlaps
    smat(1,2:4) = smat(1,1) * pprs_tmp(zzab)%rbp(:)
    fac2 = pprs_tmp(zzab)%hpm1 * smat(1,1)
    do jp1 = 5, 10
       jj = min1b(1,jp1)
       j = min1b(2,jp1)
       smat(1,jp1) = smat(1,j) * pprs_tmp(zzab)%rbp(jj)
       jm1=minus1s(jj,j)
       if (jm1.eq.0) cycle
       smat(1,jp1) = smat(1,jp1) + fac2
    end do
    do jj=1,3
      smat(1+jj,:) = pprs_tmp(zzab)%rap(jj) * smat(1,:)
      do i = 2, 10
        im1 = minus1s(jj,i)
        if (im1.eq.0) cycle
        smat(1+jj,i) = smat(1+jj,i) + smat(1,im1) * pprs_tmp(zzab)%hpm1 * real(indexps(jj,i),dp)
      end do
    end do
    csmat = csmat + smat(2:4,5:10)

    ! Now use recursion for the s-d kinetic integrals
    fac3 = pprs_tmp(zzab)%qab * (3._dp - 2._dp * pprs_tmp(zzab)%qr2)
    tmat(1,1) = fac3 * smat(1,1)
    tmat(1,2:4) = pprs_tmp(zzab)%rbp(:) * tmat(1,1) + 2._dp * pprs_tmp(zzab)%qab * smat(1,2:4)
    q = pprs_tmp(zzab)%qab
    tmat(1,5) = pprs_tmp(zzab)%rbp(1) * tmat(1,2) + pprs_tmp(zzab)%hpm1 * tmat(1,1) + &
         & 2._dp * q * (smat(1,5) - smat(1,1) / (2._dp * pprs_tmp(zzab)%zet_b))
    tmat(1,6) = pprs_tmp(zzab)%rbp(2) * tmat(1,2) + 2._dp * q * smat(1,6)
    tmat(1,7) = pprs_tmp(zzab)%rbp(3) * tmat(1,2) + 2._dp * q * smat(1,7)
    tmat(1,8) = pprs_tmp(zzab)%rbp(2) * tmat(1,3) + pprs_tmp(zzab)%hpm1 * tmat(1,1) + &
         & 2._dp * q * (smat(1,8) - smat(1,1) / (2._dp * pprs_tmp(zzab)%zet_b))
    tmat(1,9) = pprs_tmp(zzab)%rbp(3) * tmat(1,3) + 2._dp * q * smat(1,9)
    tmat(1,10) = pprs_tmp(zzab)%rbp(3) * tmat(1,4) + pprs_tmp(zzab)%hpm1 * tmat(1,1) + &
         & 2._dp * q * (smat(1,10) - smat(1,1) / (2._dp * pprs_tmp(zzab)%zet_b))
    do j=2,10
      tmat(2:4,j) = pprs_tmp(zzab)%rap(:) * tmat(1,j) + 2._dp * q * smat(2:4,j)
      do jj=1,3
        ip1=jj+1
        jm1=minus1s(jj,j)
        if (jm1.eq.0) cycle
        tmat(ip1,j) = tmat(ip1,j) + pprs_tmp(zzab)%hpm1 * tmat(1,jm1) * real(indexps(jj,j),dp)
      end do
    end do
    ctmat = ctmat + tmat(2:4,5:10)

    ! Finally use recursion to get p-d nuclear Coulomb integrals

    fac1 = 2._dp * sqrt(pprs_tmp(zzab)%pab / PI)
    do nuc = 1, natom
      vmat = 0._dp
      Cx = atcoords(nuc,:)
      zc = nuccharges(nuc)
      rcp = pprs_tmp(zzab)%Px(:) - Cx
      rcp2 = sum(rcp**2)
      call boys_n(3,pprs_tmp(zzab)%pab * rcp2,bfac)
      vmat(1,1,:) = -zc * fac1 * smat(1,1) * bfac(:)
      do m = 0, 2
         vmat(1,2:4,m) = pprs_tmp(zzab)%rbp(:) * vmat(1,1,m) - rcp(:) * vmat(1,1,m+1)
      end do
      do jp1 = 5, 10
          jj = min1b(1,jp1)
          j = min1b(2,jp1)
          vmat(1,jp1,0:1) = pprs_tmp(zzab)%rbp(jj) * vmat(1,j,0:1) - rcp(jj) * vmat(1,j,1:2)
          jm1 = minus1s(jj,j)
          if (jm1.eq.0) cycle
          vmat(1,jp1,0:1) = vmat(1,jp1,0:1) + pprs_tmp(zzab)%hpm1 * (vmat(1,1,0:1) - vmat(1,1,1:2))
      end do
      do jj=1, 3
        ip1 = jj + 1
        do j = 2, 10
          vmat(ip1,j,0) = pprs_tmp(zzab)%rap(jj) * vmat(1,j,0) - rcp(jj) * vmat(1,j,1)
          jm1 = minus1s(jj,j)
          if (jm1.eq.0) cycle
          vmat(ip1,j,0) = vmat(ip1,j,0) + pprs_tmp(zzab)%hpm1 * real(indexps(jj,j),dp) * (vmat(1,jm1,0) - vmat(1,jm1,1))
        end do
      end do
      cvmat = cvmat + vmat(2:4,5:10,0)
    end do
end do

do ii=1,3
  do jj=1,5
    s(ii,jj) = sum(csmat(ii,:) * matharmond(:,jj))
    t(ii,jj) = sum(ctmat(ii,:) * matharmond(:,jj))
    v(ii,jj) = sum(cvmat(ii,:) * matharmond(:,jj))
  end do
end do

return
end subroutine p_d_1e_terms



pure subroutine p_l_1e_terms(ab,so,to,vo)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab
real(dp), intent(out) :: so(3,4), to(3,4), vo(3,4)

integer :: nuc, zzab, ii, jj
real(dp) :: fac1, fac2, fac3
real(dp) :: Cx(3),zc, rcp(3), rcp2, efac
real(dp) :: sss, ssp(3),tss,tsp(3), spp(3,3), vsp0(3),vsp1(3),vmat(4,4)
real(dp) :: tpp(3,3), sps(3), tps(3)
real(dp) :: vssm(0:2), s(4,4), t(4,4), v(4,4)

s=0._dp ; t=0._dp ; v=0._dp
do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn
    fac1 = pi32 / (pprs_tmp(zzab)%pab)**1.5_dp      
    efac = pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab

    ! Use recursion to get the p-p overlaps from the ss and sp overlaps
    ! First recurse over ket, then bra
    sss = efac * fac1
    s(1,1) = s(1,1) + sss
    sps = sss * pprs_tmp(zzab)%rap(:)
    ssp = sss * pprs_tmp(zzab)%rbp(:)
    s(2:4,1) = s(2:4,1) + sps
    s(1,2:4) = s(1,2:4) + ssp * pprs_tmp(zzab)%djklb
    fac1 = pprs_tmp(zzab)%hpm1 * sss
    do ii=1,3
      do jj=1,3
        spp(ii,jj) = ssp(jj) * pprs_tmp(zzab)%rap(ii)
      end do
      spp(ii,ii) = spp(ii,ii) + fac1
    end do
    s(2:4,2:4) = s(2:4,2:4) + spp * pprs_tmp(zzab)%djklb

    ! Then use recursion to get p-p kinetic integrals from s-s and s-p overlaps and s-s kinetic
    ! First recurse over ket, then bra
    fac2 = pprs_tmp(zzab)%qab * (3._dp - 2._dp * pprs_tmp(zzab)%qr2)
    tss = fac2 * sss
    t(1,1) = t(1,1) + tss
    tps = pprs_tmp(zzab)%rap(:) * tss + 2._dp * pprs_tmp(zzab)%qab * sps
    t(2:4,1) = t(2:4,1) + tps
    tsp = pprs_tmp(zzab)%rbp(:) * tss + 2._dp * pprs_tmp(zzab)%qab * ssp
    t(1,2:4) = t(1,2:4) + tsp * pprs_tmp(zzab)%djklb
    fac3 = fac2 * fac1
    do ii = 1, 3
      do jj = 1, 3
        tpp(ii,jj) = tsp(jj) * pprs_tmp(zzab)%rap(ii)
      end do
      tpp(ii,ii) = tpp(ii,ii) + fac3
    end do
    tpp = tpp + 2._dp * pprs_tmp(zzab)%qab * spp
    t(2:4,2:4) = t(2:4,2:4) + tpp * pprs_tmp(zzab)%djklb

    ! Finally use recursion to get p-p nuclear Coulomb integrals
    vmat = 0._dp
    do nuc = 1, natom
      Cx = atcoords(nuc,:)
      zc = nuccharges(nuc)
      rcp = pprs_tmp(zzab)%Px(:) - Cx
      rcp2 = sum(rcp**2)
      call boys_2(pprs_tmp(zzab)%pab * rcp2,vssm)
      vssm = vssm * zc
      vmat(1,1) = vmat(1,1) + vssm(0)
      vsp0 = pprs_tmp(zzab)%rbp * vssm(0) - rcp * vssm(1)
      vsp1 = pprs_tmp(zzab)%rbp * vssm(1) - rcp * vssm(2)
      vmat(1,2:4) = vmat(1,2:4) + vsp0 * pprs_tmp(zzab)%djklb
      vmat(2:4,1) = vmat(2:4,1) + (pprs_tmp(zzab)%rap * vssm(0) - rcp * vssm(1))
      do ii=1,3
        do jj=1,3
          vmat(1+ii,1+jj) = vmat(1+ii,1+jj) + (pprs_tmp(zzab)%rap(ii) * vsp0(jj) - rcp(ii) * vsp1(jj)) * pprs_tmp(zzab)%djklb
        end do
        vmat(1+ii,1+ii) = vmat(1+ii,1+ii) + pprs_tmp(zzab)%hpm1 * (vssm(0) - vssm(1)) * pprs_tmp(zzab)%djklb
      end do
    end do
    fac3 = -2._dp * PI / pprs_tmp(zzab)%pab * pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab
    v = v + vmat * fac3
end do
so = s(2:4,:)
to = t(2:4,:)
vo = v(2:4,:)

end subroutine p_l_1e_terms


pure subroutine d_d_1e_terms(ab,s,t,v)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab
real(dp), intent(out) :: s(5,5), t(5,5), v(5,5)

integer :: nuc, zzab, ii, jj, jp1, j, jm1, ip1, i, im1, m, jrec
real(dp) :: fac1
real(dp) :: Cx(3),zc, rcp(3), rcp2, q, efac
real(dp) :: smat(10,10), tmat(10,10), vmat(10,10,0:4), csmat(6,6), ctmat(6,6), cvmat(6,6)
real(dp) :: bfac(0:4), smatl(6,5), tmatl(6,5), vmatl(6,5)

csmat = 0._dp
ctmat = 0._dp
cvmat = 0._dp

do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn
    q = pprs_tmp(zzab)%qab
    fac1 = (pi * pprs_tmp(zzab)%pm1)**(1.5_dp)
    efac = pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab
    smat(1,1) = fac1 * efac
    smat(1,2:4) = pprs_tmp(zzab)%rbp(:) * smat(1,1)
    smat(2:4,1) = pprs_tmp(zzab)%rap(:) * smat(1,1)
    do jp1 = 5, 10
       jrec = min1b(1,jp1)
       j = min1b(2,jp1)
       smat(1,jp1) = pprs_tmp(zzab)%rbp(jrec) * smat(1,j)
       jm1 = minus1s(jrec,j)
       if (jm1.eq.0) cycle
       smat(1,jp1) = smat(1,jp1) + pprs_tmp(zzab)%hpm1 * smat(1,jm1)
    end do
    do jj = 1, 3
       ip1 = jj + 1
       smat(ip1,:) = pprs_tmp(zzab)%rap(jj) * smat(1,:)
       do j = 2, 10
          jm1=minus1s(jj,j)
          if (jm1.eq.0) cycle
          smat(ip1,j) = smat(ip1,j) + pprs_tmp(zzab)%hpm1 * smat(1,jm1) * real(indexps(jj,j),dp)
       end do
    end do
    do ip1 = 5, 10
       jrec = min1b(1,ip1)
       i = min1b(2,ip1)
       smat(ip1,:) = pprs_tmp(zzab)%rap(jrec) * smat(i,:)
       im1 = minus1s(jrec,i)
       if (im1.ne.0) then
          smat(ip1,:) = smat(ip1,:) + pprs_tmp(zzab)%hpm1 * smat(im1,:)
       end if
       do j = 2, 10
          jm1 = minus1s(jrec,j)
          if (jm1.eq.0) cycle
          smat(ip1,j) = smat(ip1,j) + pprs_tmp(zzab)%hpm1 * real(indexps(jrec,j),dp) * smat(i,jm1)
       end do
    end do
    csmat = csmat + smat(5:10,5:10)

    fac1 = 2._dp * sqrt(pprs_tmp(zzab)%pab / PI)
    do nuc = 1, natom
       vmat = 0._dp
       Cx = atcoords(nuc,:)
       zc = nuccharges(nuc)
       rcp = pprs_tmp(zzab)%Px(:) - Cx
       rcp2 = sum(rcp**2)
       call boys_n(4,pprs_tmp(zzab)%pab*rcp2,bfac)
       vmat(1,1,:) = -zc * fac1 * smat(1,1) * bfac(:)
       do m=0,3
          vmat(1,2:4,m) = pprs_tmp(zzab)%rbp(:) * vmat(1,1,m) - rcp(:) * vmat(1,1,m+1)
       end do
       ! (s|V|d)
       do jp1=5,10
          jrec = min1b(1,jp1)
          j = min1b(2,jp1)
          vmat(1,jp1,0:2) = pprs_tmp(zzab)%rbp(jrec) * vmat(1,j,0:2) - rcp(jrec) * vmat(1,j,1:3)
          jm1 = minus1s(jrec,j)
          if (jm1.eq.0) cycle
          vmat(1,jp1,0:2) = vmat(1,jp1,0:2) + pprs_tmp(zzab)%hpm1 *(vmat(1,jm1,0:2) - vmat(1,jm1,1:3))
       end do
       do jj=1,3
          ip1=jj+1
          do m=0,1
             vmat(ip1,:,m) = pprs_tmp(zzab)%rap(jj)* vmat(1,:,m)- rcp(jj) * vmat(1,:,m+1)
          end do
          do j=2,10
             jm1=minus1s(jj,j)
             if (jm1.eq.0) cycle
             vmat(ip1,j,0:1) =vmat(ip1,j,0:1)+pprs_tmp(zzab)%hpm1*(vmat(1,jm1,0:1)-vmat(1,jm1,1:2))*real(indexps(jj,j),dp)
          end do
       end do
       do ip1=5,10
          jrec = min1b(1,ip1)
          i = min1b(2,ip1)
          vmat(ip1,:,0) = pprs_tmp(zzab)%rap(jrec)*vmat(i,:,0)-rcp(jrec)*vmat(i,:,1)
          im1=minus1s(jrec,i)
          if (im1.ne.0) then
             vmat(ip1,:,0)=vmat(ip1,:,0)+pprs_tmp(zzab)%hpm1*(vmat(im1,:,0)-vmat(im1,:,1))
          end if
          do j=2,10
             jm1 = minus1s(jrec,j)
             if (jm1.eq.0) cycle
             vmat(ip1,j,0) = vmat(ip1,j,0) + pprs_tmp(zzab)%hpm1 * real(indexps(jrec,j),dp) * (vmat(i,jm1,0) - vmat(i,jm1,1))
          end do
       end do
       cvmat=cvmat+vmat(5:10,5:10,0)
    end do

    tmat = 0._dp
    fac1 = q * (3._dp - 2._dp * pprs_tmp(zzab)%qr2)
    tmat(1,1) = fac1 * smat(1,1)
    tmat(1,2:4) = 2._dp * q * smat(1,2:4) + pprs_tmp(zzab)%rbp(:) * tmat(1,1)
    tmat(2:4,1) = 2._dp * q * smat(2:4,1) + pprs_tmp(zzab)%rap(:) * tmat(1,1)
    tmat(1,5) = pprs_tmp(zzab)%rbp(1) * tmat(1,2) + pprs_tmp(zzab)%hpm1 * tmat(1,1) + 2._dp * q * &
            &  smat(1,5) - q / pprs_tmp(zzab)%zet_b * smat(1,1)
    tmat(1,6) = pprs_tmp(zzab)%rbp(2) * tmat(1,2) + 2._dp * q * smat(1,6)
    tmat(1,7) = pprs_tmp(zzab)%rbp(3) * tmat(1,2) + 2._dp * q * smat(1,7)
    tmat(1,8) = pprs_tmp(zzab)%rbp(2) * tmat(1,3) + pprs_tmp(zzab)%hpm1 * tmat(1,1) + 2._dp * q * &
            &  smat(1,8) - q / pprs_tmp(zzab)%zet_b * smat(1,1)
    tmat(1,9) = pprs_tmp(zzab)%rbp(3) * tmat(1,3) + 2._dp * q * smat(1,9)
    tmat(1,10) = pprs_tmp(zzab)%rbp(3) * tmat(1,4) + pprs_tmp(zzab)%hpm1 * tmat(1,1) + 2._dp * q * &
            &  smat(1,10) - q / pprs_tmp(zzab)%zet_b * smat(1,1)
    do j=2,10
       tmat(2:4,j) = pprs_tmp(zzab)%rap(:) * tmat(1,j) + 2._dp * q * smat(2:4,j)
       do jj = 1, 3
          ip1 = jj + 1
          jm1 = minus1s(jj,j)
          if (jm1.eq.0) cycle
          tmat(ip1,j) = tmat(ip1,j) + pprs_tmp(zzab)%hpm1 * tmat(1,jm1) * real(indexps(jj,j),dp)
       end do
    end do
    do ip1 = 5, 10
       tmat(ip1,:) = 2._dp * q * smat(ip1,:)
       jrec = min1b(1,ip1)
       i = min1b(2,ip1)
       tmat(ip1,:) = tmat(ip1,:) + pprs_tmp(zzab)%rap(jrec) * tmat(i,:)
       im1 = minus1s(jrec,i)
       if (im1.ne.0) then
          tmat(ip1,:)=tmat(ip1,:)+pprs_tmp(zzab)%hpm1*tmat(im1,:)-q/pprs_tmp(zzab)%zet_a*smat(im1,:)
       end if
       do j = 5, 10
          jm1 = minus1s(jrec,j)
          if (jm1.ne.0) then
             tmat(ip1,j) = tmat(ip1,j) + pprs_tmp(zzab)%hpm1 * real(indexps(jrec,j),dp) * tmat(i,jm1)
          end if
       end do
    end do
    ctmat = ctmat + tmat(5:10,5:10)
end do

do ii=1,6
do jj=1,5
  smatl(ii,jj)=sum(csmat(ii,:)*matharmond(:,jj))
  tmatl(ii,jj)=sum(ctmat(ii,:)*matharmond(:,jj))
  vmatl(ii,jj)=sum(cvmat(ii,:)*matharmond(:,jj))
end do
end do
do ii=1,5
do jj=1,5
  s(ii,jj)=sum(smatl(:,jj)*matharmond(:,ii))
  t(ii,jj)=sum(tmatl(:,jj)*matharmond(:,ii))
  v(ii,jj)=sum(vmatl(:,jj)*matharmond(:,ii))
end do
end do

end subroutine d_d_1e_terms

pure subroutine d_l_1e_terms(ab,s,t,v)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab
real(dp), intent(out) :: s(5,4), t(5,4), v(5,4)

integer :: nuc, zzab, ii, jj, jp1, ip1,i,im1, m, jrec
real(dp) :: fac1, fac2, fac3, zbop, q, efac
real(dp) :: Cx(3), zc, rcp(3), rcp2
real(dp) :: smat(10,4), tmat(10,4),vmat(10,4,0:3), csmat(6,4),ctmat(6,4),cvmat(6,4)
real(dp) :: bfac(0:3)

csmat=0._dp
ctmat=0._dp
cvmat=0._dp

do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn

    ! Start as usual with the S-S overlap
    fac1 = pi32 / (pprs_tmp(zzab)%pab**1.5_dp)
    efac = pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab
    smat(1,1) = efac * fac1

    ! Use recursion to get the s-d overlaps from the ss and sp overlaps
    smat(2:4,1) = smat(1,1) * pprs_tmp(zzab)%rap(:)
    fac2 = pprs_tmp(zzab)%hpm1 * smat(1,1)
    do ip1 = 5, 10
       jrec = min1b(1,ip1)
       i = min1b(2,ip1)
       smat(ip1,1) = smat(i,1) * pprs_tmp(zzab)%rap(jrec)
       im1 = minus1s(jrec,i)
       if (im1.eq.0) cycle
       smat(ip1,1) = smat(ip1,1) + fac2
    end do
    do jj = 1, 3
       smat(:,1+jj) = pprs_tmp(zzab)%rbp(jj) * smat(:,1) * pprs_tmp(zzab)%djklb
       do i = 5, 10
          im1=minus1s(jj,i)
          if (im1.eq.0) cycle
          smat(i,1+jj) = smat(i,1+jj) + pprs_tmp(zzab)%djklb * smat(im1,1) * pprs_tmp(zzab)%hpm1 * real(indexps(jj,i),dp)
       end do
    end do
    csmat = csmat + smat(5:10,:)

    ! Now use recursion for the d-s kinetic integrals
    fac3 = pprs_tmp(zzab)%qab * (3._dp - 2._dp * pprs_tmp(zzab)%qr2)
    tmat(1,1) = fac3 * smat(1,1)
    tmat(2:4,1) = pprs_tmp(zzab)%rap(:) * tmat(1,1) + 2._dp * pprs_tmp(zzab)%qab * smat(2:4,1)
    zbop = pprs_tmp(zzab)%zet_b * pprs_tmp(zzab)%pm1
    q = pprs_tmp(zzab)%qab
    do ip1=5,10
       jrec = min1b(1,ip1)
       i = min1b(2,ip1)
       tmat(ip1,1) = pprs_tmp(zzab)%rap(jrec) * tmat(i,1) + 2._dp * q * smat(ip1,1)
       im1 = minus1s(jrec,i)
       if (im1.eq.0) cycle
       tmat(ip1,1) = tmat(ip1,1) + pprs_tmp(zzab)%hpm1 * tmat(im1,1) - zbop * smat(im1,1)
    end do
    do i = 5, 10
       tmat(i,2:4) = pprs_tmp(zzab)%rbp(:) * tmat(i,1) * pprs_tmp(zzab)%djklb + 2._dp * q * smat(i,2:4)
    end do
    do i = 5, 10
       do jj=1,3
          jp1 = jj + 1
          im1 = minus1s(jj,i)
          if (im1.eq.0) cycle
          tmat(i,jp1) = tmat(i,jp1) + pprs_tmp(zzab)%hpm1 * tmat(im1,1) * real(indexps(jj,i),dp) * pprs_tmp(zzab)%djklb
       end do
    end do
    ctmat = ctmat + tmat(5:10,:)
    ! Finally use recursion to get p-d nuclear Coulomb integrals

    fac1 = 2._dp * sqrt(pprs_tmp(zzab)%pab / PI)
    do nuc = 1, natom
      vmat = 0._dp
      Cx = atcoords(nuc,:)
      zc = nuccharges(nuc)
      rcp = pprs_tmp(zzab)%Px - Cx
      rcp2 = sum(rcp**2)
      call boys_n(3,pprs_tmp(zzab)%pab*rcp2,bfac)
      vmat(1,1,:) = -zc * fac1 * smat(1,1) * bfac(:)
      do m = 0, 2
         vmat(2:4,1,m) = pprs_tmp(zzab)%rap(:) * vmat(1,1,m) - rcp(:) * vmat(1,1,m+1)
      end do
      do ip1=5,10
         jrec = min1b(1,ip1)
         i = min1b(2,ip1)
         vmat(ip1,1,0:1) = pprs_tmp(zzab)%rap(jrec) * vmat(i,1,0:1) - rcp(jrec) * vmat(i,1,1:2)
         im1 = minus1s(jrec,i)
         if (im1.eq.0) cycle
         vmat(ip1,1,0:1) = vmat(ip1,1,0:1) + pprs_tmp(zzab)%hpm1 * (vmat(1,1,0:1) - vmat(1,1,1:2))
      end do
      do jj = 1, 3
         jp1 = jj + 1
         do i = 5, 10
            vmat(i,jp1,0) = (pprs_tmp(zzab)%rbp(jj) * vmat(i,1,0) - rcp(jj) * vmat(i,1,1))
            im1 = minus1s(jj,i)
            if (im1.eq.0) cycle
            vmat(i,jp1,0) = vmat(i,jp1,0) + pprs_tmp(zzab)%hpm1 * real(indexps(jj,i),dp) * (vmat(im1,1,0) - vmat(im1,1,1))
         end do
      end do
      cvmat(:,1) = cvmat(:,1) + vmat(5:10,1,0)
      cvmat(:,2:4) = cvmat(:,2:4) + vmat(5:10,2:4,0) * pprs_tmp(zzab)%djklb
    end do

end do

! now contract to form spherical harmonics. Rem: Cartesians:
!     0    1    2    3    4    5    6    7    8    9   10
!     /    s    x    y    z   xx   xy   xz   yy   yz   zz
! Spherical harmonics: 1=z2,2=xz,3=yz,4=x2-y2,5=xy

do ii=1,5
  do jj=1,4
    s(ii,jj)=sum(csmat(:,jj)*matharmond(:,ii))
    t(ii,jj)=sum(ctmat(:,jj)*matharmond(:,ii))
    v(ii,jj)=sum(cvmat(:,jj)*matharmond(:,ii))
  end do
end do
return
end subroutine d_l_1e_terms

pure subroutine l_l_1e_terms(ab,s,t,v)
use constants ; use molprops ; use boys ; use shell_pairs
implicit none

integer, intent(in) :: ab
real(dp), intent(out) :: s(4,4), t(4,4), v(4,4)

integer :: nuc, zzab, ii, jj
real(dp) :: fac1, fac2, fac3
real(dp) :: Cx(3),zc, rcp(3), rcp2, efac
real(dp) :: sss, ssp(3),tss,tsp(3), spp(3,3), vsp0(3),vsp1(3),vmat(4,4)
real(dp) :: tpp(3,3), sps(3), tps(3)
real(dp) :: vssm(0:2)

s=0._dp ; t=0._dp ; v=0._dp
do zzab = shprs_tmp(ab)%zz1, shprs_tmp(ab)%zzn
    fac1 = pi32 / (pprs_tmp(zzab)%pab)**1.5_dp      
    efac = pprs_tmp(zzab)%expfac * pprs_tmp(zzab)%ddab

    ! Use recursion to get the p-p overlaps from the ss and sp overlaps
    ! First recurse over ket, then bra
    sss = efac * fac1
    s(1,1) = s(1,1) + sss
    sps = sss * pprs_tmp(zzab)%rap(:)
    ssp = sss * pprs_tmp(zzab)%rbp(:)
    s(2:4,1) = s(2:4,1) + sps * pprs_tmp(zzab)%djkla
    s(1,2:4) = s(1,2:4) + ssp * pprs_tmp(zzab)%djklb
    fac1 = sss * pprs_tmp(zzab)%hpm1
    do ii=1,3
      do jj=1,3
        spp(ii,jj) = ssp(jj) * pprs_tmp(zzab)%rap(ii)
      end do
      spp(ii,ii) = spp(ii,ii) + fac1
    end do
    s(2:4,2:4) = s(2:4,2:4) + spp * pprs_tmp(zzab)%djklab

    ! Then use recursion to get p-p kinetic integrals from s-s and s-p overlaps and s-s kinetic
    ! First recurse over ket, then bra
    fac2 = pprs_tmp(zzab)%qab * (3._dp - 2._dp * pprs_tmp(zzab)%qr2)
    tss = fac2 * sss
    t(1,1) = t(1,1) + tss
    tps = pprs_tmp(zzab)%rap(:) * tss + 2._dp * pprs_tmp(zzab)%qab * sps
    t(2:4,1) = t(2:4,1) + tps * pprs_tmp(zzab)%djkla
    tsp = pprs_tmp(zzab)%rbp(:) * tss + 2._dp * pprs_tmp(zzab)%qab * ssp
    t(1,2:4) = t(1,2:4) + tsp * pprs_tmp(zzab)%djklb
    fac3 = fac2 * fac1
    do ii=1,3
      do jj=1,3
        tpp(ii,jj) = tsp(jj) * pprs_tmp(zzab)%rap(ii)
      end do
      tpp(ii,ii) = tpp(ii,ii) + fac3
    end do
    tpp = tpp + 2._dp * pprs_tmp(zzab)%qab * spp
    t(2:4,2:4) = t(2:4,2:4) + tpp * pprs_tmp(zzab)%djklab

    ! Finally use recursion to get p-p nuclear Coulomb integrals
    vmat = 0._dp
    do nuc = 1, natom
      Cx = atcoords(nuc,:)
      zc = nuccharges(nuc)
      rcp = pprs_tmp(zzab)%Px(:) - Cx
      rcp2 = sum(rcp**2)
      call boys_2(pprs_tmp(zzab)%pab * rcp2,vssm)
      vssm = vssm * zc
      vmat(1,1) = vmat(1,1) + vssm(0)
      vsp0 = pprs_tmp(zzab)%rbp * vssm(0) - rcp * vssm(1)
      vsp1 = pprs_tmp(zzab)%rbp * vssm(1) - rcp * vssm(2)
      vmat(1,2:4) = vmat(1,2:4) + vsp0 * pprs_tmp(zzab)%djklb
      vmat(2:4,1) = vmat(2:4,1) + (pprs_tmp(zzab)%rap * vssm(0) - rcp * vssm(1)) * pprs_tmp(zzab)%djkla
      do ii=1,3
        do jj=1,3
          vmat(1+ii,1+jj) = vmat(1+ii,1+jj) + (pprs_tmp(zzab)%rap(ii) * vsp0(jj) - rcp(ii) * vsp1(jj)) * pprs_tmp(zzab)%djklab
        end do
        vmat(1+ii,1+ii) = vmat(1+ii,1+ii) + pprs_tmp(zzab)%hpm1 * (vssm(0) - vssm(1)) * pprs_tmp(zzab)%djklab
      end do
    end do
    fac3 = -2._dp * PI / pprs_tmp(zzab)%pab * efac
  v = v + vmat * fac3
end do

end subroutine l_l_1e_terms




end module one_electron_terms
