subroutine fock_build_direct_diag(f,p,thr)
use constants; use molprops ; use omp_lib 
implicit none

real(dp), intent(in) :: p(nb,nb), thr
real(dp), intent(inout) :: f(nb,nb)

integer :: ij,kl,ia,ja,ka,la,i,j
integer :: ii, nthr, thrn
real(dp) :: fac
real(dp), allocatable :: floc(:,:)   ! per-thread Fock contribution (heap, not stack)


!$OMP PARALLEL default(private) shared(f,p,naaaa,naabb,nabab,naabc,nabcd_d, &
!$OMP      aonaaaa,aonaabb,aonabab,aonaabc,aonabcd_d, revind2, &
!$OMP      i2eaaaa,i2eaabb,i2eabab,i2eaabc,i2eabcd_d, nb)
nthr = OMP_GET_NUM_THREADS()
thrn = OMP_GET_THREAD_NUM()

allocate(floc(nb,nb))
floc=0._dp

!$OMP DO SCHEDULE(DYNAMIC)
do i=1,naaaa
  ia=aonaaaa(i)
  floc(ia,ia)=floc(ia,ia)+.5_dp*p(ia,ia)*i2eaaaa(i)
end do
!$OMP END DO
!$OMP DO SCHEDULE(DYNAMIC)
do i=1,naabb
  ia = revind2(1,aonaabb(i)) ; ka = revind2(2,aonaabb(i))
  floc(ia,ia) = floc(ia,ia) + p(ka,ka) * i2eaabb(i)
  fac = .5_dp * p(ia,ka)*i2eaabb(i)
  floc(ia,ka) = floc(ia,ka) - fac
  floc(ka,ka) = floc(ka,ka) + p(ia,ia) * i2eaabb(i)
end do
!$OMP END DO
!$OMP DO SCHEDULE(DYNAMIC)
do i = 1, naabc
   ia = aonaabc(1,i)
   ka = revind2(1,aonaabc(2,i)) ; la=revind2(2,aonaabc(2,i))
   floc(ia,ia) = floc(ia,ia) + 2._dp * p(ka,la) * i2eaabc(i)
   fac = .5_dp * p(ia,ka) * i2eaabc(i)
   if (ia .gt. la) then
      floc(ia,la) = floc(ia,la) - fac
   else if (ia .eq. la) then
      floc(ia,la) = floc(ia,la) - fac * 2._dp
   else
      floc(la,ia) = floc(la,ia) - fac
   end if
   fac = .5_dp * p(ia,la) * i2eaabc(i)
   if (ia .gt. ka) then
      floc(ia,ka) = floc(ia,ka) - fac
   else if (ia .eq. ka) then
      floc(ia,ka) = floc(ia,ka) - fac * 2._dp
   else
      floc(ka,ia) = floc(ka,ia) - fac
   end if
   fac = p(ia,ia) * i2eaabc(i)
   floc(ka,la) = floc(ka,la) + fac
end do
!$OMP END DO
!$OMP DO SCHEDULE(DYNAMIC)
do i = 1, nabab
   ia = revind2(1,aonabab(i)) ; ja = revind2(2,aonabab(i))
   fac = 1.5_dp * p(ja,ia) * i2eabab(i)
   floc(ia,ja) = floc(ia,ja) + fac
   floc(ia,ia) = floc(ia,ia) - .5_dp * p(ja,ja) * i2eabab(i)
   floc(ja,ja) = floc(ja,ja) - .5_dp * p(ia,ia) * i2eabab(i)
end do
!$OMP END DO
!$OMP DO SCHEDULE(DYNAMIC)
do i = 1, nabcd_d
   ia = revind2(1,aonabcd_d(1,i)) ; ja=revind2(2,aonabcd_d(1,i))
   ka = revind2(1,aonabcd_d(2,i)) ; la=revind2(2,aonabcd_d(2,i))
   fac = 2._dp *  p(la,ka) * i2eabcd_d(i)
   floc(ia,ja) = floc(ia,ja) +  fac
   fac = .5_dp * p(ja,ka) * i2eabcd_d(i)
   if (ia .gt. la) then
      floc(ia,la) = floc(ia,la) - fac
   else if (ia .eq. la) then
      floc(ia,la) = floc(ia,la) - 2._dp * fac
   else
      floc(la,ia) = floc(la,ia) - fac
   end if
   fac = .5_dp * p(ja,la) * i2eabcd_d(i)
   if (ia .gt. ka) then
      floc(ia,ka) = floc(ia,ka) - fac
   else if (ia .eq. ka) then
      floc(ia,ka) = floc(ia,ka) - fac * 2._dp
   else
      floc(ka,ia) = floc(ka,ia) - fac
   end if
   fac = .5_dp * p(ia,ka) * i2eabcd_d(i)
   if (ja .gt. la) then
      floc(ja,la) = floc(ja,la) - fac
   else if (ja .eq. la) then
      floc(ja,la) = floc(ja,la) - fac * 2._dp
   else
      floc(la,ja) = floc(la,ja) - fac
   end if
   fac = .5_dp * p(ia,la) * i2eabcd_d(i)
   if (ja .gt. ka) then
      floc(ja,ka) = floc(ja,ka) - fac
   else if (ja .eq. ka) then
      floc(ja,ka) = floc(ja,ka) - fac * 2._dp
   else
      floc(ka,ja) = floc(ka,ja) - fac
   end if
   fac = 2._dp * p(ja,ia) * i2eabcd_d(i)
   floc(ka,la) = floc(ka,la) + fac
end do
!$OMP END DO

!$OMP CRITICAL
f=f+floc
!$OMP END CRITICAL
deallocate(floc)
!$OMP END PARALLEL

do i=2,nb
  do j=1,i-1
    f(j,i)=f(i,j)
  end do
end do

end subroutine fock_build_direct_diag

