subroutine save_abcd_integral(i,j,k,l,i2eval)
! Stores a two-electron integral (ij|kl), in any of its eight index
! permutations, in the eightfold-packed in-core store eri (see molprops).
! Used by cmpt2e for the off-diagonal shell-pair quartets. With
! INTEGRALTIMING (no store allocated) the integral is computed but not kept.
use constants; use molprops
implicit none

integer, intent(in)  :: i,j,k,l
real(dp), intent(in) :: i2eval

if (allocated(eri)) eri(ind4(ind2(i,j),ind2(k,l))) = i2eval

end subroutine save_abcd_integral


subroutine save_abcd_integral_d(i,j,k,l,i2eval)
! Stores a two-electron integral from a DIAGONAL shell-pair quartet (xy|xy)
! where the bra pair == ket pair.
! All five symmetry classes can arise: (aa|aa), (ab|ab), (aa|bb), (aa|bc), (ab|cd).
use constants; use molprops
implicit none

integer, intent(in)  :: i,j,k,l
real(dp), intent(in) :: i2eval

logical(lgt) :: ieqj, keql, jeqk

! In-core mode also keeps every integral in the packed store; direct mode
! (no eri allocated) keeps only the classified diagonal arrays below.
if (allocated(eri)) eri(ind4(ind2(i,j),ind2(k,l))) = i2eval

ieqj=(i.eq.j)
jeqk=(j.eq.k)
keql=(k.eq.l)
if (ieqj.and.jeqk.and.keql) then
  naaaa=naaaa+1
  if (naaaa > nb) then
     write(*,'(A,I6,A,4I6)') "ERROR: aaaa overflow, naaaa=",naaaa," ijkl=",i,j,k,l
     stop "aaaa array overflow"
  end if
  i2eaaaa(naaaa)=i2eval
  aonaaaa(naaaa)=i
  return
else if (ieqj.and.keql) then
  naabb=naabb+1
  i2eaabb(naabb)=i2eval
  aonaabb(naabb)=ind2(i,k)
  return
else if (ieqj) then
  naabc=naabc+1
  i2eaabc(naabc)=i2eval
  aonaabc(:,naabc)=(/i,ind2(k,l)/)
  return
else if (keql) then
  naabc=naabc+1
  i2eaabc(naabc)=i2eval
  aonaabc(:,naabc)=(/k,ind2(i,j)/)
  return
end if
if ((jeqk.and.(i.eq.l)).or.((i.eq.k).and.(j.eq.l))) then
  nabab=nabab+1
  i2eabab(nabab)=i2eval
  aonabab(nabab)=ind2(i,j)
  return
end if
nabcd_d=nabcd_d+1
i2eabcd_d(nabcd_d)=i2eval
aonabcd_d(:,nabcd_d)=(/ind2(i,j),ind2(k,l)/)
return

end subroutine save_abcd_integral_d


subroutine allocate_eri()
! Allocates and zeroes the eightfold-packed in-core store eri (see molprops).
! Called before cmpt2e_diag in every in-core path, so that both the diagonal
! (save_abcd_integral_d) and off-diagonal (save_abcd_integral) integrals
! land in it.
use constants; use molprops
implicit none

integer :: memstat

neri = int(nb2, i8b) * (nb2 + 1) / 2
write (9,'(A,I14,A,F10.3,A)') " Packed in-core integral store:", neri, &
     " slots,", 8._dp * real(neri, dp) / 1024._dp**3, " GiB"
flush(9)
allocate(eri(neri), stat=memstat)
if (memstat /= 0) then
   write (9,*) "ERROR: cannot allocate the in-core integral store; use DIRECTSCF"
   stop "allocate_eri failed"
end if
eri = 0._dp

end subroutine allocate_eri
