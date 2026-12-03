subroutine index_sort(n, arr, indarr)
! Indirect sort of arr(1:n) in descending order.
! On exit, indarr(1:n) is a permutation such that
! arr(indarr(1)) >= arr(indarr(2)) >= ... >= arr(indarr(n)).
! Equal values keep their original order (the sort is stable).
!
! Method: bottom-up merge sort. The index list starts as 1, 2, ..., n,
! i.e. n sorted runs of length 1. Each pass merges neighbouring runs of
! length width into sorted runs of length 2*width (via the work array),
! until a single run covers all n entries. About n log2(n) comparisons,
! no recursion.
use constants
implicit none

integer,  intent(in)  :: n
real(dp), intent(in)  :: arr(n)
integer,  intent(out) :: indarr(n)

integer, allocatable :: work(:)
integer :: i, k, width, lo, mid, hi, il, ir

if (n <= 0) return
do i = 1, n
   indarr(i) = i
end do
if (n == 1) return

allocate(work(n))
width = 1
do while (width < n)
   lo = 1
   do while (lo <= n)
      ! merge the left run lo..mid with the right run mid+1..hi
      ! (the right run is empty when mid = n)
      mid = min(lo + width - 1, n)
      hi  = min(lo + 2*width - 1, n)
      il = lo
      ir = mid + 1
      do k = lo, hi
         if (il > mid) then
            ! left run used up: take from the right
            work(k) = indarr(ir)
            ir = ir + 1
         else if (ir > hi) then
            ! right run used up: take from the left
            work(k) = indarr(il)
            il = il + 1
         else if (arr(indarr(il)) >= arr(indarr(ir))) then
            ! ">=": on a tie the left (earlier) entry goes first
            work(k) = indarr(il)
            il = il + 1
         else
            work(k) = indarr(ir)
            ir = ir + 1
         end if
      end do
      do k = lo, hi
         indarr(k) = work(k)
      end do
      lo = lo + 2*width
   end do
   width = 2*width
end do
deallocate(work)

end subroutine index_sort


subroutine find_threshold(n, arr, indarr, thresh, locthresh)
! Given a descending-sorted indirect index indarr from index_sort,
! find the first position locthresh where arr(indarr(locthresh)) < thresh.
! Returns locthresh = n+1 if all elements are >= thresh,
! and locthresh = 1 if the largest element is already < thresh.
use constants
implicit none

integer,  intent(in)  :: n, indarr(n)
real(dp), intent(in)  :: arr(n), thresh
integer,  intent(out) :: locthresh

integer :: i

if (n == 0) then
   locthresh = 1
   return
end if
if (arr(indarr(1)) < thresh) then
   locthresh = 1
   return
end if
if (arr(indarr(n)) >= thresh) then
   locthresh = n + 1
   return
end if
do i = 1, n
   if (arr(indarr(i)) < thresh) then
      locthresh = i
      return
   end if
end do
locthresh = n + 1

end subroutine find_threshold
