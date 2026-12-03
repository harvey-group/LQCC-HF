subroutine df_setup()
! Prepares the fitted three-index integrals for density-fitted RHF
! (Coulomb metric; Weigend, PCCP 4, 4285 (2002)):
!    B(mu nu, Q) = sum_P (mu nu|P) [L^-1](Q,P),   with  (P|Q) = V = L L^T
! so that (mu nu|lam sig) ~ sum_Q B(mu nu, Q) B(lam sig, Q).
! Steps:
!   1. the metric V (cmpt_df_metric) and its Cholesky factor L (dpotrf);
!   2. the three-index integrals T(mu nu, P) = (mu nu|P) for the pairs in
!      the screened shell-pair list (df3_block), packed over mu >= nu with
!      ind2; OpenMP over shell pairs (each pair fills its own rows of T);
!   3. B = T L^-T, overwriting T (one dtrsm).
! B is held in bdf(nb2, naux) (module aux_basis_set): column Q is the
! packed matrix B^Q, contiguous in memory, as fock_build_df uses it.
use constants ; use molprops ; use aux_basis_set ; use shell_pairs ; use df_integrals
use timing_mod
implicit none

integer  :: abp, ka, n1, n2, nc, a1, a2, aa, i, j, c, info, memstat
real(dp) :: e3(5,5,9), lmin

! 1. Metric and Cholesky factor (lower triangle of vmetric becomes L)
call cmpt_df_metric()
call dpotrf('L', naux, vmetric, naux, info)
if (info /= 0) then
   write(9,'(A,I0)') " ERROR: Cholesky factorisation of (P|Q) failed, info = ", info
   stop "df_setup: (P|Q) not positive definite"
end if
lmin = huge(1._dp)
do i = 1, naux
   lmin = min(lmin, vmetric(i,i))
end do
write(9,*)
write(9,'(A,I0,A,I0)') " Density fitting: ", naux, " auxiliary functions, orbital pairs ", nb2
write(9,'(A,ES10.2)') " Smallest diagonal element of the Cholesky factor of (P|Q):", lmin
call time_checker(-1, "DF metric and Cholesky factor:")

! 2. Three-index integrals
write(9,'(A,F10.3,A)') " Fitted three-index integrals: ", 8._dp*real(nb2,dp)*real(naux,dp)/1024._dp**3, " GiB"
flush(9)
allocate(bdf(nb2,naux), stat=memstat)
if (memstat /= 0) stop "df_setup: cannot allocate the fitted integrals"
bdf = 0._dp
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) DEFAULT(SHARED) &
!$OMP    PRIVATE(abp, ka, n1, n2, nc, a1, a2, aa, i, j, c, e3)
do abp = 1, nshellpairs
   n1 = 2*shprs(abp)%l1 + 1 ; a1 = shprs(abp)%aosh1
   n2 = 2*shprs(abp)%l2 + 1 ; a2 = shprs(abp)%aosh2
   do ka = 1, nauxsh
      nc = 2*auxshells(ka)%l + 1 ; aa = auxshells(ka)%aofirst
      call df3_block(abp, ka, e3(1:n1,1:n2,1:nc))
      do c = 1, nc
         do j = 1, n2
            do i = 1, n1
               bdf(ind2(a1+i-1, a2+j-1), aa+c-1) = e3(i,j,c)
            end do
         end do
      end do
   end do
end do
!$OMP END PARALLEL DO
call time_checker(-1, "DF three-index integrals:")

! 3. B = T L^-T
call dtrsm('R', 'L', 'T', 'N', nb2, naux, 1._dp, vmetric, naux, bdf, nb2)
call time_checker(-1, "DF fitted integrals B = T L^-T:")
deallocate(vmetric)

tdf_j = 0._dp ; tdf_k = 0._dp

end subroutine df_setup
