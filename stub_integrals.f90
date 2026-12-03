module stub_integrals
! ---------------------------------------------------------------------------
! Stub two-electron "integrals" for the Fock-build benchmark (variant R3,
! later R5) and for the BENCHCHECK completeness test (bench_fock.f90).
!
! A stub fills the same block a real i2e_* kernel would fill, with
!
!     (mu nu|la si)_stub = Q_ab * Q_cd * g(mu) g(nu) g(la) g(si)
!
! where Q_ab, Q_cd are the Schwarz factors sqrt((ab|ab)) of the two shell
! pairs and g(mu) = 0.75 + 0.25 sin(1.7 mu) is a fixed table over the basis
! functions (values in [0.5, 1]). This is
!   * deterministic and non-zero, with values that differ from element to
!     element, so nothing downstream can short-cut it;
!   * symmetric under all 8 permutations of (mu nu|la si), as real
!     integrals are, so the digestion into F does the same work;
!   * scaled by the Schwarz factors, so the block cutoff (|e| < intthresh)
!     behaves sensibly; note that it is an UPPER bound: real off-diagonal
!     blocks are usually smaller, so slightly fewer stub blocks are cut;
!   * cheap: a handful of multiplications per element.
!
! Block layout: e(n1,n2,n3,n4), positions 1..4 = shells sh1, sh2 of the bra
! pair ab and sh1, sh2 of the ket pair cd; n = 1, 3, 5, 4 for s, p, d, l.
! The kernels' arrays leave out the s dimensions, e.g. eslpd(4,3,5); a
! leading or inner dimension of 1 does not change the memory layout, so
! eslpd can be passed as e(1,4,3,5).
! ---------------------------------------------------------------------------
use constants
implicit none
private
public :: stub_init, stub_block, stub_ssss, stub_value

real(dp), allocatable, public :: gtab(:)        ! g(mu), mu = 1..nb
real(dp), public :: bench_checksum = 0._dp       ! sum of blocks not digested (R4, R5)

! Shell-quartet counters, accumulated by fock_build_non_diag_bench (64-bit:
! a large molecule can have more than 2**31 quartets per Fock build):
!   bench_counts(1) exit : the Schwarz test ended the ket loop
!   bench_counts(2) rej  : skipped because of the density bound
!   bench_counts(3) comp : block computed
!   bench_counts(4) cut  : computed, but all elements below intthresh
!   bench_counts(5) prim : sum over computed quartets of nzz(ab) * nzz(cd)
!                          (primitive quartets: integral work)
integer, parameter, public :: ik8 = selected_int_kind(18)
integer(ik8), public :: bench_counts(5) = 0_ik8

contains

subroutine stub_init(nbas)
! Fill the g table; call once before any stub is used.
integer, intent(in) :: nbas
integer :: mu

if (allocated(gtab)) deallocate(gtab)
allocate(gtab(nbas))
do mu = 1, nbas
   gtab(mu) = 0.75_dp + 0.25_dp * sin(1.7_dp * real(mu, dp))
end do

end subroutine stub_init


pure function stub_value(q, mu, nu, la, si) result(v)
! One stub element for basis functions mu, nu, la, si; q = Q_ab * Q_cd.
real(dp), intent(in) :: q
integer,  intent(in) :: mu, nu, la, si
real(dp) :: v
v = q * gtab(mu) * gtab(nu) * gtab(la) * gtab(si)
end function stub_value


pure subroutine stub_block(ab, cd, e, n1, n2, n3, n4)
! Fill the (ab|cd) block for shell pairs ab, cd (indices into shprs).
use shell_pairs, only: shprs
integer,  intent(in)  :: ab, cd, n1, n2, n3, n4
real(dp), intent(out) :: e(n1,n2,n3,n4)

integer  :: i, j, k, l, a1, a2, a3, a4
real(dp) :: q

q  = shprs(ab)%schw * shprs(cd)%schw
a1 = shprs(ab)%aosh1 - 1 ;  a2 = shprs(ab)%aosh2 - 1
a3 = shprs(cd)%aosh1 - 1 ;  a4 = shprs(cd)%aosh2 - 1
do l = 1, n4
   do k = 1, n3
      do j = 1, n2
         do i = 1, n1
            e(i,j,k,l) = stub_value(q, a1+i, a2+j, a3+k, a4+l)
         end do
      end do
   end do
end do

end subroutine stub_block


pure function stub_ssss(ab, cd) result(v)
! (ss|ss) blocks are scalars.
use shell_pairs, only: shprs
integer, intent(in) :: ab, cd
real(dp) :: v
v = stub_value(shprs(ab)%schw * shprs(cd)%schw, shprs(ab)%aosh1, shprs(ab)%aosh2, &
               shprs(cd)%aosh1, shprs(cd)%aosh2)
end function stub_ssss

end module stub_integrals
