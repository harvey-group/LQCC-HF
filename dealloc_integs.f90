subroutine dealloc_hf_integs()
! Deallocates one-electron integral matrices after they are no longer needed.
use constants
use molprops
implicit none

if (allocated(s1e)) deallocate(s1e)
if (allocated(t1e)) deallocate(t1e)
if (allocated(v1e)) deallocate(v1e)

end subroutine dealloc_hf_integs


subroutine dealloc_molec_stuff()
! Deallocates all major molecular and basis set data structures.
use constants
use molprops
use atomic_basis_set
use shell_details
use shell_pairs
implicit none

integer :: t

! Molecular geometry
if (allocated(atlabels))   deallocate(atlabels)
if (allocated(nuccharges)) deallocate(nuccharges)
if (allocated(atznumber))  deallocate(atznumber)
if (allocated(atcoords))   deallocate(atcoords)
if (allocated(angcoords))  deallocate(angcoords)
if (allocated(nbfsat))     deallocate(nbfsat)

! Atomic basis set
if (allocated(basels))         deallocate(basels)
if (allocated(bas_n_sh))       deallocate(bas_n_sh)
if (allocated(bas_n_func))     deallocate(bas_n_func)
if (allocated(bas_n_s_sh))     deallocate(bas_n_s_sh)
if (allocated(bas_n_p_sh))     deallocate(bas_n_p_sh)
if (allocated(bas_n_d_sh))     deallocate(bas_n_d_sh)
if (allocated(bas_n_l_sh))     deallocate(bas_n_l_sh)
if (allocated(bas_n_pr_s_sh))  deallocate(bas_n_pr_s_sh)
if (allocated(bas_n_pr_p_sh))  deallocate(bas_n_pr_p_sh)
if (allocated(bas_n_pr_d_sh))  deallocate(bas_n_pr_d_sh)
if (allocated(bas_n_pr_l_sh))  deallocate(bas_n_pr_l_sh)
if (allocated(bas_sh))         deallocate(bas_sh)
if (allocated(basdmat))        deallocate(basdmat)

! Shell details
if (allocated(shells))   deallocate(shells)
if (allocated(s_shells)) deallocate(s_shells)
if (allocated(p_shells)) deallocate(p_shells)
if (allocated(d_shells)) deallocate(d_shells)
if (allocated(l_shells)) deallocate(l_shells)
if (allocated(bsref))    deallocate(bsref)

! Shell pairs (unified arrays)
if (allocated(shprs))     deallocate(shprs)
if (allocated(pprs))      deallocate(pprs)
if (allocated(shprs_tmp)) deallocate(shprs_tmp)
if (allocated(pprs_tmp))  deallocate(pprs_tmp)
do t = 1, N_PAIR_TYPES
   if (allocated(pair_idx(t)%idx)) deallocate(pair_idx(t)%idx)
end do

! Pair index tables
if (allocated(ioff))    deallocate(ioff)
if (allocated(ind2))    deallocate(ind2)
if (allocated(revind2)) deallocate(revind2)

! MO data
if (allocated(cij))  deallocate(cij)
if (allocated(moen)) deallocate(moen)

! In-core integral storage
if (allocated(i2eaaaa))   deallocate(i2eaaaa)
if (allocated(i2eaabb))   deallocate(i2eaabb)
if (allocated(i2eabab))   deallocate(i2eabab)
if (allocated(i2eaabc))   deallocate(i2eaabc)
if (allocated(eri))       deallocate(eri)
if (allocated(i2eabcd_d)) deallocate(i2eabcd_d)
if (allocated(aonaaaa))   deallocate(aonaaaa)
if (allocated(aonaabb))   deallocate(aonaabb)
if (allocated(aonabab))   deallocate(aonabab)
if (allocated(aonaabc))   deallocate(aonaabc)
if (allocated(aonabcd_d)) deallocate(aonabcd_d)

end subroutine dealloc_molec_stuff
