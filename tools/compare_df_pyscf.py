#!/usr/bin/env python3
"""
compare_df_pyscf.py  --  check LQCC's density-fitting integrals against PySCF
=============================================================================

LQCC in DFCHECK mode writes dfcheck_ref.bin: the overlap matrix S, the
Coulomb metric (P|Q) and the three-index integrals (mu nu|P) (see
cmpt_df_simple.f90). This script computes the same quantities with PySCF
and compares them element by element.

The two codes order the functions within a shell differently, and the sign
of a real spherical harmonic is a convention, so before comparing:
  - LQCC's components are mapped onto PySCF's (m = -l..l; p: x, y, z);
  - each function gets the sign that matches PySCF: orbital functions from
    the overlap matrix, auxiliary functions from the three-index integrals.
Both are harmless: density-fitted J and K do not change under either.
The coordinates are passed to PySCF in bohr, converted from the Angstrom of
the LQCC input with LQCC's constant, so that both codes see the same nuclei.

USAGE (in the lqcc-pyscf environment, in the directory of the LQCC run):
  python tools/compare_df_pyscf.py <lqcc input> <orbital basis> <aux basis>
  e.g.  python tools/compare_df_pyscf.py methanol.inp def2-svp def2-universal-jkfit
"""
import sys
import numpy as np
from pyscf import gto, df

BOHR_TO_ANG = 0.529177210903          # as in LQCC's constants.f90
LNAME = "spdfg"


def read_geometry(inp):
    lines = open(inp).read().split("\n")
    start = [k for k, x in enumerate(lines) if x.strip().upper() == "GEOMETRY"][0]
    atoms = []
    for x in lines[start + 1:]:
        t = x.split()
        if len(t) < 4:
            break
        atoms.append([t[0], tuple(float(v) / BOHR_TO_ANG for v in t[1:4])])
    return atoms


def lqcc_to_pyscf_order(l, orbital):
    """For each LQCC component of a shell, its position in the PySCF shell."""
    if l <= 1:
        return list(range(2 * l + 1))
    order = [l]                             # LQCC: m = 0, +1, -1, +2, -2, ...
    for m in range(1, l + 1):
        order += [l + m, l - m]
    return order


def function_map(mol, orbital):
    """perm[k] = PySCF index of LQCC function k; also the l of each function."""
    perm, lval, off = [], [], 0
    for ib in range(mol.nbas):
        l = mol.bas_angular(ib)
        for _ in range(mol.bas_nctr(ib)):
            perm += [off + k for k in lqcc_to_pyscf_order(l, orbital)]
            lval += [l] * (2 * l + 1)
            off += 2 * l + 1
    return np.array(perm), np.array(lval)


def main():
    inp, orbbas, auxbas = sys.argv[1:4]
    with open("dfcheck_ref.bin", "rb") as fh:
        nb, naux = np.fromfile(fh, dtype=np.int32, count=2)
        s_l = np.fromfile(fh, dtype=np.float64, count=nb * nb).reshape((nb, nb), order="F")
        pq_l = np.fromfile(fh, dtype=np.float64, count=naux * naux).reshape((naux, naux), order="F")
        mnp_l = np.fromfile(fh, dtype=np.float64, count=nb * nb * naux).reshape((nb, nb, naux), order="F")

    mol = gto.M(atom=read_geometry(inp), unit="B", basis=orbbas, verbose=0)
    auxmol = df.make_auxmol(mol, auxbas)
    assert (mol.nao_nr(), auxmol.nao_nr()) == (nb, naux), "function counts differ"
    s_p = mol.intor("int1e_ovlp")
    pq_p = auxmol.intor("int2c2e")
    mnp_p = df.incore.aux_e2(mol, auxmol, "int3c2e")

    po, lo = function_map(mol, True)
    pa, la = function_map(auxmol, False)
    s_p = s_p[np.ix_(po, po)]
    pq_p = pq_p[np.ix_(pa, pa)]
    mnp_p = mnp_p[np.ix_(po, po, pa)]

    # Signs: orbital from S, auxiliary from (mu nu|P). A sign flip of
    # function k flips row and column k of S; iterate until each function's
    # sign agrees best with all the others.
    so = np.ones(nb)
    for _ in range(20):
        t = (s_l * s_p) @ so - np.diag(s_l * s_p) * so
        new = np.where(np.abs(t) > 1e-12, np.sign(t), so)
        if np.array_equal(new, so):
            break
        so = new
    s_l = s_l * np.outer(so, so)
    mnp_l = mnp_l * so[:, None, None] * so[None, :, None]
    sa = np.sign(np.einsum("ijp,ijp->p", mnp_l, mnp_p))
    sa[sa == 0] = 1.0
    pq_l = pq_l * np.outer(sa, sa)
    mnp_l = mnp_l * sa[None, None, :]

    print(f"nb = {nb}, naux = {naux}; sign flips: orbital {int((so < 0).sum())}, auxiliary {int((sa < 0).sum())}")
    print(f"max |S_LQCC - S_PySCF|                 = {np.abs(s_l - s_p).max():.2e}")
    print(f"max |(P|Q)_LQCC - (P|Q)_PySCF|         = {np.abs(pq_l - pq_p).max():.2e}   (max |(P|Q)| = {np.abs(pq_p).max():.2e})")
    print(f"max |(mu nu|P)_LQCC - (mu nu|P)_PySCF| = {np.abs(mnp_l - mnp_p).max():.2e}   (max |(mu nu|P)| = {np.abs(mnp_p).max():.2e})")

    print("\n(P|Q) by class:")
    for a in range(5):
        for b in range(a + 1):
            m = np.ix_(la == a, la == b)
            if pq_p[m].size:
                print(f"  ({LNAME[a]}|{LNAME[b]})  {np.abs(pq_l[m] - pq_p[m]).max():.2e}")
    print("(mu nu|P) by class:")
    for i in range(3):
        for j in range(i + 1):
            for a in range(5):
                m = np.ix_(lo == i, lo == j, la == a)
                if mnp_p[m].size:
                    print(f"  ({LNAME[i]}{LNAME[j]}|{LNAME[a]})  {np.abs(mnp_l[m] - mnp_p[m]).max():.2e}")


if __name__ == "__main__":
    main()
