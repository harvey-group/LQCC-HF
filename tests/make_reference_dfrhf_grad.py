#!/usr/bin/env python3
"""
make_reference_dfrhf_grad.py  --  PySCF DF-RHF gradients and dipole moments
===========================================================================

Reference values for the DF-RHF nuclear gradient and the SCF dipole moment:
RHF with density fitting of both J and K, Coulomb metric, auxiliary basis
def2-universal-jkfit (including its response: the derivatives of (mu nu|P)
with respect to the auxiliary centre and of the metric (P|Q)), orbital basis
def2-SVP (spherical). This is the derivative of exactly the energy LQCC's
DENSITYFIT Y computes.

For each molecule the gradient (Eh/bohr) is printed in total and split
into the terms LQCC prints, so that a disagreement can be traced to a term:
   nuc     nuclear repulsion
   hcore   sum D (T' + V'), V' including the derivative of the nuclear
           attraction operator itself (Hellmann-Feynman term)
   pulay   -sum W S' (W: energy-weighted density)
   J, K    Coulomb and exchange parts of the two-electron term, each with
           its auxiliary-basis response (vj.aux, vk.aux)
   total = nuc + hcore + pulay + J + K
The dipole moment (a.u., about the origin of the input coordinates,
electronic + nuclear) is printed for each molecule as well.

Molecules: methanol (near equilibrium), isopropanol_distorted (every atom
displaced 0.05-0.15 A, so the gradient elements are large), anisole.
Geometries are read from tests/geometries/<molecule>.xyz (Angstrom) and
passed to PySCF in bohr with LQCC's conversion constant (constants.f90).

PySCF 2.11 trap: its lib.einsum fails with numpy 2.4 (the same failure as
in the TDA Davidson, see make_reference_cis.py); the DF gradient code calls
it, so it is replaced by numpy.einsum here. The result is identical.

USAGE (in the lqcc-pyscf environment):
  python tests/make_reference_dfrhf_grad.py > tests/dfrhf_grad_reference_pyscf.out
"""
import os
import numpy as np
from pyscf import gto, scf, lib

lib.einsum = lambda *args, **kwargs: np.einsum(*args, optimize=True)   # see docstring

BOHR_TO_ANG = 0.529177210903          # as in LQCC's constants.f90
HERE = os.path.dirname(os.path.abspath(__file__))
MOLECULES = ["methanol", "isopropanol_distorted", "anisole"]


def molecule(name):
    with open(os.path.join(HERE, "geometries", f"{name}.xyz")) as fh:
        lines = fh.read().split("\n")
    natom = int(lines[0])
    atoms = [l.split() for l in lines[2:] if l.strip()][:natom]
    return gto.M(atom=[[a[0], tuple(float(x) / BOHR_TO_ANG for x in a[1:4])] for a in atoms],
                 unit="B", basis="def2-svp", verbose=0)


def two_electron_term(g, mol, dm, v):
    """2e gradient contribution of the potential v (vj or vk, from the DF
    gradient get_jk): derivative on the bra (times 2 for the ket) plus the
    auxiliary-basis response, as in pyscf.grad.rhf.grad_elec."""
    de = np.zeros((mol.natm, 3))
    aux = v.aux.sum(axis=(0, 1))
    for ia, (p0, p1) in enumerate(mol.aoslice_by_atom()[:, 2:]):
        de[ia] = 2 * np.einsum("xij,ij->x", v[:, p0:p1], dm[p0:p1]) + aux[ia]
    return de


def terms(mf):
    mol = mf.mol
    g = mf.nuc_grad_method()
    assert g.auxbasis_response
    dm = mf.make_rdm1()
    dme = g.make_rdm1e(mf.mo_energy, mf.mo_coeff, mf.mo_occ)
    hcore_deriv = g.hcore_generator(mol)
    s1 = g.get_ovlp(mol)
    vj, vk = g.get_jk(mol, dm)
    t = {"nuc": g.grad_nuc(), "hcore": np.zeros((mol.natm, 3)), "pulay": np.zeros((mol.natm, 3))}
    for ia, (p0, p1) in enumerate(mol.aoslice_by_atom()[:, 2:]):
        t["hcore"][ia] = np.einsum("xij,ij->x", hcore_deriv(ia), dm)
        t["pulay"][ia] = -2 * np.einsum("xij,ij->x", s1[:, p0:p1], dme[p0:p1])
    t["J"] = two_electron_term(g, mol, dm, vj)
    t["K"] = -0.5 * two_electron_term(g, mol, dm, vk)
    t["total"] = sum(t[k] for k in ("nuc", "hcore", "pulay", "J", "K"))
    full = g.kernel()                     # PySCF's own total, as a consistency check
    assert np.abs(full - t["total"]).max() < 1e-10, "term split does not add up"
    return t


print("# PySCF DF-RHF gradients (Eh/bohr) and dipole moments (a.u.), def2-SVP +")
print("# def2-universal-jkfit (Coulomb metric, auxiliary-basis response included),")
print("# conv_tol 1e-12, conv_tol_grad 1e-8. Rows: molecule term atom x y z")
for name in MOLECULES:
    mol = molecule(name)
    mf = scf.RHF(mol).density_fit(auxbasis="def2-universal-jkfit")
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = 1e-8
    e = mf.kernel()
    assert mf.converged, name
    t = terms(mf)
    dip = mf.dip_moment(unit="AU", verbose=0)
    print(f"{name} energy {e:.10f}")
    for key in ("total", "nuc", "hcore", "pulay", "J", "K"):
        for ia in range(mol.natm):
            x, y, z = t[key][ia]
            print(f"{name} {key:<5} {ia+1:3d} {mol.atom_symbol(ia):<2} {x:17.10f} {y:17.10f} {z:17.10f}")
    print(f"{name} dipole {dip[0]:17.10f} {dip[1]:17.10f} {dip[2]:17.10f}")
    print(f"{name} sum_atoms_total {' '.join(f'{v:10.1e}' for v in t['total'].sum(axis=0))}")
