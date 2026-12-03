#!/usr/bin/env python3
"""
check_molden.py  --  check an LQCC Molden file with PySCF's Molden reader
========================================================================

Reads the file with pyscf.tools.molden.load (an independent reader: its own
basis normalisation and its own [5D] conventions) and checks
  1. orthonormality of the MOs in PySCF's AO overlap:  max|C^T S C - 1|
     (a wrong d order or normalisation, or wrong contraction coefficients,
     show up here first);
  2. with --energy E: the RHF energy of the file's density, computed by PySCF
     with exact integrals, against LQCC's energy E (in-core or direct runs;
     not DF);
  3. with --energy: the orbital energies against the diagonal of the PySCF
     Fock matrix in the MO basis.
Prints one line  "ortho <dev> energy <dev> moen <dev>"  (energy and moen
"-" without --energy).

USAGE (in the lqcc-pyscf environment):
  python tools/check_molden.py <file.molden> [--energy E]
"""
import argparse
import numpy as np
from pyscf import scf
from pyscf.tools import molden

ap = argparse.ArgumentParser()
ap.add_argument("molden")
ap.add_argument("--energy", type=float)
args = ap.parse_args()

mol, mo_energy, mo_coeff, mo_occ, _, _ = molden.load(args.molden)
s = mol.intor("int1e_ovlp")
ortho = np.abs(mo_coeff.T @ s @ mo_coeff - np.eye(mo_coeff.shape[1])).max()
out = f"ortho {ortho:.2e}"
if args.energy is not None:
    mf = scf.RHF(mol)
    dm = mf.make_rdm1(mo_coeff, mo_occ)
    e = mf.energy_tot(dm)
    f = mf.get_fock(dm=dm)
    eps = np.diag(mo_coeff.T @ f @ mo_coeff)
    out += f" energy {e - args.energy:.2e} moen {np.abs(eps - mo_energy).max():.2e}"
else:
    out += " energy - moen -"
print(out)
