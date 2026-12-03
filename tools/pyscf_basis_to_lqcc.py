#!/usr/bin/env python3
"""
pyscf_basis_to_lqcc.py  --  write an LQCC basis file from a PySCF basis set
===========================================================================

LQCC reads segmented contractions only (each contracted function has its own
list of primitives).  Generally contracted sets such as cc-pVDZ, in which
several contracted functions share one set of primitives, are written out as
segmented shells: each column of coefficients becomes its own shell and the
shared primitives are repeated.  The functions, and so the energy, are
unchanged; only the integral work grows (LQCC recomputes the shared
primitives for every shell that uses them).

The file is written without atomic density matrices (second integer on the
first line = 0).  To add them for the SAD guess, run LQCC once in GENCONFIG
mode on the new file; it writes <stem>_w_dens.dat (with the flag set to 1).

Shell types above d are refused (LQCC has no f kernels), except with --aux:
an auxiliary (density-fitting) basis may have F and G shells, which only the
density-fitting integrals use.

USAGE (in the lqcc-pyscf environment):
  python tools/pyscf_basis_to_lqcc.py cc-pvdz CCPVDZ.dat
  python tools/pyscf_basis_to_lqcc.py --aux def2-universal-jkfit DEF2UJKFIT.dat
"""
import sys
from pyscf import gto

ELEMENTS = ["H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne"]
SHELL = {0: "S", 1: "P", 2: "D"}
SHELL_AUX = {0: "S", 1: "P", 2: "D", 3: "F", 4: "G"}


def shells(basis, element, SHELL):
    """Return a list of (type, [(exponent, coefficient), ...]) segmented shells."""
    out = []
    for entry in gto.basis.load(basis, element):
        l = entry[0]
        if l not in SHELL:
            sys.exit(f"{element}: shell with l = {l} not supported by LQCC")
        prims = [row for row in entry[1:] if isinstance(row, (list, tuple))]
        ncol = len(prims[0]) - 1
        for col in range(1, ncol + 1):
            seg = [(row[0], row[col]) for row in prims if row[col] != 0.0]
            out.append((SHELL[l], seg))
    return out


def main():
    args = sys.argv[1:]
    aux = "--aux" in args
    if aux:
        args.remove("--aux")
    basis, outfile = args
    shell_types = SHELL_AUX if aux else SHELL
    lines = [f"ELEMENTS {len(ELEMENTS)}   0"]
    for el in ELEMENTS:
        sh = shells(basis, el, shell_types)
        lines.append(str(len(sh)))
        lines.append(f"{el:<5s} 0")
        for typ, seg in sh:
            lines.append(f"{typ}   {len(seg)}   1.00")
            for zeta, c in seg:
                lines.append(f"  {zeta:18.10f}  {c:18.10f}")
        lines.append("****")
    with open(outfile, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"{outfile}: {basis}, elements {ELEMENTS[0]}-{ELEMENTS[-1]}")


if __name__ == "__main__":
    main()
