#!/usr/bin/env python3
"""
make_bench_inputs.py  --  write the BENCHMARK inputs from tests/geometries/
===========================================================================

One input per molecule, tests/bench/<molecule>_bench.inp: direct RHF with the
code's default thresholds (INTTHRESH 1e-12, ECONVTHR 1e-9, PCONVTHR 1e-7),
BENCHMARK Y and BENCHREPEAT 3. The basis set is chosen on the command line
(see run_bench.sh), so one input serves every basis.

USAGE:   python3 tests/bench/make_bench_inputs.py
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
GEOM = os.path.join(os.path.dirname(HERE), "geometries")
MOLECULES = ["isopropanol", "anisole", "camphor", "cholesterol", "valinomycin"]


def main():
    for mol in MOLECULES:
        with open(os.path.join(GEOM, f"{mol}.xyz")) as fh:
            lines = fh.read().split("\n")
        natom = int(lines[0])
        atoms = [l for l in lines[2:] if l.strip()][:natom]
        kw = [("USEDENSITYSUPGUESS", "Y"), ("DIRECTSCF", "Y"),
              ("ECONVTHR", "1.d-9"), ("PCONVTHR", "1.d-7"), ("INTTHRESH", "1.d-12"),
              ("PRINT", "2"), ("NCORE", "0"),
              ("BENCHMARK", "Y"), ("BENCHREPEAT", "3")]
        text = [str(natom), mol] + [f"{k:<18s} {v}" for k, v in kw] + ["GEOMETRY"] + atoms
        with open(os.path.join(HERE, f"{mol}_bench.inp"), "w") as fh:
            fh.write("\n".join(text) + "\n")
        print(f"{mol}_bench.inp  ({natom} atoms)")


if __name__ == "__main__":
    main()
