# LQCC: a Leuven Quantum-Chemistry Code (Hartree–Fock)

LQCC is a small Hartree–Fock program (Fortran 90, OpenMP) for Gaussian basis
sets. It accompanies a paper on the efficiency of Hartree–Fock calculations,
and it is written to be read: the code is explicit, so that the machinery
around the integral kernels can be followed. That machinery covers screening,
shell-quartet dispatch, Fock-matrix digestion and SCF convergence.

LQCC runs restricted Hartree–Fock in three modes:

- **in-core**: all two-electron integrals are computed once and stored;
- **integral-direct**: the integrals are recomputed every cycle, with
  incremental Fock builds and density-weighted Schwarz screening;
- **density fitting (DF, RI-JK)**: three-index integrals with a Coulomb metric.

It also has in-core UHF. With DF it gives the RHF dipole moment and the
analytic nuclear gradient. It can write the orbitals in Molden format. Basis
sets may contain s, p, d (spherical) and sp (L) shells; auxiliary basis sets
go up to g.

Author: Jeremy Harvey (KU Leuven).

## Building

You need gfortran with OpenMP, and BLAS/LAPACK.

```bash
make                    # Apple silicon (the makefile default)
make FFLAGS="-O3 -fopenmp -march=native -framework accelerate"   # Intel Mac
make FFLAGS="-O3 -fopenmp -march=native" LDFLAGS="-lopenblas"    # Linux
```

The executable is `lqcc`. `make clean` removes the build products.

## Running

```bash
lqcc <input> <basis file> <output> [<auxiliary basis file>]
```

- `<basis file>`: one of the `*.dat` files at the top level.
- `<auxiliary basis file>`: only for density fitting (`DENSITYFIT Y`). It is
  `DEF2UJKFIT.dat` (def2-universal-JKFIT).
- Each file name may be up to 256 characters long.
- The number of threads is set by `OMP_NUM_THREADS`. Large direct jobs may
  need `OMP_STACKSIZE=64M`.
- Extra files are named after `<output>` with its extension replaced:
  `.molden` (orbitals), `.pairs` (`DUMPPAIRS`) and `.rpq` (`DUMPRPQ`).

Example:

```bash
OMP_NUM_THREADS=4 ./lqcc tests/runs/camphor_df_incore.inp DEF2SVP.dat camphor.out DEF2UJKFIT.dat
```

### Input file

```
27                         <- number of atoms
camphor                    <- title line
DIRECTSCF          Y       <- keyword lines, in any order (all optional)
USEDENSITYSUPGUESS Y
GEOMETRY                   <- the geometry follows
 O   -1.495599   -1.589999    1.884999      <- symbol, x, y, z (Angstrom)
 ...
```

Keywords are case-insensitive. Y/N flags default to N unless stated
otherwise. An unknown keyword gives a warning and is ignored.

| Keyword | Meaning (default) |
|---|---|
| `DIRECTSCF Y` | integral-direct RHF (default: in-core) |
| `DENSITYFIT Y` | density-fitted RHF; needs the auxiliary basis as 4th argument |
| `UHF Y`, `MULT m` | in-core UHF; `MULT` > 1 switches UHF on (multiplicity 1) |
| `CHARGE q` | molecular charge (0) |
| `USEDENSITYSUPGUESS Y` | superposition of atomic densities (SAD) start (default: core Hamiltonian) |
| `INTTHRESH t` | integral threshold τ for shell pairs and quartets (1e-12) |
| `PRIMTHRESH t` | primitive-pair threshold (1e-4 × `INTTHRESH`) |
| `ECONVTHR e` | convergence on the energy change (1e-9 Eh) |
| `PCONVTHR p` | convergence on the DIIS error max\|FDS−SDF\| (1e-7) |
| `MAXITER n` | maximum SCF cycles (50) |
| `LEVELSHIFT s` | level shift (0) |
| `PRINT n` | print level (1) |
| `MOLDEN Y/N` | write the RHF orbitals in Molden format (Y) |
| `GRADIENT Y` | DF-RHF nuclear gradient (`DENSITYFIT Y` only). The dipole moment is printed after every DF-RHF run. |

The paper uses two threshold sets. **Tight** is the default. **Loose** is
`INTTHRESH 1e-10`, `ECONVTHR 1e-7` and `PCONVTHR 1e-5`.

Analysis and check modes:

| Keyword | Meaning |
|---|---|
| `BENCHMARK Y`, `BENCHREPEAT n` | direct RHF only: after convergence, time repeated full and incremental Fock builds in their parts (integrals, digestion, screening), with Schwarz-only and unscreened variants (`bench_fock.f90`) |
| `DUMPPAIRS Y` | direct RHF only: write every shell pair with its distance, Schwarz factor and density blocks (`.pairs`) |
| `DUMPRPQ Y` | direct RHF only: histograms of the shell quartets by the distance between their pairs, with Coulomb and exchange energies (`.rpq`) |
| `INTEGRALTIMING Y` | in-core: compute all integrals without storing them, timing only |
| `INTEGRALCHECK Y`, `DFCHECK Y`, `DFDERIVCHECK Y`, `OEDERIVCHECK Y`, `BENCHCHECK Y` | compare the production integrals (and their derivatives) against brute-force references; used by the regression tests |
| `GENCONFIG Y` | compute the atomic densities for the SAD guess for all elements of a basis file and write a new file (`examples/genconfig.inp`) |

### Basis files

`631G`, `631Gd`, `631Gdp` (6-31G(d,p)), `6311Gdp`, `DEF2SV`, `DEF2SVP` and
`CCPVDZ` hold orbital basis sets together with their atomic SAD densities.
`DEF2UJKFIT` is the JK-fitting auxiliary basis. To convert a basis set from
PySCF, use `tools/pyscf_basis_to_lqcc.py`; then add the atomic densities with
`GENCONFIG`.

The basis-set exponents and contraction coefficients are standard published
data, as distributed by basis-set libraries such as the Basis Set Exchange
(B. P. Pritchard et al., J. Chem. Inf. Model. 59, 4814 (2019)). If you use
them, please cite the original papers:

- 6-31G: W. J. Hehre, R. Ditchfield and J. A. Pople, J. Chem. Phys. 56,
  2257 (1972); d polarisation functions: P. C. Hariharan and J. A. Pople,
  Theor. Chim. Acta 28, 213 (1973); second row: M. M. Francl et al.,
  J. Chem. Phys. 77, 3654 (1982).
- 6-311G(d,p): R. Krishnan, J. S. Binkley, R. Seeger and J. A. Pople,
  J. Chem. Phys. 72, 650 (1980).
- cc-pVDZ: T. H. Dunning, Jr., J. Chem. Phys. 90, 1007 (1989).
- def2-SV(P), def2-SVP: F. Weigend and R. Ahlrichs, Phys. Chem. Chem. Phys.
  7, 3297 (2005).
- def2-universal-JKFIT: F. Weigend, Phys. Chem. Chem. Phys. 4, 4285 (2002).

The atomic SAD densities in the same files were computed with LQCC
(`GENCONFIG`).

## Tests

```bash
python3 tests/run_regression.py --threads 4    # about 1 minute
```

The script runs nine checks; their docstring explains each one:

- static checks on the integral dispatch;
- RHF energies against `tests/reference_energies.dat`, which holds LQCC's
  own values and PySCF's;
- the DF integrals and their derivatives;
- the DF-RHF gradient and dipole against PySCF;
- the Molden files, read back by PySCF. This check is skipped if PySCF is
  not available.

`--suite full` runs every reference row: five molecules, five basis sets,
in-core, direct and DF. It takes about an hour.

## Reproducing the paper's data

All timings in the paper were measured on an Apple M3 laptop with 16 GB of
memory, on 4 threads unless stated otherwise. The test molecules are in
`tests/geometries/`.

**Tables of timings.** The inputs, job lists and outputs are in
`tests/bench/results_*_2026-11-18/`.

```bash
make                                           # lqcc in the top folder
cd tests/bench && caffeinate -i ./run_all_2026-11-18.sh
python3 make_tables_2026-11-18.py              # SUMMARY_2026-11-18.txt and tables_2026-11-18.tex
```

`run_batch.sh` uses macOS `pmset` to stop the batch when the machine is not
on AC power. Each job file `jobs.txt` lists the output stem, input, basis
file, thread count and auxiliary basis of every job, so the runs can also
be made by hand. Jobs shorter than a minute were run three times, and the
fastest run is used.

| Paper table | Data | Section of `SUMMARY_2026-11-18.txt` |
|---|---|---|
| In-core integral generation | `results_integrals_2026-11-18/` | TABLE 1 |
| Whole-SCF wall times (in-core, direct, DF) | `results_scf_2026-11-18/` | TABLE 2 |
| Anatomy of a direct Fock build; screening levels | `results_bench_2026-11-18/` (`BENCHMARK Y`) | TABLE 3 |
| Steps of DF-RHF | `results_scf_2026-11-18/` (DF jobs) | TABLE 4 |

**Figures.** The figures are made with Julia and Plots.jl (GR backend):

```bash
cd tests/bench/pairdump
../../../lqcc valinomycin_pairs.inp ../../../DEF2SVP.dat valinomycin_pairs.out   # about 35 min on 4 threads
julia plot_pairs.jl valinomycin_pairs.pairs pair_decay_valinomycin                 # shell-pair decay
julia plot_rpq.jl valinomycin_rpq.rpq quartet_distance_valinomycin                 # quartets vs R_PQ
cd .. && julia incore_vs_direct.jl                                                 # in-core vs direct vs DF
```

- The `.pairs` file of valinomycin (27 MB) is not included, so the first
  command remakes it.
- The `.rpq` histograms of camphor, cholesterol and valinomycin are included,
  with their inputs and outputs. `*_rpq.inp` remakes them.
- `incore_vs_direct.jl` holds the wall times of the whole-SCF table
  (4 threads).

## Licence

LQCC is released under the MIT licence; see `LICENSE`.
