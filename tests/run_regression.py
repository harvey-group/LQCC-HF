#!/usr/bin/env python3
"""
run_regression.py  --  test harness for the HF code
===================================================

Nine checks, run in this order; the harness passes only if all pass.

  1. DISPATCH COMPLETENESS (static, < 1 s)
     Every i2e_* routine defined in the four integral modules must be called
     exactly once in fock_build_non_diag.f90 (direct Fock build) and in
     cmpt2e.f90 (in-core integrals), and cmpt2e_diag.f90 must call exactly
     the diagonal classes (xy|xy): each once, plus once more for the four
     same-shell classes in the Q_max pre-pass of the shell-pair cutoff. A missing class -- like the
     (sl|pd) bug -- gives a silent energy error, so it is checked first.
     Also: the generated benchmark copy fock_build_non_diag_bench.f90 must be
     up to date with fock_build_non_diag.f90 (tools/make_bench_fock_build.py).

  2. DEAD-CORNER OVER-READS (static, ~2 s)
     Runs scf_overread_check.py on the same four modules; it must report
     nothing. As a guard against a check that passes because it saw
     nothing, at least 55 i2e routines and 200 tracked scratch arrays are
     required.

  3. ENERGY REGRESSION (runs lqcc; quick suite ~40 s on 6 threads)
     Runs a set of jobs from tests/runs/*.inp and compares each with its
     row in tests/reference_energies.dat:
         converged            "SCF Converged" printed, no WARNING line
         |E - E_golden|  <= REG_TOL      (code drift)
         |E - E_extref|  <= VAL_TOL      (physics vs PySCF)
         |E_nuc - E_nuc_ref| <= 1e-8     (geometry / units)

  4. STUB COMPLETENESS (runs lqcc, ~1 s)
     tests/bench/methanol_benchcheck.inp (BENCHCHECK Y, 6-31G(d,p): S, P, D
     and L shells, so the classes of every shell type occur): the stub
     Fock build through the benchmark copy must agree with a brute-force
     build from all stub integrals (bench_check in bench_fock.f90). This is
     the run-time counterpart of check 1: it also catches a class called
     with the wrong shells or digested with a wrong permutation factor.

  5. DENSITY-FITTING INTEGRALS (runs lqcc, ~0.3 s)
     tests/df/methanol_dfcheck.inp (DFCHECK Y, def2-SVP + def2-universal-
     jkfit: auxiliary s..g): the production (P|Q) and (mu nu|P) (module
     df_integrals) must agree with the McMurchie-Davidson reference
     (cmpt_df_simple) in all 15 + 30 classes to 1e-10.

  6. DENSITY-FITTING DERIVATIVE INTEGRALS (runs lqcc, ~0.5 s)
     tests/df/methanol_dfderivcheck.inp (DFDERIVCHECK Y, def2-SVP + def2-
     universal-jkfit): the analytic first derivatives of (mu nu|P) (centres
     A, B, and C by translational invariance) and of (P|Q) (module
     df_integrals) must agree with 4-point finite differences of the
     integrals to 1e-10 of the largest derivative, for every shell pair,
     auxiliary shell, centre and direction (classes up to L_total = 9).

  7. ONE-ELECTRON GENERAL ROUTINES AND DERIVATIVES (runs lqcc, ~0.1 s)
     tests/df/methanol_oederivcheck.inp (OEDERIVCHECK Y, def2-SVP): the
     general S, T, V routines (module oe_integrals) must reproduce the
     production matrices (one_electron_terms.f90) to 1e-12, and their
     analytic first derivatives (centres A, B and, for V, each nucleus)
     must agree with 4-point finite differences to 2e-10 of the largest.

  8. DF-RHF GRADIENT AND DIPOLE MOMENT (runs lqcc, ~1 s)
     tests/df/<molecule>_grad.inp (DENSITYFIT Y, GRADIENT Y, tight SCF) for
     methanol and isopropanol_distorted (every atom displaced, gradient
     elements up to 0.1 Eh/bohr): the nuclear gradient must match PySCF's
     DF-RHF gradient (tests/dfrhf_grad_reference_pyscf.out) to 1e-7 Eh/bohr.
     The five terms (nuc, hcore, pulay, J, K) are compared too and shown,
     but not tested: hcore and J individually depend on the SCF density at
     the 1e-8 level and cancel in the total. The SCF dipole moment (printed
     after every DF-RHF) must match PySCF's to 1e-7 a.u.

  9. MOLDEN OUTPUT (no lqcc runs; tools/check_molden.py on check 3's files, ~5 s)
     The Molden files of check 3's default-threshold jobs (isopropanol in-core
     6-31G(d,p) with L shells, 6-311G(d,p), def2-SVP; direct 6-31G(d,p)) are
     read by PySCF's own Molden reader: the MOs must be orthonormal in PySCF's
     overlap to 1e-10, the RHF energy of the file's density (exact integrals)
     must equal LQCC's to 1e-8 Eh and the orbital energies the diagonal of
     PySCF's Fock matrix to 1e-5 Eh; for the DF job (def2-SVP) orthonormality
     only. Needs the PySCF environment: its python is taken from
     $LQCC_PYSCF_PYTHON, else the lqcc-pyscf conda environment, else the
     python running this script if it can import pyscf; the check is
     skipped (reported, not failed) otherwise.

USAGE
  python3 tests/run_regression.py                  # all nine checks, quick suite
  python3 tests/run_regression.py --static-only    # checks 1 and 2 only
  python3 tests/run_regression.py --suite full     # every reference row (~1 h)
  python3 tests/run_regression.py --hf ./lqcc.old        # test another binary

Exit code: 0 = all checks passed, 1 = a check failed, 2 = setup error.
Job outputs are kept in tests/regression_out/ for inspection.

NOTE: lqcc accepts file names of up to maxpath = 256 characters (molprops)
and stops on a longer one; jobs are run from inside tests/regression_out/
with relative paths.
"""
import argparse
import collections
import importlib.util
import os
import re
import subprocess
import sys
import time

TESTS = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(TESTS)
RUNS = os.path.join(TESTS, "runs")
OUTDIR = os.path.join(TESTS, "regression_out")

INTEGRAL_MODULES = ["s_sp_l_terms.f90", "s_d_l_terms.f90",
                    "s_p_d_terms.f90", "mixed_s_p_d_l_terms.f90"]

# basis tag (used in file names) -> (basis file in ROOT, label in the reference file)
BASES = {"631G":    ("631G.dat",    "6-31G"),
         "631Gd":   ("631Gd.dat",   "6-31Gd"),
         "631Gdp":  ("631Gdp.dat",  "6-31Gdp"),
         "6311Gdp": ("6311Gdp.dat", "6-311Gdp"),
         "def2svp": ("DEF2SVP.dat", "def2-SVP")}

# Quick suite: (molecule, threshold set, mode, basis tag)
QUICK = [("isopropanol", "default", "incore", "631G"),
         ("isopropanol", "default", "incore", "631Gd"),
         ("isopropanol", "default", "incore", "631Gdp"),
         ("isopropanol", "default", "incore", "6311Gdp"),
         ("isopropanol", "default", "incore", "def2svp"),
         ("isopropanol", "default", "direct", "631Gdp"),
         ("isopropanol", "loose",   "incore", "631Gdp"),
         ("isopropanol", "loose",   "direct", "631Gdp"),
         ("anisole",     "default", "direct", "def2svp"),
         ("isopropanol", "df",      "incore", "def2svp")]
AUXBASIS = "DEF2UJKFIT.dat"           # auxiliary basis of the df set
GRAD_TOL = 1e-7                       # DF-RHF gradient vs PySCF, Eh/bohr
DIP_TOL = 1e-7                        # SCF dipole moment vs PySCF, a.u.
GRAD_MOLECULES = ["methanol", "isopropanol_distorted"]   # anisole: reference only

ENUC_TOL = 1e-8
MOLDEN_JOBS = [("isopropanol_default_incore_631Gdp", True), ("isopropanol_default_incore_6311Gdp", True),
               ("isopropanol_default_incore_def2svp", True), ("isopropanol_default_direct_631Gdp", True),
               ("isopropanol_df_incore_def2svp", False)]   # (check 3 job, exact-integral energy check)
MOLDEN_ORTHO_TOL = 1e-10
MOLDEN_E_TOL = 1e-8
MOLDEN_MOEN_TOL = 1e-5
PYSCF_PYTHON_DEFAULT = "/opt/homebrew/Caskroom/miniforge/base/envs/lqcc-pyscf/bin/python"
HF_ARG_MAXLEN = 256                   # maxpath in molprops.f90


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def strip_comments(text):
    """Fortran source with '!' comments removed (no strings with '!' here)."""
    return "\n".join(line.split("!", 1)[0] for line in text.splitlines())


def read_source(src, name):
    with open(os.path.join(src, name)) as fh:
        return strip_comments(fh.read())


def report(ok, label, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}" + (f"  {detail}" if detail else ""))
    return ok


# ---------------------------------------------------------------------------
# Check 1: dispatch completeness
# ---------------------------------------------------------------------------
def defined_i2e(src):
    names = []
    for mod in INTEGRAL_MODULES:
        text = read_source(src, mod)
        # "subroutine i2e_x", optionally prefixed (the kernels are "pure");
        # "end subroutine i2e_x" does not match because of the ^ anchor.
        names += re.findall(r"^[ \t]*(?:(?:pure|elemental|recursive)[ \t]+)*"
                            r"subroutine[ \t]+(i2e_\w+)", text, re.I | re.M)
    return sorted(n.lower() for n in names)


def called_i2e(src, fname):
    text = read_source(src, fname)
    return collections.Counter(n.lower() for n in
                               re.findall(r"\bcall\s+(i2e_\w+)", text, re.I))


def compare_calls(label, calls, expected):
    """expected: set of names that must each be called exactly once."""
    missing = sorted(expected - set(calls))
    repeated = sorted(n for n in expected if calls.get(n, 0) > 1)
    unexpected = sorted(set(calls) - expected)
    problems = []
    if missing:
        problems.append(f"never called: {' '.join(missing)}")
    if repeated:
        problems.append(f"called more than once: {' '.join(repeated)}")
    if unexpected:
        problems.append(f"not expected here: {' '.join(unexpected)}")
    detail = (f"{len(expected)} classes, each called once" if not problems
              else "; ".join(problems))
    return report(not problems, label, detail)


def check_dispatch(src):
    print("\n1. Dispatch completeness (static)")
    defined = defined_i2e(src)
    dupes = sorted(n for n, c in collections.Counter(defined).items() if c > 1)
    ok = report(len(defined) == 55 and not dupes,
                "integral modules define 55 distinct i2e_* routines",
                f"found {len(set(defined))}" + (f", duplicated: {dupes}" if dupes else ""))
    allnames = set(defined)
    # diagonal classes (xy|xy): name i2e_<ab><cd> with <ab> == <cd>
    diagonal = {n for n in allnames if len(n) == 8 and n[4:6] == n[6:8]}
    ok &= compare_calls("fock_build_non_diag.f90 (direct Fock build)",
                        called_i2e(src, "fock_build_non_diag.f90"), allnames)
    ok &= compare_calls("cmpt2e.f90 (in-core integrals)",
                        called_i2e(src, "cmpt2e.f90"), allnames)
    # cmpt2e_diag calls each diagonal class once in its main pass; the four
    # same-shell classes (a shell paired with itself) are called once more in
    # the pre-pass that finds Q_max for the shell-pair cutoff.
    diag_calls = called_i2e(src, "cmpt2e_diag.f90")
    sameshell = {n for n in diagonal if n[4] == n[5]}      # ssss, pppp, dddd, llll
    problems = sorted(n for n in diagonal
                      if diag_calls.get(n, 0) != (2 if n in sameshell else 1))
    problems += sorted(n for n in diag_calls if n not in diagonal)
    ok &= report(not problems, "cmpt2e_diag.f90 (diagonal (xy|xy) pass + Q_max pre-pass)",
                 "10 classes once, the 4 same-shell classes twice" if not problems
                 else "wrong call counts: " + " ".join(f"{n}x{diag_calls.get(n, 0)}" for n in problems))
    ok &= compare_calls("fock_build_non_diag_bench.f90 (benchmark copy)",
                        called_i2e(src, "fock_build_non_diag_bench.f90"), allnames)
    # The benchmark copy is generated from the production routine.
    gen = os.path.join(ROOT, "tools", "make_bench_fock_build.py")
    res = subprocess.run([sys.executable, "-I", gen, "--check"],
                         capture_output=True, text=True)
    ok &= report(res.returncode == 0, "benchmark copy up to date",
                 (res.stdout.strip() or res.stderr.strip()).splitlines()[-1])
    return ok


# ---------------------------------------------------------------------------
# Check 2: dead-corner over-reads
# ---------------------------------------------------------------------------
def check_overread(src):
    print("\n2. Dead-corner over-reads (static, scf_overread_check.py)")
    checker = os.path.join(ROOT, "scf_overread_check.py")
    if not os.path.exists(checker):
        return report(False, "scf_overread_check.py present", f"not found: {checker}")
    files = [os.path.join(src, m) for m in INTEGRAL_MODULES]
    res = subprocess.run([sys.executable, "-I", checker] + files,
                         capture_output=True, text=True)
    found = re.search(r"Total dead-corner over-reads found:\s*(\d+)", res.stdout)
    nfound = int(found.group(1)) if found else -1
    ok = report(res.returncode == 0 and nfound == 0, "no read-but-never-written cells",
                f"checker reported {nfound}" if nfound >= 0 else "checker output not understood")
    if not ok:
        print("\n".join("      " + l for l in res.stdout.splitlines() if "READ-BUT" in l or "rows" in l))

    # Coverage guard: the checker must actually have looked at the routines.
    spec = importlib.util.spec_from_file_location("overread", checker)
    orc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(orc)
    nrout = narr = 0
    for f in files:
        with open(f) as fh:
            for name, body in orc.routines(fh.read()):
                if name.lower().startswith("i2e_"):
                    nrout += 1
                    narr += sum(1 for r in orc.arrays(body).values() if len(r) >= 2)
    ok &= report(nrout >= 55 and narr >= 200, "checker coverage",
                 f"{nrout} i2e routines, {narr} 2-D+ scratch arrays tracked")
    return ok


# ---------------------------------------------------------------------------
# Check 3: energy regression
# ---------------------------------------------------------------------------
def read_reference(path):
    rows = {}
    with open(path) as fh:
        for line in fh:
            if line.lstrip().startswith("#") or not line.strip():
                continue
            f = line.split()
            rows[(f[0], f[1], f[2])] = dict(
                E_golden=float(f[3]), E_extref=float(f[4]), E_nuc=float(f[5]),
                reg=float(f[6]), val=float(f[7]), status=f[8])
    return rows


def parse_output(path):
    r = dict(E=None, Enuc=None, it=0, conv=False, warn=False)
    with open(path) as fh:
        for line in fh:
            m = re.match(r"^\s*(\d+)\s+(-\d+\.\d+)\s", line)
            if m:
                r["it"], r["E"] = int(m.group(1)), float(m.group(2))
            elif "Nuclear repulsion energy" in line:
                r["Enuc"] = float(line.split()[-1])
            elif "SCF Converged" in line:
                r["conv"] = True
            elif "WARNING" in line:
                r["warn"] = True
    return r


def full_suite(ref):
    """Every reference row; in-core for isopropanol, direct otherwise."""
    label_to_tag = {lab: tag for tag, (_, lab) in BASES.items()}
    jobs = []
    for (mol, blabel, setname) in ref:
        mode = "incore" if mol == "isopropanol" else "direct"
        jobs.append((mol, setname, mode, label_to_tag[blabel]))
    return jobs


def run_job(hf, mol, setname, mode, btag, threads):
    """Run one reference job inside OUTDIR; return (output path, wall seconds, error)."""
    aux = os.path.join(ROOT, AUXBASIS) if setname == "df" else None
    return run_hf(hf, os.path.join(RUNS, f"{mol}_{setname}_{mode}.inp"),
                  os.path.join(ROOT, BASES[btag][0]),
                  f"{mol}_{setname}_{mode}_{btag}.out", threads, aux)


def run_hf(hf, inp_path, bas_path, out, threads, aux_path=None):
    """Run lqcc inside OUTDIR with short relative paths (see NOTE above),
    with an auxiliary basis as 4th argument if aux_path is given;
    return (output path, wall seconds, error message or None)."""
    os.makedirs(OUTDIR, exist_ok=True)
    inp = os.path.relpath(inp_path, OUTDIR)
    bas = os.path.relpath(bas_path, OUTDIR)
    args = [inp, bas, out] + [os.path.relpath(p, OUTDIR) for p in (aux_path,) if p]
    for a in args:
        if len(a) > HF_ARG_MAXLEN:
            return None, 0., f"argument longer than {HF_ARG_MAXLEN} chars: {a}"
    if not os.path.exists(os.path.join(OUTDIR, inp)):
        return None, 0., f"input not found: {inp}"
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_STACKSIZE="64M")
    t0 = time.time()
    res = subprocess.run([hf] + args, cwd=OUTDIR, env=env,
                         capture_output=True, text=True)
    wall = time.time() - t0
    log = os.path.join(OUTDIR, out[:-4] + ".log")
    if res.stdout.strip() or res.stderr.strip():
        with open(log, "w") as fh:
            fh.write(res.stdout + res.stderr)
    elif os.path.exists(log):
        os.remove(log)
    if res.returncode != 0:
        return os.path.join(OUTDIR, out), wall, f"lqcc exit code {res.returncode} (see {log})"
    return os.path.join(OUTDIR, out), wall, None


def check_energies(hf, refpath, suite, threads):
    print(f"\n3. Energy regression ({suite} suite, {threads} threads, {hf})")
    ref = read_reference(refpath)
    jobs = QUICK if suite == "quick" else full_suite(ref)
    os.makedirs(OUTDIR, exist_ok=True)
    print(f"  {'job':<38}{'E':>18} {'dE/REG':>8} {'dE/VAL':>8} {'cyc':>4} {'s':>6}")
    ok_all = True
    for mol, setname, mode, btag in jobs:
        name = f"{mol}_{setname}_{mode}_{btag}"
        row = ref.get((mol, BASES[btag][1], setname))
        if row is None:
            ok_all &= report(False, name, "no row in reference file")
            continue
        out, wall, err = run_job(hf, mol, setname, mode, btag, threads)
        if err:
            ok_all &= report(False, name, err)
            continue
        r = parse_output(out)
        problems = []
        if r["E"] is None:
            problems.append("no SCF energy in output")
        else:
            if not r["conv"] or r["warn"]:
                problems.append("not converged")
            if abs(r["E"] - row["E_golden"]) > row["reg"]:
                problems.append(f"|E-E_golden|={abs(r['E'] - row['E_golden']):.1e} > REG_TOL")
            if row["E_extref"] == row["E_extref"] and abs(r["E"] - row["E_extref"]) > row["val"]:
                problems.append(f"|E-E_extref|={abs(r['E'] - row['E_extref']):.1e} > VAL_TOL")
        if r["Enuc"] is None or abs(r["Enuc"] - row["E_nuc"]) > ENUC_TOL:
            problems.append("E_nuc mismatch")
        ok = not problems
        ok_all &= ok
        if r["E"] is not None:
            reg = abs(r["E"] - row["E_golden"]) / row["reg"]
            val = abs(r["E"] - row["E_extref"]) / row["val"]
            line = f"{name:<38}{r['E']:18.10f} {reg:8.3f} {val:8.3f} {r['it']:4d} {wall:6.1f}"
        else:
            line = f"{name:<38}"
        print(f"  [{'PASS' if ok else 'FAIL'}] {line}" + ("  " + "; ".join(problems) if problems else ""))
    print("  (dE/REG, dE/VAL: deviation as a fraction of the row's tolerance; must be <= 1)")
    return ok_all


# ---------------------------------------------------------------------------
# Check 4: stub completeness (run time)
# ---------------------------------------------------------------------------
def check_benchcheck(hf, threads):
    print(f"\n4. Stub completeness (BENCHCHECK, methanol 6-31G(d,p), {threads} threads)")
    out, wall, err = run_hf(hf, os.path.join(TESTS, "bench", "methanol_benchcheck.inp"),
                            os.path.join(ROOT, "631Gdp.dat"), "methanol_benchcheck.out", threads)
    if err:
        return report(False, "BENCHCHECK job", err)
    lines = [l.strip() for l in open(out) if l.startswith(" BENCHCHECK")]
    verdict = [l for l in lines if "max|F_bench - F_ref|" in l]
    ok = len(verdict) == 1 and verdict[0].endswith("PASS")
    detail = " | ".join(l.replace("BENCHCHECK: ", "") for l in lines) or "no BENCHCHECK lines in output"
    return report(ok, f"stub Fock build = brute force ({wall:.1f} s)", detail)


# ---------------------------------------------------------------------------
# Check 5: density-fitting integrals (run time)
# ---------------------------------------------------------------------------
def check_dfcheck(hf, threads):
    print(f"\n5. Density-fitting integrals (DFCHECK, methanol def2-SVP + def2-universal-jkfit, {threads} threads)")
    out, wall, err = run_hf(hf, os.path.join(TESTS, "df", "methanol_dfcheck.inp"),
                            os.path.join(ROOT, "DEF2SVP.dat"), "methanol_dfcheck.out", threads,
                            os.path.join(ROOT, AUXBASIS))
    if err:
        return report(False, "DFCHECK job", err)
    lines = open(out).read().splitlines()
    verdicts = [l.split() for l in lines if l.strip().startswith("all classes:")]
    ok = len(verdicts) == 2 and all(v[-1] == "PASS" for v in verdicts)
    detail = (f"(P|Q) max err {verdicts[0][2]}, (mu nu|P) max err {verdicts[1][2]}"
              if len(verdicts) == 2 else "verdict lines missing")
    return report(ok, f"production = reference, 15 + 30 classes ({wall:.1f} s)", detail)


# ---------------------------------------------------------------------------
# Check 6: density-fitting derivative integrals (run time)
# ---------------------------------------------------------------------------
def check_dfderivcheck(hf, threads):
    print(f"\n6. DF derivative integrals (DFDERIVCHECK, methanol def2-SVP + def2-universal-jkfit, {threads} threads)")
    out, wall, err = run_hf(hf, os.path.join(TESTS, "df", "methanol_dfderivcheck.inp"),
                            os.path.join(ROOT, "DEF2SVP.dat"), "methanol_dfderivcheck.out", threads,
                            os.path.join(ROOT, AUXBASIS))
    if err:
        return report(False, "DFDERIVCHECK job", err)
    lines = [l.strip() for l in open(out) if "max|analytic - finite difference|" in l]
    ok = len(lines) == 2 and all(l.endswith("PASS") for l in lines)
    detail = " | ".join(l.replace("DFDERIVCHECK: ", "").split(":", 1)[0] + ":" +
                        l.split("=", 1)[1].split("(max")[0].rstrip() for l in lines) \
             if len(lines) == 2 else "verdict lines missing"
    return report(ok, f"analytic = finite differences ({wall:.1f} s)", detail)


# ---------------------------------------------------------------------------
# Check 7: one-electron general routines and derivatives (run time)
# ---------------------------------------------------------------------------
def check_oederivcheck(hf, threads):
    print(f"\n7. One-electron general routines and derivatives (OEDERIVCHECK, methanol def2-SVP, {threads} threads)")
    out, wall, err = run_hf(hf, os.path.join(TESTS, "df", "methanol_oederivcheck.inp"),
                            os.path.join(ROOT, "DEF2SVP.dat"), "methanol_oederivcheck.out", threads)
    if err:
        return report(False, "OEDERIVCHECK job", err)
    lines = [l.strip() for l in open(out) if l.startswith(" OEDERIVCHECK:") and "max dev" in l]
    ok = len(lines) == 6 and all(l.endswith("PASS") for l in lines)
    detail = " | ".join(l.split()[1] + (" val " if "production" in l else " ") +
                        l.split("max dev =")[1].split()[0] for l in lines) \
             if len(lines) == 6 else "verdict lines missing"
    return report(ok, f"S, T, V = production; derivatives = finite differences ({wall:.1f} s)", detail)


# ---------------------------------------------------------------------------
# Check 8: DF-RHF gradient and dipole (run time)
# ---------------------------------------------------------------------------
GRAD_TERMS = ("total", "nuc", "hcore", "pulay", "J", "K")


def read_grad_ref():
    """(molecule, term) -> list of [x, y, z] per atom, and (molecule,
    "dipole") -> [x, y, z], from the PySCF file."""
    ref = {}
    for line in open(os.path.join(TESTS, "dfrhf_grad_reference_pyscf.out")):
        p = line.split()
        if line.startswith("#"):
            continue
        if len(p) == 7 and p[1] in GRAD_TERMS:
            ref.setdefault((p[0], p[1]), []).append([float(v) for v in p[4:7]])
        elif len(p) == 5 and p[1] == "dipole":
            ref[(p[0], "dipole")] = [float(v) for v in p[2:5]]
    return ref


def read_grad_out(lines):
    """term -> list of [x, y, z] per atom, from an lqcc output (PRINT 2)."""
    got = {}
    for i, line in enumerate(lines):
        if line.strip() == "DF-RHF gradient (Eh/bohr)":
            key, start = "total", i + 2
        elif line.startswith(" Gradient term "):
            key, start = line.split()[2], i + 1
        else:
            continue
        rows = []
        for row in lines[start:]:
            p = row.split()
            if len(p) != 5 or not p[0].isdigit():
                break
            rows.append([float(v) for v in p[2:5]])
        got[key] = rows
    return got


def check_gradient(hf, threads):
    print(f"\n8. DF-RHF gradient and dipole (GRADIENT Y, def2-SVP + def2-universal-jkfit, {threads} threads)")
    ref = read_grad_ref()
    ok_all = True
    for mol in GRAD_MOLECULES:
        out, wall, err = run_hf(hf, os.path.join(TESTS, "df", f"{mol}_grad.inp"),
                                os.path.join(ROOT, "DEF2SVP.dat"), f"{mol}_grad.out", threads,
                                os.path.join(ROOT, AUXBASIS))
        if err:
            ok_all = report(False, f"{mol} gradient job", err) and ok_all
            continue
        lines = open(out).read().splitlines()
        got = read_grad_out(lines)
        dip = [l for l in lines if l.startswith(" SCF dipole moment (a.u.):")]
        ddip = (max(abs(float(a) - b) for a, b in zip(dip[0].split(":")[1].split(), ref[(mol, "dipole")]))
                if dip else float("inf"))
        dev = {}
        for term in GRAD_TERMS:
            r, g = ref[(mol, term)], got.get(term, [])
            if len(r) != len(g):
                dev[term] = float("inf")
                continue
            dev[term] = max(abs(a - b) for ra, ga in zip(r, g) for a, b in zip(ra, ga))
        ok = dev["total"] <= GRAD_TOL and ddip <= DIP_TOL
        detail = f"gradient {dev['total']:.1e} (tol {GRAD_TOL:.0e}), dipole {ddip:.1e} (tol {DIP_TOL:.0e}); terms " + \
                 " ".join(f"{t} {dev[t]:.0e}" for t in GRAD_TERMS[1:])
        ok_all = report(ok, f"{mol} = PySCF ({wall:.1f} s)", detail) and ok_all
    return ok_all


# ---------------------------------------------------------------------------
# Check 9: Molden output, read back by PySCF (run time, after check 3)
# ---------------------------------------------------------------------------
def check_molden():
    print("\n9. Molden output (check 3's files, read by PySCF: tools/check_molden.py)")
    py = os.environ.get("LQCC_PYSCF_PYTHON", PYSCF_PYTHON_DEFAULT)
    if not os.access(py, os.X_OK):
        # fall back to the python running this script, if it has PySCF
        if importlib.util.find_spec("pyscf") is not None:
            py = sys.executable
        else:
            print(f"  [SKIP] no PySCF python ({py}); set LQCC_PYSCF_PYTHON")
            return True
    ok_all = True
    for job, exact in MOLDEN_JOBS:
        out = os.path.join(OUTDIR, job + ".out")
        mfile = os.path.join(OUTDIR, job + ".molden")
        if not os.path.exists(out) or f"Molden format to {job}.molden" not in open(out).read():
            ok_all = report(False, job, "no Molden file written by this run") and ok_all
            continue
        cmd = [py, os.path.join(ROOT, "tools", "check_molden.py"), mfile]
        if exact:
            cmd += ["--energy", repr(parse_output(out)["E"])]
        p = subprocess.run(cmd, capture_output=True, text=True)
        f = p.stdout.split()
        if p.returncode != 0 or len(f) != 6:
            ok_all = report(False, job, "check_molden.py failed: " + p.stderr.strip()[-200:]) and ok_all
            continue
        ortho = float(f[1])
        ok = ortho <= MOLDEN_ORTHO_TOL
        detail = f"max|C^T S C - 1| {ortho:.1e}"
        if exact:
            de, dm = float(f[3]), float(f[5])
            ok = ok and abs(de) <= MOLDEN_E_TOL and dm <= MOLDEN_MOEN_TOL
            detail += f", E(PySCF) - E(LQCC) {de:.1e}, max|eps| dev {dm:.1e}"
        ok_all = report(ok, job, detail) and ok_all
    return ok_all


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hf", default=os.path.join(ROOT, "lqcc"), help="lqcc binary to test")
    ap.add_argument("--reference", default=os.path.join(TESTS, "reference_energies.dat"))
    ap.add_argument("--src", default=ROOT, help="folder with the .f90 sources (static checks)")
    ap.add_argument("--suite", choices=["quick", "full"], default="quick")
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--static-only", action="store_true", help="checks 1 and 2 only")
    args = ap.parse_args()

    hf = os.path.abspath(args.hf)
    if not args.static_only and not os.access(hf, os.X_OK):
        print(f"setup error: {hf} is not an executable"); return 2
    if not os.path.exists(args.reference):
        print(f"setup error: {args.reference} not found"); return 2

    t0 = time.time()
    results = [("dispatch completeness", check_dispatch(args.src)),
               ("dead-corner over-reads", check_overread(args.src))]
    if not args.static_only:
        results.append(("energy regression",
                        check_energies(hf, args.reference, args.suite, args.threads)))
        results.append(("stub completeness", check_benchcheck(hf, args.threads)))
        results.append(("DF integrals", check_dfcheck(hf, args.threads)))
        results.append(("DF derivative integrals", check_dfderivcheck(hf, args.threads)))
        results.append(("1e derivative integrals", check_oederivcheck(hf, args.threads)))
        results.append(("DF-RHF gradient and dipole", check_gradient(hf, args.threads)))
        results.append(("Molden output", check_molden()))

    print(f"\nSummary ({time.time() - t0:.0f} s):")
    for name, ok in results:
        print(f"  {'PASS' if ok else 'FAIL'}  {name}")
    allok = all(ok for _, ok in results)
    print("ALL CHECKS PASSED" if allok else "REGRESSION HARNESS FAILED")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
