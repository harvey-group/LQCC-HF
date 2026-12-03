#!/usr/bin/env python3
"""
make_tables_2026-11-18.py  --  paper tables from the timing runs of 2026-11-18
=============================================================================

USAGE:  python3 tests/bench/make_tables_2026-11-18.py

Reads the outputs in
  results_integrals_2026-11-18/  (table 1: in-core integral generation, 1 thread)
  results_scf_2026-11-18/        (table 2: whole SCF by mode; table 4: DF breakdown)
  results_bench_2026-11-18/      (table 3: direct Fock-build anatomy, 4 threads)
and writes
  SUMMARY_2026-11-18.txt   plain-text tables with every number used
  tables_2026-11-18.tex    the four LaTeX tables

Jobs shorter than a minute were run three times (_r2, _r3); the minimum wall
time is used, and the components (table 4) come from that same fastest run.
"""
import glob
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import summarize_bench  # noqa: E402  (parse() of the BENCHMARK outputs)

MOLS = [("isopropanol", "Isopropanol"), ("anisole", "Anisole"), ("camphor", "Camphor"),
        ("cholesterol", "Cholesterol"), ("valinomycin", "Valinomycin")]


def tsec(line):
    m = re.search(r"(\d+) min\s+([\d.]+) sec", line)
    return int(m.group(1)) * 60 + float(m.group(2))


def repeats(stem):
    """The output of a job and its repeats (stem.out, stem_r2.out, stem_r3.out) that exist."""
    files = [stem + ".out", stem + "_r2.out", stem + "_r3.out"]
    return [f for f in files if os.path.exists(f)]


def wall(path):
    for line in open(path):
        if "Total wall time" in line:
            return tsec(line)
    return None


# ---------------------------------------------------------------- table 1
def parse_integrals(path):
    """Shell quartets, screening and integral time of an in-core or INTEGRALTIMING run."""
    d = {"cls": 0, "scr": 0}
    for line in open(path):
        if "Total contracted shell pairs:" in line:
            d["pairs_all"] = int(line.split()[-1])
        elif "Significant shell pairs after screening:" in line:
            d["pairs"] = int(line.split()[-1])
        elif re.match(r"^\([spdl]{2}\|[spdl]{2}\)\s+\d", line):
            t = line.split()
            d["cls"] += int(t[1])
            d["scr"] += int(t[3])
        elif "Two-electron integrals (in-core" in line:
            d["tint"] = tsec(line)
        elif "Total wall time" in line:
            d["ttot"] = tsec(line)
        elif "Contracted BFs:" in line:
            d["nbf"] = int(line.split()[-1])
        elif "Packed in-core integral store" in line or "would need" in line:
            d["gib"] = float(re.search(r"([\d.]+) GiB", line).group(1))
    d["tot"] = d["pairs_all"] * (d["pairs_all"] + 1) // 2
    d["comp"] = d["cls"] - d["scr"] + d["pairs"]
    return d


def table1():
    D = os.path.join(HERE, "results_integrals_2026-11-18")
    rows = []
    for m, lab in MOLS[:4]:
        for b, bl in [("631Gdp", "6-31G(d,p)"), ("DEF2SVP", "def2-SVP")]:
            nost = [parse_integrals(f) for f in repeats(f"{D}/{m}_{b}_1_nostore")]
            stor = [parse_integrals(f) for f in repeats(f"{D}/{m}_{b}_1")]
            if not nost:
                continue
            a = nost[0]
            tcomp = min(x["tint"] for x in nost)          # compute only
            if stor:
                tint = min(x["tint"] for x in stor)        # compute and store
                tscf = min(x["ttot"] for x in stor)
            else:
                tint, tscf = tcomp, None
            rows.append(dict(mol=lab, basis=bl, nbf=a["nbf"], quart=a["tot"],
                             scr=100 * (1 - a["comp"] / a["tot"]), comp=a["comp"], tint=tint,
                             tcomp=tcomp, nsq=1e9 * tcomp / a["comp"], gib=a["gib"], scf=tscf,
                             nrep=len(nost)))
    return rows


# ---------------------------------------------------------------- table 2
def parse_scf(path):
    d = {"wall": None, "cyc": None, "e": None, "conv": False}
    started = False
    for line in open(path):
        if "Contracted BFs:" in line:
            d["nbf"] = int(line.split()[-1])
        elif "Starting HF cycles" in line:
            started = True
        elif started and "SCF Converged" in line:
            d["conv"] = True
            started = False
        elif started and re.match(r"^\s*\d+\s+-\d+\.\d+", line):
            t = line.split()
            d["cyc"], d["e"] = int(t[0]), float(t[1])
        elif "Total wall time" in line:
            d["wall"] = tsec(line)
    return d


def table2():
    D = os.path.join(HERE, "results_scf_2026-11-18")
    rows = []
    for m, lab in MOLS:
        for mode in ("incore", "direct", "df"):
            r = {"mol": lab, "mode": mode}
            for t in (1, 4):
                files = repeats(f"{D}/{m}_{mode}_{t}t")
                runs = [parse_scf(f) for f in files]
                runs = [x for x in runs if x["wall"] is not None]
                if not runs:
                    continue
                if not all(x["conv"] for x in runs):
                    raise SystemExit(f"not converged: {m}_{mode}_{t}t")
                best = min(runs, key=lambda x: x["wall"])
                r[t] = best["wall"]
                r["n%d" % t] = len(runs)
                r["nbf"], r["cyc"], r["e"] = best["nbf"], best["cyc"], best["e"]
            if 1 in r or 4 in r:
                rows.append(r)
    return rows


# ---------------------------------------------------------------- table 4
def parse_df(path):
    d = {}
    for line in open(path):
        if "Auxiliary functions (spherical):" in line:
            d["naux"] = int(line.split()[-1])
        elif "Fitted three-index integrals:" in line:
            d["gib"] = float(re.search(r"([\d.]+) GiB", line).group(1))
        elif "DF metric and Cholesky factor:" in line:
            d["metric"] = tsec(line)
        elif "DF three-index integrals:" in line:
            d["three"] = tsec(line)
        elif "DF fitted integrals B = T L^-T:" in line:
            d["bfit"] = tsec(line)
        elif "DF Fock builds, total time" in line:
            t = line.split()
            d["j"], d["k"] = float(t[t.index("J") + 1]), float(t[t.index("K") + 1])
        elif "Density-fitted RHF:" in line:
            d["scf"] = tsec(line)
        elif "Total wall time" in line:
            d["wall"] = tsec(line)
        elif "Contracted BFs:" in line:
            d["nbf"] = int(line.split()[-1])
    return d


def table4():
    D = os.path.join(HERE, "results_scf_2026-11-18")
    rows = []
    for m, lab in MOLS[:4]:
        r = {"mol": lab}
        for t in (1, 4):
            runs = [parse_df(f) for f in repeats(f"{D}/{m}_df_{t}t")]
            best = min(runs, key=lambda x: x["wall"])
            r[t] = best
            r["spreadJ%d" % t] = (min(x["j"] for x in runs), max(x["j"] for x in runs))
        rows.append(r)
    return rows


# ---------------------------------------------------------------- table 3
def pct(x):
    """A percentage: one decimal, two below 1 %."""
    if x < 1:
        return f"{x:.2f}"
    return f"{x:.1f}"


def table3():
    D = os.path.join(HERE, "results_bench_2026-11-18")
    order = [("camphor_def2svp", "Camphor", "def2-SVP"),
             ("cholesterol_def2svp", "Cholesterol", "def2-SVP"),
             ("cholesterol_6311Gdp", "Cholesterol", "6-311G(d,p)"),
             ("valinomycin_631G", "Valinomycin", "6-31G"),
             ("valinomycin_def2svp", "Valinomycin", "def2-SVP")]
    rows = []
    for stem, lab, bl in order:
        path = f"{D}/{stem}_bench.out"
        nbf, threads, full, tiers, total, counts = summarize_bench.parse(path)
        text = open(path).read()
        nreb = int(re.search(r"\(\s*(\d+) rebuilds per variant\)", text).group(1))
        # all quartets of shell pairs, n_p (n_p + 1) / 2 with n_p = n_sh (n_sh + 1) / 2,
        # and the retained pairs, whose diagonal quartets (ab|ab) are always computed
        npair = int(re.search(r"Total contracted shell pairs:\s+(\d+)", text).group(1))
        nsig = int(re.search(r"Significant shell pairs after screening:\s+(\d+)", text).group(1))
        nall = npair * (npair + 1) // 2
        dens = []
        for j, (label, rej, comp, prim) in enumerate(counts):
            r0b, r3, r4, r5 = (tiers[v][j] for v in ("R0b", "R3", "R4", "R5"))
            dens.append(dict(label=label, r0b=r0b, rej=100 * rej / total,
                             compall=100 * (comp + nsig) / nall,
                             intp=100 * (r0b - r3) / r0b, dig=100 * (r0b - r4) / r0b,
                             floor=100 * r5 / r0b, gap=100 * ((r3 + r4) - (r0b + r5)) / r0b,
                             nsint=1e9 * (r4 - r5) / comp, nsdig=1e9 * (r3 - r5) / comp))
        rows.append(dict(mol=lab, basis=bl, nbf=nbf, thr=threads, nreb=nreb, total=total,
                         r0=full["R0"], r1=full["R1"], r2=full["R2"], dens=dens))
    return rows


# ---------------------------------------------------------------- output
def fmt(x, nd=2, dash="---"):
    return dash if x is None else f"{x:.{nd}f}"


def sig(x):
    """Wall times with about three significant figures."""
    if x is None:
        return "---"
    if x >= 100:
        return f"{x:.0f}"
    if x >= 10:
        return f"{x:.1f}"
    return f"{x:.2f}"


def main():
    t1, t2, t3, t4 = table1(), table2(), table3(), table4()
    txt, tex = [], []

    # ---- text
    txt.append("Timing runs 2026-11-18 (Apple M3, AC power, Low Power Mode off, checked every 5 s),")
    txt.append("code: main after the Boys rewrite 9304526; direct runs with 2b793c6 (clean-rebuild rule).")
    txt.append("Default thresholds (INTTHRESH 1e-12, ECONVTHR 1e-9, PCONVTHR 1e-7), SAD guess.")
    txt.append("Jobs under 1 min: 3 runs, minimum wall time used. Made by make_tables_2026-11-18.py.\n")
    txt.append("TABLE 1  In-core integrals, 1 thread (store: compute and store; nostore: compute only)")
    txt.append(f"{'molecule':12s} {'basis':11s} {'N':>4s} {'quartets':>10s} {'scr%':>5s} {'computed':>10s} "
               f"{'int(s)':>7s} {'comp(s)':>7s} {'ns/q':>5s} {'GiB':>8s} {'SCF(s)':>7s} rep")
    for r in t1:
        txt.append(f"{r['mol']:12s} {r['basis']:11s} {r['nbf']:4d} {r['quart']:10.3e} {r['scr']:5.1f} "
                   f"{r['comp']:10.3e} {r['tint']:7.2f} {r['tcomp']:7.2f} {r['nsq']:5.0f} {r['gib']:8.3f} "
                   f"{fmt(r['scf']):>7s} {r['nrep']}")
    txt.append("\nTABLE 2  Whole SCF, def2-SVP: wall time (s), 1 and 4 threads")
    txt.append(f"{'molecule':12s} {'mode':7s} {'N':>5s} {'1 thr':>8s} {'4 thr':>8s} {'speedup':>7s} "
               f"{'cyc':>4s}  E (Eh)")
    for r in t2:
        sp = r[1] / r[4] if (1 in r and 4 in r) else None
        txt.append(f"{r['mol']:12s} {r['mode']:7s} {r['nbf']:5d} {fmt(r.get(1)):>8s} {fmt(r.get(4)):>8s} "
                   f"{fmt(sp, 1):>7s} {r['cyc']:4d}  {r['e']:.10f}")
    txt.append("\nTABLE 3  Direct Fock-build anatomy (BENCHMARK, converged density), 4 threads")
    txt.append("R0 production, R1 Schwarz-only, R2 no quartet screening: full-D build time (s).")
    txt.append("Per density: R0b time, quartets rejected by the density bound (%), shares of R0b for")
    txt.append("integral kernels, digestion, floor (loops/screening/dispatch), gap (non-additivity).")
    for r in t3:
        txt.append(f"{r['mol']} {r['basis']}  N={r['nbf']}  threads={r['thr']}  rebuilds/variant={r['nreb']}  "
                   f"R0 {r['r0']:.2f}  R1 {r['r1']:.2f}  R2 {r['r2']:.2f} s")
        for d in r["dens"]:
            txt.append(f"   {d['label']:>10s}  R0b {d['r0b']:8.2f} s  rej {d['rej']:5.1f}%  int {d['intp']:4.0f}%  "
                       f"dig {d['dig']:4.0f}%  floor {d['floor']:5.1f}%  gap {d['gap']:5.1f}%  "
                       f"ns/q int {d['nsint']:4.0f} dig {d['nsdig']:4.0f}")
    txt.append("\nTABLE 4  DF-RHF breakdown (s), def2-SVP / def2-universal-jkfit, fastest run, 1 thr / 4 thr")
    txt.append(f"{'molecule':12s} {'naux':>5s} {'B GiB':>6s} | {'metric':>11s} | {'3-index':>13s} | "
               f"{'B=TL^-T':>11s} | {'J':>11s} | {'K':>13s} | {'SCF':>13s} | {'total':>13s}")
    for r in t4:
        a, b = r[1], r[4]
        txt.append(f"{r['mol']:12s} {a['naux']:5d} {a['gib']:6.2f} | {a['metric']:5.2f}/{b['metric']:5.2f} | "
                   f"{a['three']:6.2f}/{b['three']:6.2f} | {a['bfit']:5.2f}/{b['bfit']:5.2f} | "
                   f"{a['j']:5.2f}/{b['j']:5.2f} | {a['k']:6.2f}/{b['k']:6.2f} | "
                   f"{a['scf']:6.2f}/{b['scf']:6.2f} | {a['wall']:6.2f}/{b['wall']:6.2f}")
    for r in t4:
        for t in (1, 4):
            lo, hi = r["spreadJ%d" % t]
            if hi > 1.5 * lo:
                txt.append(f"  note: {r['mol']} {t} thr: J time varies {lo:.2f}-{hi:.2f} s between repeats")

    # ---- LaTeX
    tex.append("% Generated by tests/bench/make_tables_2026-11-18.py -- do not edit by hand")
    tex.append(r"""\begin{table}
  \centering
  \caption{In-core two-electron integral generation with LQCC (single
    thread, Apple M3, default thresholds, Table~\ref{tab:thresholds}) for basis
    sets with ($L$ shells, 6-31G(d,p)) and without ($s$ and $p$ shells separate,
    def2-SVP) combined $sp$ shells, which give the same number of basis
    functions $N$ for these molecules. Quartets: all shell quartets of the
    molecule; screened: those removed by the shell-pair and Schwarz tests;
    ns/quartet: time to compute the integrals, without storing them, per
    computed quartet. The store holds all unique integrals
    ($N(N+1)[N(N+1)/2+1]/4$) in double precision. Integrals: time to compute
    and store them, except for cholesterol, whose integrals were computed but
    not stored. SCF: wall time to the converged solution, integrals included.}
  \label{tab:integrals}
  \begin{tabular}{llrrrrrrr}
    \hline
    & & & Quartets & Screened & Integrals & ns/    & Store & SCF \\
    Molecule & Basis & $N$ & ($10^6$) & (\%) & (s) & quartet & (GiB) & (s) \\
    \hline""")
    last = None
    for r in t1:
        mol = r["mol"] if r["mol"] != last else ""
        last = r["mol"]
        q = r["quart"] / 1e6
        qs = f"{q:.2f}" if q < 10 else (f"{q:.1f}" if q < 100 else f"{q:.0f}")
        g = r["gib"]
        gs = f"{g:.2f}" if g < 10 else f"{g:.0f}"
        tex.append(f"    {mol:11s} & {r['basis']:10s} & {r['nbf']:3d} & {qs:>7s} & {r['scr']:4.1f} & "
                   f"{sig(r['tint']):>5s} & {r['nsq']:4.0f} & {gs:>5s} & {sig(r['scf']):>5s} \\\\")
    tex.append(r"""    \hline
  \end{tabular}
\end{table}
""")

    tex.append(r"""\begin{table}
  \centering
  \caption{Wall time (s) of complete RHF/def2-SVP calculations with LQCC on 1
    and 4 threads (Apple M3), from the SAD guess to convergence with the
    default thresholds (Table~\ref{tab:thresholds}). In-core: all integrals
    computed once and stored; direct: incremental Fock builds; DF: density
    fitting with the def2-universal-jkfit auxiliary basis. Cycles: SCF
    iterations. Missing entries: the in-core store (cholesterol, 140~GiB) or
    the fitted integrals (valinomycin) do not fit in the 16~GB of memory;
    valinomycin was run on 4 threads only.\textsuperscript{a}}
  \label{tab:scf}
  \begin{tabular}{lrlrrrr}
    \hline
    Molecule & $N$ & Mode & 1 thr & 4 thr & Speed-up & Cycles \\
    \hline""")
    last = None
    for r in t2:
        mol, nbf = (r["mol"], str(r["nbf"])) if r["mol"] != last else ("", "")
        last = r["mol"]
        sp = f"{r[1] / r[4]:.1f}" if (1 in r and 4 in r) else "---"
        mode = {"incore": "in-core", "direct": "direct", "df": "DF"}[r["mode"]]
        tex.append(f"    {mol:11s} & {nbf:>4s} & {mode:7s} & {sig(r.get(1)):>5s} & {sig(r.get(4)):>5s} & "
                   f"{sp:>4s} & {r['cyc']:2d} \\\\")
    tex.append(r"""    \hline
  \end{tabular}

  \smallskip
  \raggedright\footnotesize
  \textsuperscript{a} For larger molecules the incremental Fock build adds
  numerical noise of order $10^{-8}$~E$_\mathrm{h}$ to the energy, so the
  energy criterion can be met late and SCF convergence becomes somewhat
  erratic. Direct SCF therefore makes one full Fock rebuild when the orbital
  gradient has converged but the energy has not; without it, valinomycin did
  not converge within 50 cycles.
\end{table}
""")

    tex.append(r"""\begin{table}
  \centering
  \caption{Anatomy of a direct Fock build (4 threads, Apple M3), rebuilt
    from the converged density (full $\mathbf{D}$) and from incremental
    densities $\Delta\mathbf{D}$ taken from the SCF at the cycles where
    $\max|\Delta D|$ first falls below $10^{-2}$, $10^{-4}$ and $10^{-6}$.
    Time: one Fock build. Rejected: shell quartets removed by the
    density-weighted Schwarz bound, in \% of the quartets of the shell pairs
    kept by the cut-off $Q_{\mu\nu} Q_\mathrm{max} \ge \tau$. Computed:
    shell quartets computed, in \% of all quartets of shell pairs, including
    those removed by the pair cut-off. The remaining columns
    split the build time: integral kernels, digestion into $\mathbf{F}$, and
    the floor of loops, screening and dispatch with stub kernels and no
    digestion. The three parts need not add up to 100\,\%. Schwarz only and
    none: full-$\mathbf{D}$ build time with the density factor removed from
    the screening, and with no quartet screening at all.}
  \label{tab:anatomy}
  \begin{tabular}{llrlrrrrrr}
    \hline
    & & & & Time & Rejected & Computed & Integrals & Digestion & Floor \\
    Molecule & Basis & $N$ & Density & (s) & (\%) & (\%) & (\%) & (\%) & (\%) \\
    \hline""")
    for r in t3:
        for j, d in enumerate(r["dens"]):
            if d["label"] == "full D":
                lab = "full $\\mathbf{D}$"
            else:   # label "dD<1.E-04"
                expo = int(round(math.log10(float(d["label"][3:]))))
                lab = "$\\Delta\\mathbf{D}<10^{%d}$" % expo
            mol, bas, nbf = (r["mol"], r["basis"], str(r["nbf"])) if j == 0 else ("", "", "")
            tex.append(f"    {mol:11s} & {bas:11s} & {nbf:>4s} & {lab:28s} & {sig(d['r0b']):>5s} & "
                       f"{d['rej']:4.1f} & {pct(d['compall']):>4s} & {d['intp']:4.1f} & {d['dig']:4.1f} & {d['floor']:4.1f} \\\\")
        tex.append(f"    {'':11s} & {'':11s} & {'':>4s} & {'Schwarz only / none':28s} & "
                   f"\\multicolumn{{6}}{{l}}{{{sig(r['r1'])} / {sig(r['r2'])}}} \\\\")
        if r is not t3[-1]:
            tex[-1] += "[3pt]"      # a little space between the systems
    tex.append(r"""    \hline
  \end{tabular}
\end{table}
""")

    tex.append(r"""\begin{table}
  \centering
  \caption{Time (s) of the steps of DF-RHF/def2-SVP with the
    def2-universal-jkfit auxiliary basis ($N_\mathrm{aux}$ functions), on 1 / 4
    threads (Apple M3). B: fitted three-index integrals
    $B_{\mu\nu}^{Q}$, stored in double precision. Metric: $(P|Q)$ and its
    Cholesky factor $\mathbf{L}$; three-index: $(\mu\nu|P)$; fit:
    $\mathbf{B}=\mathbf{T}\mathbf{L}^{-\mathrm{T}}$; J and K: summed over all
    SCF cycles. Total: wall time of the whole calculation (as in
    Table~\ref{tab:scf}); for jobs under a minute, the fastest of three runs.}
  \label{tab:df}
  \begin{tabular}{lrrcccccc}
    \hline
    Molecule & $N_\mathrm{aux}$ & B (GiB) & Metric & Three-index & Fit & J & K & Total \\
    \hline""")
    for r in t4:
        a, b = r[1], r[4]
        tex.append(f"    {r['mol']:11s} & {a['naux']:4d} & {a['gib']:.2f} & "
                   f"{a['metric']:.2f} / {b['metric']:.2f} & {sig(a['three'])} / {sig(b['three'])} & "
                   f"{sig(a['bfit'])} / {sig(b['bfit'])} & {sig(a['j'])} / {sig(b['j'])} & "
                   f"{sig(a['k'])} / {sig(b['k'])} & {sig(a['wall'])} / {sig(b['wall'])} \\\\")
    tex.append(r"""    \hline
  \end{tabular}
\end{table}""")

    open(os.path.join(HERE, "SUMMARY_2026-11-18.txt"), "w").write("\n".join(txt) + "\n")
    open(os.path.join(HERE, "tables_2026-11-18.tex"), "w").write("\n".join(tex) + "\n")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
