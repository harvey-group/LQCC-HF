#!/usr/bin/env python3
"""
summarize_bench.py  --  condense BENCHMARK outputs into one comparison table
===========================================================================

USAGE:  python3 tests/bench/summarize_bench.py out1 [out2 ...]

For each lqcc output written with BENCHMARK Y it reads table A (full
density), table B (quartet counts) and table C (incremental densities dD),
and prints, per density (full D and each dD tier), using minimum times:

  rej%    quartets rejected by the density bound, % of all quartets
  int%    integral kernels          (R0b - R3) / R0b
  dig%    digestion into F          (R0b - R4) / R0b
  floor%  loops, screening, dispatch and the stub    R5 / R0b
  out%    everything except the integral kernels     R3 / R0b
  gap%    (R3 + R4 - R0b - R5) / R0b: zero if the three parts add up;
          negative when they slow each other down (shared cache/memory)
  ns/q    per computed quartet: integrals (R4-R5), digestion (R3-R5);
          per visited quartet: floor (R5)
  prim/q  average primitive quartets nzz(ab)*nzz(cd) per computed quartet
          ("-" for outputs made before this counter existed)
"""
import re
import sys


def parse(path):
    text = open(path).read()
    nbf = int(re.search(r"Contracted BFs:\s+(\d+)", text).group(1))
    threads = int(re.search(r"OpenMP threads for the Fock build:\s+(\d+)", text).group(1))
    full = {}
    for m in re.finditer(r"^ (R\d\w?)\s+.*?\s(\d+\.\d{3})\s+(\d+\.\d{3})", text, re.M):
        full.setdefault(m.group(1), float(m.group(2)))
    tiers = {}
    for line in text.split("Fock builds from incremental densities")[1].split("\n"):
        m = re.match(r"^ (R\d\w?)\s+.*?((?:\s+\d+\.\d{3})+)\s*$", line)
        if m:
            tiers[m.group(1)] = [float(x) for x in m.group(2).split()]
    total = int(re.search(r"all visited without screening\):\s+(\d+)", text).group(1))
    counts = []
    for line in text.split("Shell-quartet counts")[1].split("\n"):
        m = re.match(r"^\s+(full D, R0 \(Schwarz x density\)|dD < (\S+) \(cycle\s+\d+\), R0)"
                     r"\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)(?:\s+(\d+\.\d))?\s*$", line)
        if m:
            label = "full D" if m.group(2) is None else "dD<" + m.group(2)
            prim = float(m.group(8)) if m.group(8) else None
            counts.append((label, int(m.group(4)), int(m.group(5)), prim))   # rejected, computed
    if len(counts) != len(tiers["R0b"]):
        raise SystemExit(f"{path}: {len(counts)} count rows but {len(tiers['R0b'])} timing columns")
    return nbf, threads, full, tiers, total, counts


def main():
    print(f"{'output':34s}{'nbf':>5s}{'thr':>4s} {'density':>9s}{'R0b (s)':>9s}{'rej%':>6s}"
          f"{'int%':>6s}{'dig%':>6s}{'floor%':>7s}{'out%':>6s}{'gap%':>6s}   ns/q: int  dig visit  prim/q")
    for path in sys.argv[1:]:
        nbf, threads, full, tiers, total, counts = parse(path)
        name = path.rsplit("/", 1)[-1].replace("_bench.out", "")
        for j, (label, rej, comp, prim) in enumerate(counts):
            r0b, r3, r4, r5 = (tiers[v][j] for v in ("R0b", "R3", "R4", "R5"))
            print(f"{name if j == 0 else '':34s}{nbf if j == 0 else '':>5}{threads if j == 0 else '':>4} "
                  f"{label:>9s}{r0b:9.3f}{100*rej/total:6.1f}"
                  f"{100*(r0b-r3)/r0b:6.0f}{100*(r0b-r4)/r0b:6.0f}{100*r5/r0b:7.1f}{100*r3/r0b:6.0f}"
                  f"{100*((r3+r4)-(r0b+r5))/r0b:6.1f}   {1e9*(r4-r5)/comp:9.0f}{1e9*(r3-r5)/comp:5.0f}"
                  f"{1e9*r5/total:6.0f}  " + (f"{prim:6.1f}" if prim is not None else "     -"))


if __name__ == "__main__":
    main()
