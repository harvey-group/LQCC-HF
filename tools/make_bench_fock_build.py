#!/usr/bin/env python3
"""
make_bench_fock_build.py  --  generate fock_build_non_diag_bench.f90
=====================================================================

The benchmark variants R0b, R3 (and later R4, R5) need a Fock build in which
the integral kernels can be replaced by a cheap stub and the step that adds
each integral block into F ("digestion") can be skipped. Putting run-time
switches into the production routine would put them in its hot loop, so a
separate copy is used instead. To keep that copy from drifting away from the
production code it is GENERATED from fock_build_non_diag.f90 by this script,
and the regression harness checks that the committed copy is up to date.

The transformation is purely mechanical. Every one of the 55 blocks has the
form
      call i2e_<cls>(off_<ab>+ii,off_<cd>+jj,e<cls>)
      if (maxval(abs(e<cls>)) .lt. intthresh) cycle      [block cutoff]
      ... digestion of e<cls> into floc ...
and becomes
      if (bench_stub) then
         call stub_block(off_<ab>+ii,off_<cd>+jj,e<cls>,n1,n2,n3,n4)
      else
         call i2e_<cls>(off_<ab>+ii,off_<cd>+jj,e<cls>)
      end if
      if (maxval(abs(e<cls>)) .lt. intthresh) cycle
      if (bench_skip_digest) then
         bench_sum = bench_sum + sum(e<cls>)
         cycle
      end if
      ... digestion unchanged ...
where n1..n4 are the numbers of functions of the four shells (s=1, p=3,
d=5, l=4), in the order of the class name. (ss|ss) returns a scalar, so it
uses the function stub_ssss instead, and adds essss itself to bench_sum.
Apart from that the routine is renamed, uses module stub_integrals, adds
bench_sum to the OpenMP reduction, and adds it to bench_checksum at the end
(so skipped work cannot be optimised away).

QUARTET COUNTERS. Each block is preceded by the same screening test,
      if (Q_ab * Q_cd * maxdmval .lt. thr) then
         if (Q_ab * Q_cd .lt. thr) then
             exit                 <- cnt_exit: Schwarz test ends the ket loop
         else
             cycle                <- cnt_rej : skipped because of the density
         end if
      end if
      call i2e_<cls>(...)         <- cnt_comp: block computed
      if (... .lt. intthresh) cycle   <- cnt_cut : computed but all elements
                                                   below intthresh, not digested
and one counter increment is inserted at each of these four points. So per
Fock build: quartets visited = exit + rej + comp, digested = comp - cut.
At the computed point a fifth counter, cnt_prim, adds nzz(ab) * nzz(cd), the
product of the numbers of significant primitive pairs of the two shell
pairs: cnt_prim / cnt_comp is the average number of primitive quartets per
computed shell quartet, a measure of the integral work per quartet.
The counters are reduced over threads and added to bench_counts (module
stub_integrals) at the end.

R_PQ HISTOGRAM (DUMPRPQ Y, module rpq_hist). A third switch, bench_rpq, adds
three hooks, each a call into module rpq_hist on per-thread arrays that are
added into the module totals at the end of the parallel region:
      before the density "cycle"          rpq_rejected  (quartet skipped)
      after the kernel, before the cutoff rpq_quartet   (Q_ab Q_cd, the bound,
                                                         max|(ab|cd)|)
      after every fold_integral_into_fock rpq_integral  (E_J, E_K of the integral)

The script stops with an error, writing nothing, unless it finds exactly 55
kernel calls, each preceded by the screening test above and followed by its
block cutoff, and every e<cls> array is declared with the shape the class
name implies.

USAGE:   python3 tools/make_bench_fock_build.py           (writes the file)
         python3 tools/make_bench_fock_build.py --check   (exit 1 if stale)
"""
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "fock_build_non_diag.f90")
DST = os.path.join(ROOT, "fock_build_non_diag_bench.f90")

NFUNC = {"s": 1, "p": 3, "d": 5, "l": 4}

HEADER = """\
! ==========================================================================
! GENERATED FILE -- DO NOT EDIT.
! Made from fock_build_non_diag.f90 by tools/make_bench_fock_build.py;
! regenerate after any change to fock_build_non_diag.f90:
!     python3 tools/make_bench_fock_build.py
! (tests/run_regression.py fails if this file is out of date).
!
! Benchmark copy of the direct Fock build. Identical to the production
! routine except for three run-time switches, all in molprops:
!   bench_stub        : replace every i2e_* kernel by the stub (module stub_integrals)
!   bench_skip_digest : compute each block but do not add it into F; its sum
!                       goes into bench_checksum instead
!   bench_rpq         : also bin every quartet and integral by R_PQ (module
!                       rpq_hist, DUMPRPQ Y); F is unchanged
! With all switches off it computes exactly the same F as the production
! routine (benchmark variant R0b checks this). It also counts shell
! quartets (cnt_exit, cnt_rej, cnt_comp, cnt_cut, cnt_prim -> bench_counts), see
! tools/make_bench_fock_build.py for where each is counted.
! ==========================================================================
"""


class GenerationError(Exception):
    pass


def expect(cond, msg):
    if not cond:
        raise GenerationError(msg)


def replace_once(lines, pattern, repl, what):
    """Apply re.sub(pattern, repl) to the single line that matches."""
    hits = [i for i, l in enumerate(lines) if re.search(pattern, l, re.I)]
    expect(len(hits) == 1, f"expected exactly one line for {what}, found {len(hits)}")
    i = hits[0]
    lines[i] = re.sub(pattern, repl, lines[i], flags=re.I)
    return i


def declared_shapes(lines):
    """Map e<cls> -> declared shape string ('' for a scalar)."""
    shapes = {}
    for l in lines:
        if not l.strip().lower().startswith("real"):
            continue
        for m in re.finditer(r"\b(e[spdl]{4})(\(([\d,]+)\))?", l):
            shapes[m.group(1)] = m.group(3) or ""
    return shapes


def generate(src_text):
    lines = src_text.split("\n")
    shapes = declared_shapes(lines)

    # 1. Rename the routine and add the stub module.
    replace_once(lines, r"^subroutine fock_build_non_diag\(",
                 "subroutine fock_build_non_diag_bench(", "subroutine statement")
    replace_once(lines, r"^end subroutine fock_build_non_diag\s*$",
                 "end subroutine fock_build_non_diag_bench", "end subroutine statement")
    replace_once(lines, r"^(use constants;.*)$", r"\1 ; use stub_integrals ; use rpq_hist", "first use line")

    # 2. Local accumulator for skipped blocks, zeroed before the parallel region.
    i = replace_once(lines, r"^(real\(dp\), allocatable :: floc\(:,:\))\s*$",
                     r"\1", "floc declaration")
    lines.insert(i + 1, "real(dp) :: bench_sum              ! sum of skipped blocks (bench_skip_digest)")
    lines.insert(i + 2, "integer(ik8) :: cnt_exit, cnt_rej, cnt_comp, cnt_cut, cnt_prim   ! quartet counters")
    lines.insert(i + 3, "integer(ik8), allocatable :: rpq_h(:,:,:,:), rpq_n(:,:)   ! bench_rpq: per-thread")
    lines.insert(i + 4, "real(dp), allocatable :: rpq_e(:,:,:)                    !   R_PQ histograms")
    i = [k for k, l in enumerate(lines) if l.startswith("!$OMP PARALLEL")]
    expect(len(i) == 1, "expected exactly one !$OMP PARALLEL")
    lines.insert(i[0], "bench_sum = 0._dp")
    lines.insert(i[0] + 1, "cnt_exit = 0 ;  cnt_rej = 0 ;  cnt_comp = 0 ;  cnt_cut = 0 ;  cnt_prim = 0")

    # 3. Share the two switches, reduce bench_sum and the counters. The
    #    shared(...) list of the PARALLEL directive ends with "off_ll)" on its
    #    last continuation line.
    replace_once(lines, r"^(!\$OMP\s+.*off_ll)\)\s*$",
                 r"\1, &\n!$OMP      bench_stub, bench_skip_digest, bench_rpq) &\n"
                 r"!$OMP      reduction(+:bench_sum,cnt_exit,cnt_rej,cnt_comp,cnt_cut,cnt_prim)",
                 "end of the shared(...) list")
    i = replace_once(lines, r"^floc = 0\._dp\s*$", "floc = 0._dp", "floc = 0 in the parallel region")
    lines.insert(i + 1, "if (bench_rpq) call rpq_alloc_local(rpq_h, rpq_n, rpq_e)")
    i = replace_once(lines, r"^f = f \+ \.5_dp \* \(floc \+ transpose\(floc\)\)",
                     r"\g<0>", "the F update in the CRITICAL section")
    lines.insert(i + 1, "if (bench_rpq) call rpq_add_local(rpq_h, rpq_n, rpq_e)   ! also frees them")
    i = replace_once(lines, r"^!\$OMP END PARALLEL\s*$", "!$OMP END PARALLEL", "END PARALLEL")
    lines.insert(i + 1, "bench_checksum = bench_checksum + bench_sum")
    lines.insert(i + 2, "bench_counts = bench_counts + (/ cnt_exit, cnt_rej, cnt_comp, cnt_cut, cnt_prim /)")

    # 4. The 55 kernel sites.
    call_re = re.compile(r"^(\s*)call\s+i2e_([spdl]{4})\((off_([spdl]{2})\+ii),(off_([spdl]{2})\+jj),(e[spdl]{4})\)\s*$", re.I)
    cut_re = re.compile(r"^\s*if\s*\((maxval\()?abs\((e[spdl]{4})\)\)?\s*\.lt\.\s*intthresh\)\s*cycle\s*$", re.I)

    # 4a. Locate the screening test before every kernel call (fixed offsets,
    #     checked) so that counters can be put in front of its exit and cycle.
    exit_lines, rej_lines = set(), set()
    rej_pairs = {}        # rejected-quartet line -> (bra pair, ket pair) of its block
    for k, l in enumerate(lines):
        if not call_re.match(l):
            continue
        expect("maxdmval" in lines[k - 7] and "thr" in lines[k - 7]
               and re.match(r"^\s*if\b", lines[k - 7], re.I)
               and re.match(r"^\s*exit\b", lines[k - 5], re.I)
               and re.match(r"^\s*else\s*$", lines[k - 4], re.I)
               and re.match(r"^\s*cycle\s*$", lines[k - 3], re.I),
               f"screening test not in the expected form before: {l.strip()}")
        exit_lines.add(k - 5)
        rej_lines.add(k - 3)
        mm = call_re.match(l)
        rej_pairs[k - 3] = (mm.group(3), mm.group(5))

    fold_re = re.compile(r"^(\s*)call\s+fold_integral_into_fock\((\w+),(\w+),(\w+),(\w+),p,floc,(.+)\)\s*$", re.I)
    nfold_src = sum(1 for l in lines if re.search(r"\bcall\s+fold_integral_into_fock\b", l, re.I))

    out, nsites, nfold, k = [], 0, 0, 0
    while k < len(lines):
        if k in exit_lines or k in rej_lines:
            ind = lines[k][:len(lines[k]) - len(lines[k].lstrip())]
            cnt = "cnt_exit" if k in exit_lines else "cnt_rej"
            out.append(f"{ind}{cnt} = {cnt} + 1")
            if k in rej_lines:
                ab, cd = rej_pairs[k]
                out.append(f"{ind}if (bench_rpq) call rpq_rejected({ab},{cd},rpq_n)")
            out.append(lines[k])
            k += 1
            continue
        f = fold_re.match(lines[k])
        if f:
            ind, i1, j1, k1, l1, val = f.groups()
            out += [lines[k],
                    f"{ind}if (bench_rpq) call rpq_integral({i1},{j1},{k1},{l1},p,{val},rpq_e)"]
            nfold += 1
            k += 1
            continue
        m = call_re.match(lines[k])
        if not m:
            expect(not re.search(r"\bcall\s+i2e_", lines[k], re.I),
                   f"kernel call not in the expected form: {lines[k].strip()}")
            out.append(lines[k]); k += 1
            continue
        ind, cls, a1, t1, a2, t2, earr = m.groups()
        cls = cls.lower()
        expect(t1.lower() == cls[:2] and t2.lower() == cls[2:] and earr.lower() == "e" + cls,
               f"arguments do not match the class name: {lines[k].strip()}")
        c = cut_re.match(lines[k + 1]) if k + 1 < len(lines) else None
        expect(c and c.group(2).lower() == "e" + cls,
               f"no block cutoff right after: {lines[k].strip()}")
        dims = [NFUNC[ch] for ch in cls]
        want = ",".join(str(n) for ch, n in zip(cls, dims) if ch != "s")
        expect(shapes.get("e" + cls) == want,
               f"e{cls} declared as ({shapes.get('e' + cls)}), class name implies ({want})")
        if cls == "ssss":          # (ss|ss) is a scalar: no array call, no sum()
            stub = f"{earr} = stub_ssss({a1},{a2})"
            blocksum = earr
            blockmax = f"abs({earr})"
        else:
            stub = f"call stub_block({a1},{a2},{earr},{','.join(map(str, dims))})"
            blocksum = f"sum({earr})"
            blockmax = f"maxval(abs({earr}))"
        # block cutoff "if (cond) cycle" becomes "if (cond) then / count / cycle"
        cut_then = re.sub(r"\)\s*cycle\s*$", ") then", lines[k + 1], flags=re.I)
        out += [f"{ind}cnt_comp = cnt_comp + 1",
                f"{ind}cnt_prim = cnt_prim + int(shprs({a1})%nzz, ik8) * int(shprs({a2})%nzz, ik8)",
                f"{ind}if (bench_stub) then",
                f"{ind}   {stub}",
                f"{ind}else",
                f"{ind}   call i2e_{cls}({a1},{a2},{earr})",
                f"{ind}end if",
                f"{ind}if (bench_rpq) call rpq_quartet({a1},{a2},maxdmval,{blockmax},rpq_h)",
                cut_then,
                f"{ind}   cnt_cut = cnt_cut + 1",
                f"{ind}   cycle",
                f"{ind}end if",
                f"{ind}if (bench_skip_digest) then",
                f"{ind}   bench_sum = bench_sum + {blocksum}",
                f"{ind}   cycle",
                f"{ind}end if"]
        nsites += 1
        k += 2
    expect(nsites == 55, f"expected 55 kernel sites, found {nsites}")
    expect(len(exit_lines) == 55 and len(rej_lines) == 55,
           "expected 55 screening exits and 55 density skips")
    expect(nfold == nfold_src and nfold > 0,
           f"found {nfold} digestion calls in the expected form, {nfold_src} in all")
    return HEADER + "\n".join(out)


def main():
    check = "--check" in sys.argv[1:]
    try:
        with open(SRC) as fh:
            new = generate(fh.read())
    except GenerationError as e:
        print(f"make_bench_fock_build.py: {e}")
        return 2
    if check:
        old = open(DST).read() if os.path.exists(DST) else None
        if old != new:
            print("fock_build_non_diag_bench.f90 is OUT OF DATE: "
                  "run python3 tools/make_bench_fock_build.py")
            return 1
        print("fock_build_non_diag_bench.f90 is up to date")
        return 0
    with open(DST, "w") as fh:
        fh.write(new)
    print(f"wrote {DST} (55 kernel sites)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
