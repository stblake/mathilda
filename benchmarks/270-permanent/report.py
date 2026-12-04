#!/usr/bin/env python3.11
"""report.py -- renders REPORT.md for benchmark 270 (the matrix permanent) from
results/<label>/*.tsv.

    python3.11 benchmarks/270-permanent/report.py --label base

Every column is checked against Mathilda's Automatic answer (column `mathilda`;
`mathilda-1t` when that one did not finish): exactly for integers, rationals,
residues and symbolic fingerprints, to a relative 1e-10 for machine numbers and
1e-35 for the MPFR family.  A closed form in the corpus (`expect`) checks
Mathilda itself.  A float-only column (numpy, thewalrus) on an exact integer
input is held to 1e-10 too, and a miss there is reported as INEXACT (the float
answer to an exact question), not as a wrong answer.
"""
import argparse
import json
import math
import os
from collections import defaultdict

import mpmath

HERE = os.path.dirname(os.path.abspath(__file__))
mpmath.mp.dps = 130

FAMILY_TITLES = {
    "int": "1. Dense random integers in [-9, 9]",
    "bin01": "2. Dense 0/1 matrices (p = 1/2)",
    "real": "3. Machine reals in [0, 1)",
    "cplx": "4. Machine complex (re, im in [-1, 1))",
    "mod": "5. Modular (p = 47, p = 2^31 - 1)",
    "mp": "6. 40- and 100-digit reals (N[HilbertMatrix[n], d], N[random rationals, d])",
    "rat": "7. Exact rationals (HilbertMatrix[n])",
    "sym": "8. Symbolic (generic a_ij; permanental polynomial x I - A(G))",
    "sparse": "9. Sparse / banded integers",
    "struct": "10. Structured: J - I (derangements) and J (n!)",
}
FAMILIES = list(FAMILY_TITLES)
COMPETITORS = ["pari", "fricas", "axiom", "maxima", "sympy", "numpy", "thewalrus"]
MCOLS = ["mathilda", "mathilda-1t", "mathilda:Glynn", "mathilda:Ryser", "mathilda:MixedCoefficient",
         "mathilda:MemoizedExpansion", "mathilda:SparseArray"]
SHORT = {"mathilda": "M", "mathilda-1t": "M-1t", "mathilda:Glynn": "Glynn", "mathilda:Ryser": "Ryser",
         "mathilda:MixedCoefficient": "Mixed", "mathilda:MemoizedExpansion": "Memo",
         "mathilda:SparseArray": "Sparse", "pari": "PARI", "fricas": "FriCAS", "axiom": "AXIOM",
         "maxima": "Maxima", "sympy": "sympy", "numpy": "numpy", "thewalrus": "walrus"}
FLOAT_ONLY = {"numpy", "thewalrus"}
INVOCATION = {
    "mathilda": '`Permanent[m]` (Automatic); `Method -> "..."`; `Modulus -> p`; `./Mathilda -file script.m`, '
                "timed with `AbsoluteTiming` (and `Timing` for CPU)",
    "pari": "`matpermanent(M)`; `M = Mod(1, p) * [..]` for the modular family; `\\p 15` for machine "
            "numbers (PARI's smallest t_REAL, a 64-bit mantissa), `\\p d` for d digits; `gp -q`, "
            "timed with `getabstime()`",
    "fricas": "`m : SquareMatrix(n, R) := matrix [[..]]; permanent(m)` with R = Integer, Fraction(Integer), "
              "DoubleFloat, Complex(DoubleFloat), Float (`digits(d)`), PrimeField(p), Polynomial(Integer); "
              "script piped to `fricas -nosman`, timed with `GET_-INTERNAL_-REAL_-TIME()$Lisp`",
    "axiom": "the same SPAD script as FriCAS (plus `)set quit unprotected`) piped to `AXIOMsys -noclef`; "
             "GCL's clock ticks at 10 ms, so small cases are timed as a mean over repeats",
    "maxima": "`permanent(M)`; `keepfloat:true` for machine numbers; `bftorat:true` and `bfloat(...)` for "
              "d-digit inputs (the bigfloats are made exact rationals, the answer rounded back); "
              "`modulus:p$ permanent(rat(M))` for Z/p; `maxima --very-quiet --batch-string=batchload(..)`, "
              "timed with `elapsed_real_time()`",
    "sympy": "`Matrix(M).per()` (Integer, Rational, Float(prec), Float + I*Float, Symbol); no modular "
             "permanent (ABSENT)",
    "numpy": "this benchmark's own Glynn formula with a Gray code over the high sign bits and one "
             "(2^12 x 12) +-1 matmul per step (float64 / complex128); single BLAS thread",
    "thewalrus": "`thewalrus.perm(A)` (default method `bbfg`, numba), installed into `.venv/`; float64 / "
                 "complex128; NUMBA_NUM_THREADS=1",
}
ALGORITHMS = {
    "pari": "Ryser's inclusion-exclusion formula over the 2^n column subsets in Gray-code order "
            "(generic GEN arithmetic: one code path for t_INT, t_REAL, t_COMPLEX, t_INTMOD, t_POL)",
    "fricas": "Ryser with a Gray code in Nijenhuis-Wilf's form, which halves the work when 2 is "
              "invertible (perman.spad, `permanent2`); plain Ryser (`permanent3`) for n < 7 or "
              "characteristic 2; generic domain arithmetic",
    "axiom": "the same perman.spad as FriCAS (2014 build on GCL)",
    "maxima": "Gentleman-Johnson tree minors (newdet.lisp): Laplace expansion memoised on the column "
              "set, O(n 2^n), in canonical rational form (CRE); zero entries prune",
    "sympy": "naive Ryser: materialises every column subset (itertools.combinations), sums with "
             "sympy objects, then `.simplify()` the result",
    "numpy": "Glynn with Gray code, vectorised over blocks of 4096 sign vectors (O(n^2 2^(n-1)) flops "
             "as matmuls)",
    "thewalrus": "Balasubramanian-Bax-Franklin-Glynn formula with Gray code, numba-compiled "
                 "(O(n 2^(n-1)))",
}


# Hand-written reading of the `base` run (Mathilda v0.6988); regenerate the tables
# freely, but revise this text when the numbers it quotes move.
ANALYSIS_BASE = """## Analysis (run `base`, Mathilda v0.6988)

**Where Mathilda wins, and why.** On every numeric family Mathilda (M) is the fastest system at every
size that takes more than a few hundred microseconds, and the margin grows with n. Against PARI, the
strongest generic competitor (Ryser over its generic GEN arithmetic): 12x on dense integers (n = 24),
25x on 0/1 (n = 26), 230-360x modulo p (n = 24: PARI walks t_INTMOD objects, Mathilda runs Glynn in
word-size Z/p), 20-34x at 40 and 100 digits, 6.7x on HilbertMatrix (Mathilda's multi-modular CRT
against PARI's rational arithmetic). On machine reals at n = 28 it is 31x the vectorised numpy Glynn and
23x thewalrus with 6 threads, and 4.4x / 3.3x per core (M-1t). FriCAS, AXIOM (Nijenhuis-Wilf Ryser in
generic domain arithmetic), Maxima and sympy are 1-4 orders of magnitude behind. On sparse and banded
input only Mathilda gets past n = 20-30 (tridiagonal n = 300 in 63 ms): every competitor except Maxima
is a 2^n subset walk, and Maxima's tree-minor expansion, which could exploit zeros, allocates 2^n-sized
tables (SBCL heap exhausted at n = 30) and refuses n > 50 ("newdet: matrix must be 50 by 50 or smaller").

**Where Mathilda loses.**
1. *Symbolic entries* -- the one real loss. Maxima is 48x faster on the generic 8x8 matrix (17 ms vs
   841 ms) and 9x on the permanental polynomial at n = 16; PARI is 3.8x faster there (t_POL in x).
   Maxima runs the same O(n 2^n) memoised expansion as Mathilda's MemoizedExpansion, but in its CRE
   polynomial arithmetic; Mathilda's symbolic ring is Expr arithmetic through the evaluator plus
   expansion. The explicit Methods all cost the same as Automatic, so the gap is the ring, not the
   algorithm: a polynomial ring (FLINT fmpz_mpoly for the generic matrix, fmpz_poly for x I - A) for
   entries that are polynomials with integer/rational coefficients is the fix.
2. *Machine complex*: thewalrus (numba, native complex128) is 1.03-1.18x faster than M at n <= 16
   and 1.1-1.7x faster per core at every n (n = 24: 1.39 s vs M-1t 1.87 s). Mathilda's complex kernel
   costs ~10x its own real kernel at equal n (M-1t, n = 24: 1.87 s vs 0.19 s) where ~4x is the
   arithmetic ratio; the double re/im ring is the place to look (fused complex multiply in the
   running product, SIMD over the n column sums as the real kernel does).
3. *Tiny inputs* (hilbert-006, generic-003: 20-35 us): fixed call overhead, irrelevant in practice.

**Where Automatic picks the wrong method (Mathilda's own cascade).**
- pentadiag-030: Automatic takes 52.9 s (Glynn, 2^29 steps) where MemoizedExpansion takes 5.7 ms --
  9000x; pentadiag-020 12.7x. A bandwidth-2 matrix has O(n 2^4) reachable column sets, so the
  sparse-cost estimate is overestimating them here (Automatic recovers at n = 50..200).
- pentadiag-300: Automatic and MemoizedExpansion run out of memory (3 GB) while MixedCoefficient
  finishes in 27.9 s: the layered DP keeps one layer of column sets, the memo keeps them all, so the
  sparse path should prefer MixedCoefficient once the estimated table outgrows memory.
- rand3-050 (3 random entries per row): every method runs out of time or memory; no competitor does
  better.
- 40/100-digit, n = 14: Ryser is 2.3-2.6x faster than Automatic (Glynn). Isolated to one size.

**Accuracy.** The machine Glynn kernel (Automatic) loses accuracy faster than a blocked Glynn: relative
error 3.3e-11 at n = 24 and 1.1e-10 at n = 26 on [0, 1) entries, against 4e-13 / 1.8e-13 for the numpy
column, which rebuilds the n column sums from scratch every 4096 sign vectors (one matmul) so rounding
does not accumulate along the 2^(n-1)-step Gray walk. Mathilda re-seeds only at its 64 block starts;
re-seeding every ~2^12 steps costs n^2 / 4096 per step and should close most of the gap. That is the
cause of the one disagreement where Mathilda is the less accurate side (real-026 vs numpy).
`Method -> "Ryser"` on doubles is far worse (2e-5 at n = 24, 1.7e-4 at n = 28) and returns that
without a warning; PARI's 64-bit Ryser is 1.2e-8 at n = 24. MixedCoefficient and MemoizedExpansion
(no subtraction) are accurate to ~1e-17 but 1000x slower. At 40 and 100 digits Mathilda carries ~5
guard digits (error 1e-46 at 40 digits), PARI is at the precision, and FriCAS's `digits(40)` Float
loses digits as n grows: the mp40hilb-020 disagreement is FriCAS's.

**Threads.** M against M-1t: 4-11x on 6 threads for n >= 20 in the dense families; the memoised
(sparse) path and the symbolic ring gain at most 1.4x. The pre-threading build (v0.6987, `results/v06987-serial/`) took 19.8 s
for int-024 that v0.6988 does in 0.96 s (4.6 s on one thread), so most of the exact-integer gain is the
v0.6988 kernel itself, not the threads.
"""


def load_corpus():
    return {c["id"]: c for c in map(json.loads, open(os.path.join(HERE, "corpus.jsonl")))}


def load(label):
    d = os.path.join(HERE, "results", label)
    R = defaultdict(dict)   # R[id][column] = dict(st, t, cpu, v)
    for fn in sorted(os.listdir(d)):
        if not fn.endswith(".tsv"):
            continue
        for line in open(os.path.join(d, fn)):
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            t = None if p[3] == "-" else max(float(p[3]), 1e-7)   # a clock tick below resolution
            cpu = None if p[4] == "-" else float(p[4])
            R[p[0]][p[1]] = dict(st=p[2], t=t, cpu=cpu, v=p[5])
    meta = {}
    mp_ = os.path.join(d, "meta.json")
    if os.path.exists(mp_):
        meta = json.load(open(mp_))
    return R, meta


def numval(v):
    a, b = v.split("|")
    return mpmath.mpc(mpmath.mpf(a), mpmath.mpf(b))


def agree(c, a, b, tol_float=False):
    """(ok, rel_err) for two normalised answers of case c."""
    kind = c["kind"]
    if kind in ("real", "cplx", "mp") or tol_float or "|" in a or "|" in b:
        tol = mpmath.mpf("1e-35") if kind == "mp" else mpmath.mpf("1e-10")
        x = numval(a) if "|" in a else mpmath.mpc(mpmath.mpf(a))
        y = numval(b) if "|" in b else mpmath.mpc(mpmath.mpf(b))
        den = max(abs(x), abs(y))
        if den == 0:
            return True, 0.0
        rel = abs(x - y) / den
        return rel <= tol, float(rel)
    return a == b, None


def oracle_err(r, v):
    """Relative error of a machine answer against the 40-digit oracle column, or None."""
    o = r.get("oracle")
    if not o or o["st"] != "OK" or "|" not in v:
        return None
    x, y = numval(v), numval(o["v"])
    return float(abs(x - y) / abs(y)) if y != 0 else None


def fe(e):
    return "-" if e is None else f"{e:.1e}"


def verdict(eo, em):
    if eo is None or em is None:
        return "no oracle"
    if em < eo:
        return "**competitor** less accurate"
    return "**Mathilda** less accurate"


def ref_of(r):
    for col in ("mathilda", "mathilda-1t"):
        x = r.get(col)
        if x and x["st"] == "OK":
            return col, x
    return None, None


def ft(x):
    if x is None:
        return "-"
    t = x["t"]
    if x["st"] == "OK":
        if t < 1e-3:
            return f"{t * 1e6:.0f}µs"
        if t < 1:
            return f"{t * 1e3:.1f}ms"
        return f"{t:.2f}s"
    return {"TIMEOUT": "TO", "SKIP": "(TO)", "MEMOUT": "MEM", "ABSENT": "n/a", "N/A": "", "ERROR": "ERR"}.get(
        x["st"], x["st"])


def fratio(t, m):
    if t is None or m is None or m <= 0:
        return ""
    r = t / m
    return f" ×{r:.3g}" if r < 100 else f" ×{r:.0f}"


def short_v(v, k=60):
    return v if len(v) <= k else v[:k] + "…"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", default="base")
    args = ap.parse_args()
    C = load_corpus()
    R, meta = load(args.label)
    out = []
    w = out.append

    # ---------------------------------------------------------------- correctness
    wrong, inexact, mself, mexpect, unchecked = [], [], [], [], []
    for cid, c in C.items():
        r = R.get(cid, {})
        rcol, ref = ref_of(r)
        if ref and "expect" in c and ref["v"] != c["expect"]:
            mexpect.append((cid, ref["v"], c["expect"]))
        for col, x in r.items():
            if x["st"] != "OK" or col == rcol or col == "oracle":
                continue
            if ref is None:
                unchecked.append((cid, col))
                continue
            ok, rel = agree(c, x["v"], ref["v"], tol_float=col in FLOAT_ONLY)
            if ok:
                continue
            item = (cid, col, x["v"], ref["v"], rel, oracle_err(r, x["v"]), oracle_err(r, ref["v"]))
            if col in FLOAT_ONLY and c["kind"] == "int":
                inexact.append(item)
            elif col.startswith("mathilda"):
                mself.append(item)
            else:
                wrong.append(item)
        # cases where Mathilda did not answer but others did: check them against each other
        if ref is None and "expect" in c:
            for col, x in r.items():
                if x["st"] == "OK" and not agree(c, x["v"], c["expect"], tol_float=col in FLOAT_ONLY)[0]:
                    wrong.append((cid, col, x["v"], c["expect"] + " (closed form)", None, None, None))

    # ---------------------------------------------------------------- timing rows
    rows_by_fam = defaultdict(list)
    losses, losses_1t, cascade, float_wins = [], [], [], []
    for cid, c in C.items():
        rows_by_fam[c["family"]].append(c)
    stats = defaultdict(lambda: dict(win=0, lose=0, ratios=[]))

    w(f"# 270 — the matrix permanent: Mathilda against PARI/GP, FriCAS, AXIOM, Maxima, sympy, numpy, thewalrus\n")
    w(f"Generated by `report.py --label {args.label}` from `results/{args.label}/`. "
      f"Run {meta.get('date', '?')}, wall {meta.get('wall', '?')} s, timeout {meta.get('timeout', '?')} s, "
      f"RSS cap {meta.get('rss_gb', '?')} GB, {meta.get('jobs', '?')} single-threaded jobs in parallel with "
      f"{meta.get('mt_jobs', '?')} multithreaded Mathilda job(s) at MATHILDA_MP_THREADS={meta.get('threads', '?')}. "
      f"Load average at the end: {', '.join(f'{x:.1f}' for x in meta.get('load', [])) or '?'} "
      f"(another session was building in the same tree, so absolute times carry noise; "
      f"ratios within one row are more reliable than across runs).\n")
    if meta.get("note"):
        w(f"Run notes: {meta['note']}.\n")

    w("## Systems\n")
    w("| column | version | invocation |")
    w("|---|---|---|")
    vers = meta.get("versions", {})
    for col in ["mathilda"] + COMPETITORS:
        w(f"| {col} | {vers.get(col, '?')} | {INVOCATION[col]} |")
    w("")
    w("Mathilda columns: **M** = `Permanent[m]` (Automatic, multithreaded); **M-1t** = the same with "
      "MATHILDA_MP_THREADS=1; **Glynn / Ryser / Mixed / Memo** = the explicit `Method`s (every other size, "
      "multithreaded); **Sparse** = `Permanent[SparseArray[...]]` (sparse family). "
      "Every competitor is single-threaded. Times are the permanent call alone (no start-up, no parsing); "
      "below 50 ms, a mean over ~0.2 s of repeats. "
      "TO = timed out (60 s); (TO) = skipped because a smaller n of the same ladder timed out; "
      "MEM = killed at the RSS cap; ERR = error; n/a = no permanent for that arithmetic in that system. "
      "×r = time / Mathilda's (M) time: ×r > 1 means Mathilda is faster.\n")

    # ---------------------------------------------------------------- headline
    w("## Headline\n")
    if wrong:
        exact_w = [x for x in wrong if C[x[0]]["kind"] not in ("real", "cplx", "mp")]
        m_worse = [x for x in wrong if x[5] is not None and x[6] is not None and x[6] > x[5]]
        c_worse = [x for x in wrong if x[5] is not None and x[6] is not None and x[6] <= x[5]]
        w(f"**{len(wrong)} disagreement(s) with Mathilda** (see Correctness): {len(exact_w)} on an exact "
          f"family; on the floating-point families the oracle finds the competitor less accurate in "
          f"{len(c_worse)} and **Mathilda less accurate in {len(m_worse)}** "
          f"({', '.join(f'{x[0]} vs {x[1]}' for x in m_worse) or '-'}); {len(wrong) - len(exact_w) - len(m_worse) - len(c_worse)} "
          f"have no oracle (it timed out).\n")
    else:
        w("**No competitor disagrees with Mathilda** on any case both answered "
          "(exact cases exactly, machine to 1e-10, MPFR to 1e-35).\n")
    if mexpect:
        w(f"**Mathilda misses a closed form on {len(mexpect)} case(s).**\n")
    if mself:
        w(f"**{len(mself)} Mathilda column(s) disagree with Mathilda's Automatic answer.**\n")

    # per-family best competitor summary
    head_rows = []
    for fam in FAMILIES:
        cs = sorted(rows_by_fam[fam], key=lambda c: (c["sub"], c["n"]))
        for sub in dict.fromkeys(c["sub"] for c in cs):
            sc = [c for c in cs if c["sub"] == sub]
            # largest n Mathilda solved, and the largest n each competitor solved
            def maxn(col):
                ns = [c["n"] for c in sc if R.get(c["id"], {}).get(col, {}).get("st") == "OK"]
                return max(ns) if ns else None
            mn = maxn("mathilda")
            best = None
            def t_at(col, n_):
                cc = [c for c in sc if c["n"] == n_]
                return R[cc[0]["id"]][col]["t"]
            for col in COMPETITORS:
                if col in FLOAT_ONLY and sc[0]["kind"] == "int":
                    continue
                n_ = maxn(col)
                # the largest n reached; ties go to the faster system at that n
                if n_ is not None and (best is None or n_ > best[1]
                                       or (n_ == best[1] and t_at(col, n_) < t_at(best[0], n_))):
                    best = (col, n_)
            # ratio at the largest n both solved
            ratio = ""
            if best:
                common = [c for c in sc if R.get(c["id"], {}).get("mathilda", {}).get("st") == "OK"
                          and R.get(c["id"], {}).get(best[0], {}).get("st") == "OK"]
                if common:
                    cc = max(common, key=lambda c: c["n"])
                    ratio = f"{R[cc['id']][best[0]]['t'] / R[cc['id']]['mathilda']['t']:.3g} (n={cc['n']})"
            mt = None
            if mn is not None:
                cc = [c for c in sc if c["n"] == mn][0]
                mt = R[cc["id"]]["mathilda"]["t"]
            head_rows.append((sub, mn, mt, best, ratio))
    w("| sub-family | Mathilda: largest n in 60 s (its time) | best competitor: largest n | that competitor's "
      "time / Mathilda's, at the largest common n |")
    w("|---|---|---|---|")
    for sub, mn, mt, best, ratio in head_rows:
        w(f"| {sub} | {mn if mn is not None else '-'}"
          f"{f' ({mt:.2f}s)' if mt is not None else ''} | "
          f"{f'{best[0]} {best[1]}' if best else '-'} | {ratio or '-'} |")
    w("")

    # ---------------------------------------------------------------- per family tables
    w("## Timings per family\n")
    for fam in FAMILIES:
        cs = sorted(rows_by_fam[fam], key=lambda c: (c["sub"], c["n"]))
        if not cs:
            continue
        w(f"### {FAMILY_TITLES[fam]}\n")
        cols_present = [col for col in MCOLS + COMPETITORS
                        if any(R.get(c["id"], {}).get(col, {}).get("st") not in (None, "N/A", "ABSENT")
                               for c in cs)]
        absent = [col for col in COMPETITORS if col not in cols_present]
        w("| case | " + " | ".join(SHORT[c] for c in cols_present) + " | fastest |")
        w("|---|" + "---|" * (len(cols_present) + 1))
        for c in cs:
            r = R.get(c["id"], {})
            m = r.get("mathilda")
            mt = m["t"] if m and m["st"] == "OK" else None
            cells = []
            for col in cols_present:
                x = r.get(col)
                cell = ft(x)
                if x and x["st"] == "OK" and col != "mathilda":
                    cell += fratio(x["t"], mt)
                cells.append(cell)
            approx = c["kind"] == "int"          # numpy / thewalrus answer an exact question in floats
            cand = [(x["t"], col) for col, x in r.items()
                    if x["st"] == "OK" and (col == "mathilda" or col in COMPETITORS)
                    and not (approx and col in FLOAT_ONLY)]
            fastest = SHORT[min(cand)[1]] if cand else "-"
            w(f"| {c['id']} | " + " | ".join(cells) + f" | {fastest} |")
            # losses
            comp = [(x["t"], col) for col, x in r.items() if col in COMPETITORS and x["st"] == "OK"
                    and not (approx and col in FLOAT_ONLY)]
            for col in FLOAT_ONLY:
                x = r.get(col)
                if approx and x and x["st"] == "OK" and (mt is None or x["t"] < mt):
                    float_wins.append((c["id"], col, x["t"], mt))
            if comp:
                bt, bc = min(comp)
                if mt is None:
                    losses.append((c["id"], bc, bt, None, m["st"] if m else "missing"))
                elif bt < mt:
                    losses.append((c["id"], bc, bt, mt, "OK"))
                m1 = r.get("mathilda-1t")
                if m1 and m1["st"] == "OK" and bt < m1["t"]:
                    losses_1t.append((c["id"], bc, bt, m1["t"]))
                for t_, col in comp:
                    if mt is not None:
                        stats[col]["ratios"].append(t_ / mt)
                        stats[col]["win" if t_ < mt else "lose"] += 1
            # automatic cascade vs explicit methods
            alts = [(x["t"], col) for col, x in r.items()
                    if col.startswith("mathilda:") and col != "mathilda:SparseArray" and x["st"] == "OK"]
            if mt is None and alts and m is not None and m["st"] in ("TIMEOUT", "MEMOUT", "SKIP"):
                at, acol = min(alts)
                cascade.append((c["id"], acol, at, None))
            if mt is not None:
                if alts:
                    at, acol = min(alts)
                    if at < mt / 1.5 and mt > 1e-3:
                        cascade.append((c["id"], acol, at, mt))
        if absent:
            w(f"\n{', '.join(absent)}: no permanent for this arithmetic (n/a).")
        w("")

    # ---------------------------------------------------------------- losses
    w("## Where Mathilda is not the fastest\n")
    w("Against the multithreaded Automatic column (M). A row whose times are both below 1 ms is dominated "
      "by call overhead (argument conversion, dispatch), not by the algorithm.\n")
    if losses:
        w("| case | fastest competitor | its time | Mathilda (M) | Mathilda / competitor |")
        w("|---|---|---|---|---|")
        for cid, bc, bt, mt, mst in losses:
            if mt is None:
                w(f"| {cid} | {bc} | {bt:.4g}s | {mst} | Mathilda did not finish |")
            else:
                w(f"| {cid} | {bc} | {bt:.4g}s | {mt:.4g}s | ×{mt / bt:.3g} |")
    else:
        w("None: Mathilda (M) is the fastest on every row where any competitor answered.")
    w("")
    w("### Float-only columns on exact integer inputs\n")
    w("numpy and thewalrus answer an integer permanent in float64, so their answer is approximate once it "
      "passes 2^53 (see INEXACT under Correctness). They are kept out of 'fastest' above, but where they are "
      "faster they bound what a machine-word exact kernel could reach:\n")
    if float_wins:
        w("| case | column | float time | Mathilda exact (M) | Mathilda / float |")
        w("|---|---|---|---|---|")
        for cid, col, t_, mt in float_wins:
            w(f"| {cid} | {col} | {t_:.4g}s | {'-' if mt is None else f'{mt:.4g}s'} | "
              f"{'-' if mt is None else f'×{mt / t_:.3g}'} |")
    else:
        w("None.")
    w("")
    w("### Per core: competitor faster than Mathilda single-threaded (M-1t)\n")
    if losses_1t:
        w("| case | competitor | its time | M-1t | M-1t / competitor |")
        w("|---|---|---|---|---|")
        for cid, bc, bt, m1 in losses_1t:
            w(f"| {cid} | {bc} | {bt:.4g}s | {m1:.4g}s | ×{m1 / bt:.3g} |")
    else:
        w("None.")
    w("")
    w("### Competitor summary (rows where both answered)\n")
    w("| competitor | rows | faster than M | slower than M | geometric mean of time / M's |")
    w("|---|---|---|---|---|")
    for col in COMPETITORS:
        s = stats[col]
        if s["ratios"]:
            gm = math.exp(sum(math.log(x) for x in s["ratios"]) / len(s["ratios"]))
            w(f"| {col} | {len(s['ratios'])} | {s['win']} | {s['lose']} | {gm:.3g} |")
    w("")
    w("### Automatic vs the explicit methods (an explicit Method at least 1.5× faster, M > 1 ms)\n")
    if cascade:
        w("| case | best method | its time | Automatic | Automatic / method |")
        w("|---|---|---|---|---|")
        for cid, acol, at, mt in cascade:
            if mt is None:
                w(f"| {cid} | {acol.split(':')[1]} | {at:.4g}s | {R[cid]['mathilda']['st']} | "
                  f"Automatic did not finish |")
            else:
                w(f"| {cid} | {acol.split(':')[1]} | {at:.4g}s | {mt:.4g}s | ×{mt / at:.3g} |")
    else:
        w("None: the Automatic cascade is within 1.5× of the best explicit method everywhere it was measured.")
    w("")

    # ---------------------------------------------------------------- accuracy
    w("## Accuracy of the floating-point answers\n")
    w("Relative error against the oracle: Mathilda on the *same input values* lifted to more digits "
      "(`Permanent[SetPrecision[m, 40]]` for doubles, `SetPrecision[m, d + 40]` for d-digit input), so the "
      "error is each system's own rounding error, not input rounding. PARI works at its smallest precision (64-bit mantissa), so it is expected to be "
      "slightly more accurate than the 53-bit systems.\n")
    acc_cols = ["mathilda", "mathilda-1t", "mathilda:Glynn", "mathilda:Ryser", "mathilda:MixedCoefficient",
                "mathilda:MemoizedExpansion", "pari", "fricas", "axiom", "maxima", "sympy", "numpy", "thewalrus"]
    mcases = [c for c in sorted(C.values(), key=lambda c: (c["sub"], c["n"])) if c["kind"] in ("real", "cplx", "mp")
              and R.get(c["id"], {}).get("oracle", {}).get("st") == "OK"]
    if mcases:
        present = [col for col in acc_cols if any(R[c["id"]].get(col, {}).get("st") == "OK" for c in mcases)]
        w("| case | " + " | ".join(SHORT[c] for c in present) + " |")
        w("|---|" + "---|" * len(present))
        for c in mcases:
            r = R[c["id"]]
            w(f"| {c['id']} | " + " | ".join(
                fe(oracle_err(r, r[col]["v"])) if r.get(col, {}).get("st") == "OK" else "" for col in present)
              + " |")
        w("")
    else:
        w("(no oracle column in this run: `run.py --columns oracle`)\n")

    # ---------------------------------------------------------------- correctness
    w("## Correctness\n")
    w("Reference: Mathilda's Automatic answer (M, or M-1t when M did not finish). Exact kinds compare "
      "exactly; symbolic answers compare by their exact values at two fixed rational points "
      "(Schwartz-Zippel); machine numbers to a relative 1e-10, MPFR to 1e-35.\n")
    if wrong:
        w("### Competitors that disagree with Mathilda\n")
        w("| case | column | its value | Mathilda's value | rel. difference | its error vs oracle | "
          "Mathilda's error vs oracle | verdict |")
        w("|---|---|---|---|---|---|---|---|")
        for cid, col, v, rv, rel, eo, em in wrong:
            w(f"| {cid} | {col} | `{short_v(v)}` | `{short_v(rv)}` | {'-' if rel is None else f'{rel:.2g}'} | "
              f"{fe(eo)} | {fe(em)} | {verdict(eo, em)} |")
        w("")
    else:
        w("No competitor disagrees with Mathilda.\n")
    if mself:
        w("### Mathilda columns that disagree with Mathilda's Automatic answer\n")
        w("| case | column | its value | Automatic | rel. error |")
        w("|---|---|---|---|---|")
        for cid, col, v, rv, rel, eo, em in mself:
            w(f"| {cid} | {col} | `{short_v(v)}` | `{short_v(rv)}` | {'-' if rel is None else f'{rel:.2g}'} |")
        w("")
    if mexpect:
        w("### Mathilda against the closed forms\n")
        for cid, v, e in mexpect:
            w(f"- {cid}: Mathilda `{short_v(v)}`, closed form `{short_v(e)}`")
        w("")
    else:
        w("Mathilda matches every closed form in the corpus (J: n!, J - I: !n, tridiagonal recurrence) "
          "that it computed.\n")
    if inexact:
        w("### INEXACT: float-only columns on exact integer inputs (not wrong answers)\n")
        w("| case | column | float answer | exact | rel. error |")
        w("|---|---|---|---|---|")
        for cid, col, v, rv, rel, eo, em in inexact:
            w(f"| {cid} | {col} | `{short_v(v, 30)}` | `{short_v(rv, 40)}` | {rel:.2g} |")
        w("")
    if unchecked:
        w(f"{len(unchecked)} answers could not be checked because Mathilda did not answer that case: "
          + ", ".join(sorted({f'{a} ({b})' for a, b in unchecked})[:40]) + ".\n")
    errs = [(cid, col, x["v"]) for cid, r in R.items() for col, x in r.items() if x["st"] == "ERROR"]
    if errs:
        w("### Errors\n")
        for cid, col, v in sorted(errs):
            w(f"- {cid} / {col}: {short_v(v, 160)}")
        w("")

    # ---------------------------------------------------------------- analysis
    if args.label == "base":
        w(ANALYSIS_BASE)

    # ---------------------------------------------------------------- algorithms
    w("## What each competitor runs\n")
    for col in COMPETITORS:
        w(f"- **{col}**: {ALGORITHMS[col]}.")
    w("- **Mathilda**: Automatic = MemoizedExpansion for n <= 3, symbolic entries or a sparse matrix whose "
      "estimated reachable column sets beat Glynn; otherwise Glynn (Ryser over Z/p for even p), blocked over "
      "threads. Exact integers/rationals: multi-modular (word primes, CRT), machine numbers: hand-specialised "
      "double kernels, MPFR at input precision plus guard bits (src/linalg/permanent.c).")
    w("")
    with open(os.path.join(HERE, "REPORT.md"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"REPORT.md: {len(wrong)} disagreements, {len(losses)} rows where Mathilda is not fastest, "
          f"{len(mself)} Mathilda self-disagreements, {len(cascade)} cascade gaps")


if __name__ == "__main__":
    main()
