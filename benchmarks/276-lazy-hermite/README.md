# 276: lazy Hermite reduction -- where the integral basis dominates

Question: on which curves does the integral basis (van Hoeij's, `general record`)
dominate the cost of integrating an algebraic function whose integral is
purely algebraic, so that a lazy Hermite reduction (Bronstein, INRIA RR-3562,
1998) could pay? The integrand is `d/dx (y/(x - 7))` on every curve: its pole is
a smooth point, so the lazy reduction would need no basis change there.

- `corpus.m`: `lazyCorpus` (families S, K, P, D, M: 32 curves) and `lazyCorpusX`
  (parameters pushed: 12 curves).
- `run.sh [first last]` / `runX.sh [first last]`: one process per curve; stage
  times read from the Trager verbose trace; results in `results/`.

## Results (v0.7308, 2026-12-17)

Basis share of total time: S 40-60%, D 45-75%, M 50-75%, K 50-67%, P 78-92%,
X 93-99%. With a parameter, a tacnode at the roots of x^k - a costs
1.1 / 2.6 / 6.3 / 16.1 / 42.2 s in the basis for k = 4 / 8 / 12 / 16 / 20,
against 0.10-1.04 s in Hermite reduction; y^8, y^9 over x^4 - a: 13.2 s and
33.3 s against 0.18 s and 0.81 s. The share is a ceiling on the lazy saving:
making the basis suitable (RR-3562 section 3) works at the same singular points.

## Bronstein's lazy reduction, implemented (v0.7309)

`src/internal/trager/LazyHermite.m` implements RR-3562. The setting is
`"AlgebraicPart" -> "BronsteinLazy"`, given on `Trager\`TragerIntegrateCurve` or
`Integrate`'s `Method -> {"Trager", "AlgebraicPart" -> ...}`.

**Phase 0: the suitable basis (the "I-basis") alone.** Run with
`runI.sh` → `results/2026-12-17-I-raw.tsv`. Each case is timed against the full
record (`generalCurve`) in the same process, with every I-basis element checked
integral on it and the derivation checked against one rebuilt from the power
basis. The check passed on all 35 curves measured: the S, D, M, P and X families
without their number-field constants (K1–K8, M5 and X5 need the pipeline's
number-field setup).

| case | I-basis (s) | full record (s) | steps |
| --- | --- | --- | --- |
| X8, tacnode, k = 12 | 0.65 | 6.05 | 1 |
| X9, k = 16 | 0.91 | 15.86 | 1 |
| X10, k = 20 | 1.19 | 39.87 | 1 |
| X11, y^8 | 3.01 | 5.93 | 10 |
| X12, y^9 | 5.40 | 7.16 | 4 |

A Round 2 step works in the residue field Q(a)[t]/(q) of degree k at
q = x^k - a. A suitable-basis step instead takes a Hermite form modulo d^n, with
d = F_i/F_i* of degree below 20, over Q(a)[z]. That is why the tacnode family
stays near one second. The first prototype took the Hermite form over the power
basis and spent 21.6 s there at k = 20. Working in W-coordinates modulo d
(RR-3562 §2) removed that cost.

**End to end.** Run with `runLz.sh` → `results/2026-12-17-lazy-raw.tsv`. The
load average was about 2.7, so these timings are not from a quiet machine. Every
case was verified in both settings.

| case | integral basis (s) | lazy (s) | speedup |
| --- | --- | --- | --- |
| P3, tacnode over x^4 - a | 1.21 | 0.43 | 2.8× |
| X1, k = 8 | 2.90 | 0.79 | 3.7× |
| X8, k = 12 | 7.24 | 1.29 | 5.6× |
| X9, k = 16 | 17.37 | 1.93 | 9.0× |
| X10, k = 20 | 42.94 | 2.80 | 15.3× |
| X11, y^8 | 12.51 | 10.72 | 1.17× |
| X12, y^9 | 31.30 | 30.03 | 1.04× |
| D2, y^8 over Q | 0.61 | 1.12 | 0.55× |
| M4, y^6, two factors, over Q | 0.34 | 0.73 | 0.47× |

**The y-degree curves gain nothing, for a reason outside the basis.** On X12,
writing the integrand in the function field costs 23.1 of the lazy route's 30.0 s.
That step is `afDivide`, the division by F_y. Over Q(params) it has no native
solve and falls back to an adjugate over Q(a)(z). The integral-basis route pays
the same step, inside its "basis" timer. So the 92–97% basis share reported
above for X11 and X12 is mostly this division, not the integral basis. A faster
division over Q(params), for example an extended gcd in y over K(z), would help
both routes.

**Default.** The setting stays opt-in. Over Q the lazy route is up to 2× slower
on the y-degree curves. Over Q(params) it is 4–17% slower even where it succeeds
on those curves (X2, X4, P2, P4). The K family and the curves with constants fall
back to the integral basis, at about 1% cost.
