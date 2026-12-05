# 271 — NIntegrate shootout

101 definite integrals in 15 groups, run in Mathilda (`NIntegrate`), scipy (QUADPACK through
`scipy.integrate`, Sobol for 6-D and above), mpmath (tanh-sinh `quad` / `quadosc`), Maxima (its QUADPACK
port `quad_*`, `bromberg` for bigfloats) and the Wolfram kernel (`NIntegrate`, the comparison column
only). The benchmark was built for the NIntegrate improvement campaign
(`docs/design/nintegrate_review.md`): per case group it records where Mathilda is fastest, where it is
slowest, and where its answers are wrong, so that each change in the campaign can be measured against
the same corpus with one command.

```bash
PY=/usr/local/bin/python3.11
B=benchmarks/271-nintegrate-shootout
# a new Mathilda build, all five columns (~25 min at -j 3; the Wolfram column and the timeouts dominate):
$PY $B/run.py --binary ./Mathilda --out results/v0.7006.jsonl -j 3 && $PY $B/report.py results/v0.7006.jsonl --md $B/REPORT_v0.7006.md
# Mathilda only, the other columns copied from the baseline (~5 min):
$PY $B/run.py --systems mathilda --reuse results/baseline_v0.7005.jsonl --out results/v0.7006.jsonl && $PY $B/report.py results/v0.7006.jsonl --md $B/REPORT_v0.7006.md
# what changed for Mathilda (status, >= 1 digit, time outside 0.8-1.25x); --system all for every column:
$PY $B/report.py --diff results/baseline_v0.7005.jsonl results/v0.7006.jsonl
# a subset while working on one area:
$PY $B/run.py --systems mathilda --groups P,R,H --out results/probe.jsonl
$PY $B/run.py --systems mathilda,scipy --cases O03,D03 --out results/probe.jsonl
# regenerate corpus.jsonl (references with mpmath at 50 digits; needs mpmath only):
$PY $B/gen_corpus.py
```

Relative `--out`/`--reuse` paths are taken from this folder. `--binary` defaults to `./Mathilda` at the
repository root; copy the binary out first if the tree is being rebuilt during the run. This is a
standalone study, not a `bench-gap` `.m`/`.py` pair.

## Columns

| column | what is called |
|---|---|
| Mathilda | the corpus expression `NIntegrate[...]` with default options (Automatic method), `./Mathilda -file script.m` |
| scipy | `scipy.integrate.quad` (QAGS/QAGI; `points=` → QAGP; `weight='sin'/'cos'` → QAWO on a finite range, QAWF on `[a, ∞)`; `weight='cauchy'` → QAWC; `complex_func=True`), `dblquad`, `tplquad`, `nquad`; 6-D and above: `scipy.stats.qmc.Sobol` (scrambled, seed 271, 2^20 points). Machine precision only: the WorkingPrecision cases are UNSUPPORTED |
| mpmath | `mp.quad` (tanh-sinh) and `mp.quadosc` at `mp.dps = WP`, or 15 for a machine case. Run on 1-D and 2-D cases only (`n/a` above 2-D and on cases with an interior kink or a peak where tanh-sinh without break points is not what a user would call) |
| Maxima | `quad_qags`, `quad_qagi`, `quad_qagp`, `quad_qawo`, `quad_qawf`, `quad_qawc`; nested `quad_qags`/`quad_qagi` through functions for 2-D to 4-D (variable bounds as the inner limits); Boole regions as nested `quad_qags` of `charfun`; complex integrands as two real integrals; WorkingPrecision: `bromberg` with `fpprec = WP + 10`, `brombergtol = 10^-WP`, `brombergit = 16`. No routine (UNSUPPORTED): complex contours, 6-D and above, bigfloat infinite ranges and endpoint singularities |
| Wolfram | the same `NIntegrate[...]` text as Mathilda, `wolframscript -file`; one kernel at a time; UNAVAILABLE if the kernel does not start. Benchmark data only: it is never the reference |

**Same information to every system.** Each system is told what the Mathilda expression tells
Mathilda, and no more: a singular point is passed to scipy (`points=`) and Maxima (`quad_qagp`) only
when the Mathilda expression lists it (`C02`, the principal-value cases); peaks and kinks are not
announced. The trigonometric weight of an oscillatory integrand is given to QUADPACK (`weight=`,
`quad_qawo`/`quad_qawf`) because that is how the routine is called, and where QUADPACK needs a change
of variables to see the weight (`O04` and `X03`: `u = x^2`; `O10`: `u = e^x`) the change is made by
hand and said so in the routine column. Half-line Fourier integrals whose `f` is singular at 0 are split
as QAGS on `[0, 1]` + QAWF on `[1, ∞)`. scipy and Maxima have no Bessel weight, so `O03` is plain
QAGI. The routine per case is listed in REPORT.md.

## The corpus (`corpus.jsonl`, from `gen_corpus.py`)

| group | n | cases |
|---|---|---|
| S smooth 1-D | 7 | `Exp[-x^2]`, `1/(1+x^2)`, `Exp[-x] Sin[3x]`, `Sqrt[1+x^3]`, `1/(2+Cos[x])` on a period, `Log[1+x]/(1+x^2)`, `Exp[x^2]` on [-3, 3] |
| E endpoint singularity | 7 | `1/Sqrt[x]`, `Log[x]`, `x^-0.9`, `Log[x]/Sqrt[x]`, `1/Sqrt[1-x^2]`, `1/Sqrt[x(1-x)]`, `x^(-1/3)(1-x)^(-2/3)` |
| C interior singularity / kink | 7 | `1/Sqrt[Abs[x-0.3]]` (unlisted, and with the point listed), `Abs[x-1/3]`, `Log[Abs[x-0.3]]`, `Floor[x^2]`, `Max[Sin, Cos]`, `Abs[Sin[x]]` |
| I infinite 1-D | 8 | `Exp[-x^2]` on ℝ, `1/(1+x^4)`, `x^3/(e^x-1)`, `Exp[-x] Log[x]`, `1/(Sqrt[x](1+x))`, `x^-1.1`, the off-centre `Exp[-(x-100)^2]` on ℝ, `Sech` |
| O oscillatory | 10 | `Sin[x]/x`, `Cos[x]/(1+x^2)`, `BesselJ[0,x]`, `Sin[x^2]`, `Cos[x]/Sqrt[x]` on [0, ∞); `x Sin[100x]` on [0, 2π]; `Sin[50x]/(1+x)` on [0, 10]; `Exp[-x] Cos[1000x]`; `Cos[10^4 x^2]` on [0, 1]; `Sin[Exp[x]]` on [0, ∞) (hangs in v0.7005) |
| P narrow peak | 6 | `1/(10^-6+x^2)`, Gaussians of width 10⁻² and 10⁻³ at 0.3, 7.3 (on [0, 20]) and 0.123456 (on [0, 10]), `Sech[1000(x-0.7)]^2`, a 10⁻⁴ Lorentzian |
| X complex | 5 | `Exp[I x]`, `1/(x+I)`, `Exp[I x^2]` on [0, ∞), two polygonal contours |
| V principal value | 4 | `1/x`, `Cos[x]/x`, `1/(x-0.3)`, `Exp[x]/x` with `Method -> "PrincipalValue"` |
| B boxes | 6 | `x y`, `Exp[-x-y-z]`, `Log[x+y]`, `1/Sqrt[x^2+y^2]`, `Sin[x y]`, a 4-D Gaussian |
| D variable bounds | 4 | the triangle, `x^2 y` between `x^2` and `Sqrt[x]`, the tetrahedron, `1/Sqrt[1-x^2-y^2]` over the disk |
| M infinite multi-D | 5 | `Exp[-x^2-y^2]` on ℝ², `Exp[-x y]` on [1, ∞)², `1/(1+r^2)^2` on ℝ² and ℝ³ (= π², times out in v0.7005), `Exp[-y] Sin[x]^2` |
| H 6-D and above | 4 | `(a+…+g)^2` (= 9.5) and `Cos[a+…+g]` in 6-D, Gaussians on [0, 1]⁸ and [0, 1]¹⁰ |
| R Boole regions | 5 | the unit disk in the square (= π), `y < x^2`, `x > y`, `x^2 + y^2 Boole[x<0]`, `Boole[r<=1]/r` in 3-D (= 2π) |
| G geometric regions | 12 | `{x, y} ∈ reg`: `Exp[-x^2-y^2]` and an off-centre `Exp[x] Cos[y]` on disks, `Sin[x+y]` on a triangle, `x^2` on the ball, `Exp[x+y+z]` on the tetrahedron, `Exp[x y]` on an L-shaped polygon, `x^2` on an `ImplicitRegion` annulus and on a `RegionIntersection` lens, `Exp[x]` on the unit circle (arc length), `Exp[z]` on the unit sphere (surface), the disk and ball at WP 30. scipy/Maxima get the iterated integral a user would write (dependent bounds, split by hand where a bound changes formula; curves and surfaces parametrised by hand); the Wolfram column gets `\[Element]` (its script reader does not take the UTF-8 `∈`) |
| W WorkingPrecision | 11 | `Exp[-x^2]` at 30/50/100, `Log[x]/Sqrt[x]` at 30, `1/(1+x^2)` on [0, ∞) at 50, `Sin[x]/x` and `Sin[x^2]` on [0, ∞) at 30, 2-D `Exp[-x^2-y^2]` at 40, `1/Sqrt[1-x^2]` at 40, `Exp[-x] Log[x]` at 30, `BesselJ[0,x]` at 30 |

Most cases are taken from the review's battery (`tests/data/nintegrate_review/cases.py`); the
`battery` field keeps its id. **References** are computed once by `gen_corpus.py` with mpmath at 50
digits, from a closed form wherever one exists (most cases) and otherwise by mpmath quadrature with the
break points given; they are stored as 40-digit strings. No system under test is ever the reference.

## What is measured

| field | |
|---|---|
| status | OK (≥ 6 correct digits, ≥ WP/2 for a WorkingPrecision case); INACCURATE (2 digits up to that); WRONG (< 2 digits: relative error > 1 %); TIMEOUT (`gtimeout -s KILL`: 90 s, Wolfram 150 s including its ~5–10 s start-up); MEMOUT (process group over 3 GB RSS, polled); ERROR (an error or a non-number; the text is kept); UNSUPPORTED (no routine in that system); n/a (not run: mpmath above 2-D); UNAVAILABLE (the Wolfram kernel did not start) |
| digits | −log10(relative error) against the reference (absolute error when the reference is 0), capped at 16 for machine cases and at WP |
| time_s | the best per-call time: inside the system, after a warm-up call, a single timed call; if that took under 0.3 s, 3 batches of n calls (n so that a batch takes ~0.1 s, at most 2000) and the best batch mean. Start-up, parsing and imports are never timed. Mathilda and Wolfram: `AbsoluteTiming` around `Quiet[Do[expr, {n}]]`; Python: `time.perf_counter`; Maxima: `elapsed_real_time()` |
| messages | from the warm-up call only: `Head::tag` lines (Mathilda, Wolfram), Python warning class and first line (`IntegrationWarning: ...`), QUADPACK `ier` and SLATEC error numbers (Maxima) |

A bad answer with no message is marked silent (`!`) — that is the class the campaign must remove.

Timing runs are best serial. `-j N` runs up to N systems concurrently (each system's cases still one
at a time; the Wolfram kernel is never run twice at once); the baseline used `-j 3` on a 16-core
machine shared with other work, so differences under ~1.5× in absolute time should not be read as
meaningful. Repeated calls in one process measure steady state: Mathilda's and Wolfram's caches of
compiled integrands, mpmath's node cache and Python's warm imports all count in their favour equally.
The comparison is per call to the integrator, which is what an outer loop (`FindRoot`, a parameter
sweep) pays.

## Caveats

- scipy and Maxima are given the trigonometric weight and, where needed, a hand change of variables;
  Mathilda and Wolfram detect oscillation themselves. A scipy/Maxima time on `O*` is therefore the
  time of an easier problem.
- Sobol at 2^20 points is not adaptive; its time is fixed and its accuracy is what 10⁶ samples give.
- Maxima's QUADPACK is the same Fortran algorithms translated to Lisp (f2cl); its times measure the
  Lisp evaluation of the integrand as much as the algorithm.
- The Wolfram column's per-call time includes its symbolic preprocessing on every call (there is no
  way to skip it from `NIntegrate`); the same holds for Mathilda.
- Machine-precision digits are capped at 16: an answer correct to the last bit and one off by a unit
  in the last place both show 15–16.

`run.py --update OLD.jsonl --cases ... --out OLD.jsonl` reruns some (case, system) rows in place and
records the partial rerun under `updates` in the meta line; `run.py --rescore FILE --out FILE`
re-scores stored values after `gen_corpus.py` has changed a reference.

## Runs

| file | |
|---|---|
| `results/baseline_v0.7005.jsonl` | 2026-12-05, Mathilda v0.7005 (5ff43ca43), `-j 3`, ~25 min, load 4–9 from other sessions. Maxima rows S05, C06, I03, I08, W03 rerun after a corpus fix (`%pi` bounds), and all rows rescored after the references were widened to WP + 15 digits. Report: `REPORT_baseline.md` |
| `results/v0.7012.jsonl` | 2026-12-05, Mathilda v0.7012 (end of the NIntegrate campaign), all columns, `-j 3`, load ~4-6. 101/101 acceptable, 0 silent bad answers, fastest acceptable on 66; geo-mean time vs scipy 0.67x (baseline 6.6x), vs Wolfram 0.028x, Maxima 0.0087x, mpmath 0.012x. Largest remaining gap: X03 `Exp[I x^2]` on [0,inf) 175 ms / 9.4 digits (scipy 0.22 ms). Report: `REPORT.md`; `report.py --diff results/baseline_v0.7005.jsonl results/v0.7012.jsonl` |

Baseline in one paragraph: Mathilda is acceptable on 75/89 and fastest on 24. It is ahead of every
column on WorkingPrecision (11/11 fastest, 0.23× Wolfram, 0.04× mpmath), on half-line Fourier and
Bessel integrals (`O01`–`O05`, `O09`) and on the compiled 2-D–4-D boxes. Against scipy it is 6.6× slower
in geometric mean, mostly a fixed ~150 µs per 1-D call (scipy ~10 µs). The outliers are `O08`
(`Exp[-x] Cos[1000x]`, 263 ms against QAWF's 23 µs, with `General::unfl`), `B05` (`Sin[x y]` on a box,
2.6 s), `X03` (`Exp[I x^2]`, 347 ms), `D03` (the tetrahedron, 0.87 s against 3–4 ms) and the
variable-bound 2-D cases (~60×). Its silent bad answers: `I07`, `P03`, `P04` (0. for an off-centre
peak, like every other system — only Wolfram warns `izero`), all four 6-D+ cases (2–3 digits; Wolfram
16 digits on `H01`), all five Boole cases (2–4 digits; Wolfram 9–16). Failures: `O10` (`Sin[Exp[x]]`,
hangs) and `M04` (ℝ³ rational, timeout; Wolfram 2.8 s, Maxima 66 s).

## Files

| file | |
|---|---|
| `gen_corpus.py` | the corpus and its references (mpmath, 50 digits) |
| `corpus.jsonl` | one case per line: id, group, title, wp, expr, scipy/mpmath/Maxima call strings and routine labels, ref (and ref_im), battery id |
| `run.py` | the driver: one process per (case, system), `gtimeout` + RSS cap; `--systems`, `--cases`, `--groups`, `--binary`, `--out`, `--reuse`, `-j`, `--timeout`, `--rss-gb` |
| `report.py` | `REPORT.md` from a results file; `--diff OLD NEW [--system all]` |
| `results/<tag>.jsonl` | one meta line (date, binary, versions) then one row per (case, system) |
| `REPORT_baseline.md`, `REPORT.md` | the baseline (v0.7005); REPORT.md is the latest report |
