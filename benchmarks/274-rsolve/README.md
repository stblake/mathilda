# 274: RSolve against the reference

192 recurrence equations in nine categories, run through Mathilda's `RSolve` /
`RSolveValue` (`src/calculus/rsolve.c`, `src/internal/RSolve.m`, issue #166) and
compared with the reference's answers. A rerun is one command:

```bash
python3 benchmarks/274-rsolve/run.py                    # all cases: REPORT.md, results/<date>.json, history.jsonl
python3 benchmarks/274-rsolve/run.py --cases I01,P17    # a subset: REPORT-partial.md
python3 benchmarks/274-rsolve/run.py -j 2 --timeout 60 --binary ./Mathilda
```

Every case runs in its own `Mathilda -file` process with a timeout (60 s). The
reference column is **stored**: `reference.jsonl` was produced once by
`reference_run.wl` (`wolframscript -file benchmarks/274-rsolve/reference_run.wl`,
60 s per case, one kernel) and the pipeline never starts the reference kernel.
The verdicts are computed by Mathilda as well (`classify.m`, one process per
case). `run.py` exits 1 if any case is WRONG.

## Files

| file | what |
|---|---|
| `corpus.m` | the inputs, one `{id, category, "input"}` per line |
| `reference_run.wl` | the one-time reference run (not part of the pipeline) |
| `reference.jsonl` | the reference's outputs (`InputForm`), status and time per case |
| `classify.m` | the verdict for one case, a Mathilda program |
| `run.py` | the driver |
| `REPORT.md` | the last full run: counts per category, timing, every case and both outputs |
| `results/<date>.json` | the last full run, machine-readable |
| `history.jsonl` | one line of counts per full run |

## Categories

| id | category | cases |
|---|---|---|
| I | `issue`: the three inputs of issue #166 | 3 |
| H | `cc-hom`: linear, constant coefficients, homogeneous (rational, repeated, complex, irrational and Root roots; binomials; parameters; initial conditions incl. chained) | 38 |
| N | `cc-inh`: constant coefficients, inhomogeneous (polynomial, exponential, resonant, trigonometric, mixed right sides) | 34 |
| C | `classic`: Fibonacci, Lucas, Pell, Jacobsthal, Tower of Hanoi, Tribonacci, Padovan, Perrin, Catalan, derangements, harmonic numbers, squares and sums of powers (GKP ch. 1-2, Elaydi ch. 2, A=B), `RSolveValue` | 30 |
| V | `var1`: first order, variable coefficients (factorials, Pochhammer, harmonic sums, incomplete Gamma) | 26 |
| P | `poly`: order >= 2, polynomial coefficients (hypergeometric, d'Alembertian, two-term) | 22 |
| S | `sys`: systems of linear constant-coefficient recurrences | 15 |
| L | `nonlin`: nonlinear first order (powers, Chebyshev, Mobius/Riccati) | 14 |
| O | `other`: q-difference, divide-and-conquer, Bessel-type, inconsistent conditions, wrong variable, inert sums | 10 |

## Verdicts

| verdict | meaning |
|---|---|
| SAME | the same expression (both parsed and evaluated in Mathilda); both unevaluated counts too |
| EQUIVALENT | equal at n = 0..20 for the same constants, or after solving for the reference's constants (another parametrisation of the same family), and Mathilda's answer verified by substitution |
| DIFFERENT-BUT-CORRECT | Mathilda's answer verified by substitution but not the reference's family (fewer constants, another branch, a family that differs at a singular point) |
| WRONG | Mathilda's answer fails the substitution check |
| UNEVALUATED | Mathilda declines where the reference answers |
| REF-FAIL | the reference declines, times out, or answers only with `DifferenceRoot` (when Mathilda also declines, both decline a closed form) |

The substitution check evaluates every equation of the input (chained equations
split) with the answer substituted, at n = 0..20, with fixed rational values for
the constants and for any free parameters, to 40 digits; points where a term is
singular are skipped. Times are the in-process `AbsoluteTiming` of the call in
each system; Mathilda's include loading `RSolve.m` on the first call of each
process (a few ms). They are load-dependent: the run records the date, and a
timing comparison is meaningful only on a quiet machine.

## Results (2026-12-14, first run)

| category | cases | SAME | EQUIVALENT | DIFF-BUT-CORRECT | WRONG | UNEVALUATED | REF-FAIL |
|---|---|---|---|---|---|---|---|
| issue | 3 | 3 | 0 | 0 | 0 | 0 | 0 |
| cc-hom | 38 | 33 | 5 | 0 | 0 | 0 | 0 |
| cc-inh | 34 | 12 | 21 | 0 | 0 | 0 | 1 |
| classic | 30 | 21 | 9 | 0 | 0 | 0 | 0 |
| var1 | 26 | 7 | 19 | 0 | 0 | 0 | 0 |
| poly | 22 | 4 | 14 | 1 | 0 | 1 | 2 |
| sys | 15 | 9 | 6 | 0 | 0 | 0 | 0 |
| nonlin | 14 | 7 | 7 | 0 | 0 | 0 | 0 |
| other | 10 | 4 | 2 | 0 | 0 | 4 | 0 |
| **all** | 192 | 100 | 83 | 1 | 0 | 5 | 3 |

No wrong answers. Of the 188 cases the reference answers in closed form,
Mathilda answers 183 (99 identical, 83 equivalent, 1 different but verified)
and declines 5. Total time is about the reference's (17.3 s against 18.1 s
over the 183 cases both answered, measured at load 24); the median is higher
(0.031 s against 0.016 s), mostly the substitution check and the Simplify-based
tidying that every answer goes through. Before this work every case stayed
unevaluated (RSolve did not exist).

Where EQUIVALENT is not SAME, the usual reasons are a particular solution
differing by a homogeneous term (`3^(n-1) n` against `3^(n-1) (n - 3)`), the
constants attached to another basis (systems, Mobius maps, `HarmonicNumber[n]`
against `EulerGamma + PolyGamma[0, 1 + n]`), Sin/Cos written differently, and
Root objects (`Root[f, k]` against the reference's three-argument
`Root[f, k, 0]`, which Mathilda reads as a different expression).

Left:

| id | input | why |
|---|---|---|
| P05 | `a[n+2] - 3 (n+1) a[n+1] + 2 n (n+1) a[n] == 0` | DIFFERENT-BUT-CORRECT: Mathilda's `C[1] Gamma[n] + C[2] 2^n Gamma[n]` satisfies the recurrence; the reference answers with `LegendreP/LegendreQ[0, n, 3, 3/Sqrt[5]]`, a family that differs at the singular point n = 0 |
| P06 | `(n+1) a[n+2] - (3n+4) a[n+1] + 2 (n+1) a[n] == 0` | the d'Alembertian solution goes through the zero of `y1 = 2^n n` at n = 0 and fails the integer check there; the reference uses `LerchPhi` |
| O01, O02 | `a[q n] == 2 a[n]`, `a[2 n] == a[n] + 1` | q-difference / divide-and-conquer equations are not attempted |
| O05 | `a[n+2] == n a[n+1] + a[n]` | Bessel-function solutions (`BesselI[n - 1, -2]`, `BesselK[n - 1, 2]`) |
| O08 | `a[n+1]^2 == a[n]` | multivalued map (two solution branches) |
| N34, P07, P22 | | the reference answers only with `DifferenceRoot`; Mathilda answers N34 in closed form, declines P07 and P22 |
