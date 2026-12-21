# Review of the hypergeometric functions (issue #195)

December 2026. Scope: `Hypergeometric0F1`, `Hypergeometric1F1`, `HypergeometricU`,
`Hypergeometric2F1`, `HypergeometricPFQ` and the regularized heads
(`Hypergeometric0F1Regularized`, `Hypergeometric1F1Regularized`,
`Hypergeometric2F1Regularized`, `HypergeometricPFQRegularized`), on every
surface: exact, machine scalar, MPFR, packed / NDArray buffers and `Compile[]`.

## Where the code is

| piece | file |
|---|---|
| heads, exact rewrites, numeric dispatch, buffer path, regularized heads | `src/special_functions/hypergeopfq.c` |
| `HypergeometricU` | `src/special_functions/hypergeometricu.c` |
| double kernels (0F1, 1F1, 2F1, pFq, complex U, the machine surface `sf_hyp_pfq_point` / `sf_hyp_u_point`) | `src/special_functions/sf_machine_hyper.c` |
| real U kernel | `src/special_functions/sf_machine.c` (`sf_machine_hyperu`) |
| arb: the certified evaluator `flint_num_hyp_certified` / `flint_hyp_certified_d`, the p+1Fp continuation | `src/flint_num_bridge.c` |
| ND kernels (Compile[] and the evaluator's buffer maps) | `src/ndkernels.c` |
| Compile[] lowering of the list-parameter heads | `src/compile/compile_infer.c`, `compile_emit_mathfn.c`, `compile.c` (fusion) |

## The design after this review

Mathilda has no significance arithmetic: the precision of a numeric answer is the
minimum precision of the inexact arguments, and the answer must be correct to
that precision. Accuracy therefore comes from algorithm choice and internal
working precision, never from tracking.

1. **A numeric call is answered by the numeric evaluator only.** A call whose
   every argument is a number and one is inexact never reaches the symbolic
   rewrites (terminating polynomial, closed forms, contiguity shifts), which are
   exact-arithmetic transformations and numerically unsound at an inexact point.
2. **One machine surface.** `sf_hyp_pfq_point` / `sf_hyp_u_point` are called by
   the scalar builtins, the buffer paths (packed and NDArray, threaded) and the
   `Compile[]` kernels, so all four agree bit for bit. Each runs the double
   kernel when that kernel can vouch for its value (measured loss, rounding
   budget, certified continuation) and otherwise the certified arb evaluator at
   53 bits, rounded once. A value outside the normal double range is a 53-bit
   MPFR number.
3. **The certified evaluator** climbs arb's working precision until the ball has
   the requested bits, and declines (the call stays unevaluated) rather than
   emit uncertified digits.

## Findings

Severity: **W** wrong answer, **U** unevaluated where a value exists, **P**
performance, **G** missing feature. All are fixed unless marked otherwise.

| # | sev | finding | fix |
|---|---|---|---|
| 1 | W | (#195) a machine or MPFR call the double kernel declined fell through to `try_terminate`, which expanded the terminating series into an explicit polynomial and summed it at the arguments' precision: `2F1(-700, 1.5; 2.5; 2. + I)` = `4.8*10^337` for `-2.9*10^102`, the 30-digit call `-1.6*10^318`. The same for every terminating 1F1 / pFq with an inexact argument (corpus: errors up to `10^263`). | numeric calls routed to the certified evaluator before any rewrite |
| 2 | W | `try_reduce` / classical sums / contiguity shifts likewise ran at inexact points (cancelling closed forms) | same routing |
| 3 | W | a mixed machine / MPFR call (machine parameters, a 23-digit z) was summed by the plain double series, which returned its partial sum at the term cap: `2F1(4.625, 5.75; 6.5; 1 - 2^-23)` = `2.3*10^19` for `9.1*10^26` | certified evaluator; `machine_sum` now declines unconverged |
| 4 | W | the 2F1 ODE continuation had no error bound; on the cut far from 2 and at large negative z it lost up to `7.5*10^-8` (`2F1(-5.625, -4.75; 6.5; 4.890625)`) | certified by a second continuation along an independent path (start, step); a connection value with kappa <= 4 is preferred |
| 5 | W | `1/Gamma(x)` underflowing to 0 dropped a term of U's connection formula: `U(160.25, -19.5, 23.27)` = `-2.6*10^-234` for `2.1*10^-342`; same hazard in 2F1's connection coefficients | `hy_rgamma` / `hyperu_rgamma` return NaN (decline) when 1/Gamma is not a normal double |
| 6 | W | subnormal machine results (`U(158, -1, 14.42)` = `5.6*10^-319`) violated the numeric-tower policy | machine surface accepts normal doubles only; the MPFR path answers |
| 7 | U | large-parameter U (`U(-69.25, 7.5, 69.77)`) and 2F1 (`2F1(-213.75, -199.75; 125; 1.36 - 0.69 I)`) stayed unevaluated at machine precision: arb was asked once at 85 bits and its non-finite ball was taken as a pole | certified ladder treats a non-finite ball as loss (climbs), poles are decided beforehand |
| 8 | G | `Hypergeometric0F1Regularized`, `Hypergeometric1F1Regularized`, `HypergeometricPFQRegularized` did not exist | implemented (entire in b: the reindexed series at the poles of Gamma), with ND kernels, AWARE, Compile[] and arbitrary-precision lowering; `Hypergeometric2F1Regularized` moved onto the same path |
| 9 | P | a lower pole (`2F1(-2.375, -3.625; -5; -16.6)`) ran a futile arb ladder (330 ms) before `ComplexInfinity` | the machine surface decides poles first |
| 10 | P | arb's `acb_hypgeom_m` takes ~1 s at low precision for a large b (`1F1(1; 466.5; -307.4)`: 3.6 s at 30 digits) | `acb_hypgeom_m_1f1` while `|z| <= |b|` (0.5 ms) |
| 11 | P | exact terminating series built an n-term expression tree (`N[2F1(-993, ..; complex z), 30]` 16 s; the #195 polynomial 1.5 s) | Horner's rule in unreduced GMP integers, one gcd (0.7 ms) |
| 12 | P | buffer maps of these kernels (0.1-10 us an element) ran on one core below 10^5 elements per thread | `nd_parallel_for_grain`, `NDBinaryKernel/NDNaryKernel.grain` |
| 13 | P | 2F1 at real x in (3/4, 0.9] with growing terms re-summed a long series in double-double (60 us) | connection formula at 1 - x (1 us) |
| 14 | P | real U spent 20-30 us evaluating two 1F1 series for a connection formula it then declined | the double-exponential integral first for a > 0, z > 1 (5 us) |
| 15 | P | complex-z U at moderate |z| fell to arb for every element | complex double-exponential integral (Re z > 0), with a cancellation guard |
| 16 | P | the double-double re-sum ran for series whose double rounding bound was within the budget the old rule already allowed | `hy_double_ok`: rounding bound (p + q + 4) u sum |t_k| (k+1) / |v| <= 72 u |
| 17 | G | `HypergeometricPFQ[Regularized]` with a rank-1 z did not lower in `Compile[]` | fused tile (VKERNN) |
| 18 | P | the #195 call at 30 digits took two ladder rungs | a terminating series starts the ladder at the log2 of its largest term |
| 19 | P | (open) 1F1 with real 12 < |x| < 40 re-sums its one-signed series in double-double (~6 us an element); see the gaps below | - |
| 20 | W | (outside this code, noted) `Apply[f, {.., packedArray}]` and a pure function applied to a packed argument unpack it, so `f @@ Append[params, zs]` maps element by element | not fixed here; the benchmark calls `f[Sequence @@ params, zs]` |

Branch conventions (unchanged, checked against arb): 2F1 and p+1Fp on the cut
`z > 1` are continuous from below (`Im z -> 0-`); U on `z < 0` takes `arg z = +pi`.
Exact calls stay unevaluated where no closed form is known, as before.

## Accuracy

`tests/test_hypergeometric_accuracy.c` evaluates 1309 points
(`tests/data/hypergeometric_accuracy/corpus.tsv`: dyadic parameters and
arguments, references from arb's `acb_hypgeom_*` certified to >= 100 bits)
in four spellings and requires relative error <= 1e-13 (machine) / 1e-27
(30-digit). Regimes: small and large |z|, large |a|, |b|, |c| (to ~800),
z near 1 (to `1 - 2^-40`), on the cut, at large negative z, on the unit
circle near `e^(i pi/3)`, degenerate `c - a - b` integer, `a - b` integer,
complex parameters, terminating series of degree up to 1000, negative
non-integer c, and the regularized functions at the poles of Gamma.

Before: 162 of 1309 machine points wrong or unevaluated (errors up to
`10^263`), and the 30-digit spelling wrong on the same terminating and
large-parameter classes. After: every point passes in all four spellings; the
largest machine errors are `5.8*10^-14` (2F1 with parameters ~300), `2.8*10^-14`
(0F1 at |z| ~ 4*10^4, near zeros of the oscillation) and `4.8*10^-15`; the
median is below `10^-15`.

## Performance

Measured 2026-12-21 on the development Mac (x86-64, 16 threads, shared and
loaded), times in ms. Mathilda after this work; the other columns from the
same benchmark files. `x` = the system's check value disagrees (wrong answer:
its time does not count).

### Per input class (`benchmarks/277-hypergeometric`, ~20-point sets; vec = one packed 10^5 call)

| case | Mathilda | Wolfram Language | SciPy / mpmath / sympy | Maxima | FriCAS |
|---|---|---|---|---|---|
| 0F1 machine real / complex | 0.050 / 0.225 | 0.541 / 1.35 | 0.027 / 0.043 | 13.6 / 65.4 | 2.60x / 2.62x |
| 0F1 30 digits real / complex, 100 digits | 0.71 / 1.00 / 1.19 | 2.06 / 4.50 / 2.99 | 1.73 / 2.64 / 2.51 | 21 / 123 / 74 | n/a |
| 0F1 exact -> N[.., 30] | 1.12 | 1.09 | 5.46 | 21.2 | n/a |
| 0F1 vec real / complex | 22.9 / 35.3 | 1124 / 1708 | 28.9 / 65.3 | n/a | 6185 / 6148 |
| 1F1 machine real / complex | 0.072 / 0.473 | 1.56x / 3.89x | 0.040 / 0.049x | 31 / 213 | n/a |
| 1F1 30 / 30 complex / 100 digits | 0.81 / 1.21 / 1.52 | 3.67 / 8.63 / 17.0 | 2.17 / 3.62 / 3.58 | 52 / 345 / 131 | n/a |
| 1F1 exact | 1.80 | 91.5 | 7.56 | 40.4 | n/a |
| 1F1 vec real / complex | 7.2 / 99 | 18536 / 46213 | 23.8 / 149 | n/a | n/a |
| U machine real / complex | 0.075 / 0.771 | 13.5 / 28.4 | 0.186 / 14.1 | n/a | n/a |
| U 30 / 30 complex / 100 digits | 2.06 / 3.14 / 3.58 | 12.2 / 27.1 / 41.7 | 9.65 / 17.4 / 26.2 | n/a | n/a |
| U exact | 2.76 | 14.3 | n/a | n/a | n/a |
| 2F1 machine real / complex | 0.029 / 0.064 | 0.385 / 1.02 | 0.035 / 0.047 | 2570x / 10092x | n/a |
| 2F1 30 / 30 complex / 100 digits | 1.58 / 2.80 / 4.02 | 4.81 / 8.44 / 10.9 | 8.09 / 37.2 / 31.2 | x | n/a |
| 2F1 exact | 3.47 | 9.79 | 17.6 | 544x | n/a |
| 2F1 vec real / complex | 5.3 / 36.4 | 1658 / 4960 | 22.2 / 90.2 | n/a | n/a |
| 3F2 machine real / complex | 5.36 / 9.56 | 22.9 / 228 | 12.8 / 29.7 (mpmath) | 130x / 891x | n/a |
| 3F2 30 / 30 complex / 100 digits | 26.4 / 38.6 / 88.2 | 33.6 / 197 / 104 | 23.9 / 129 / 98.4 | x | n/a |
| 3F2 exact | 42.5 | 296 | 32.5 | 181x | n/a |
| 3F2 vec real / complex | 11.0 / 40.5 | 25172 / 281136 | 10323 / 20359 (mpmath loop) | n/a | n/a |
| issue #195 machine / 30 digits / exact | 0.55 / 0.55 / 0.69 | 5.1x / 6.9x / 13.3 | 0.009x (NaN) / 0.93 / 1.39 | 2200x / 583 / 4.7 | n/a |

The regularized heads track their parents (2F1R 0.029 / 0.064 machine,
1F1R vec real 7.4, 0F1R vec real 22.9; the reference's 2F1R vec 2317 / 9414).

### Vectorised (`benchmarks/278-hypergeometric-vectorised`, vs NumPy + scipy.special)

Mathilda is at or below SciPy's time in 34 of the 35 comparable cells
(packed and NDArray agree to within noise); ratios Mathilda / SciPy:

| case | 10^4 | 10^5 | 10^6 |
|---|---|---|---|
| 0F1 z / z complex / varying b | 0.83 / 0.61 / 0.92 | 0.90 / 0.59 / 0.76 | 0.88 / 0.57 / 0.74 |
| 1F1 z / z complex / varying a | 0.39 / 0.73 / 0.58 | 0.25 / 0.74 / 0.64 | 0.23 / 0.73 / 0.62 |
| U z / varying a | 0.46 / 0.69 | 0.42 / 0.63 | 0.40 (SciPy NaN) / 0.60 |
| U z complex (SciPy has none: mpmath loop) | 25 ms vs 13.7 s | 247 ms | 2.46 s |
| 2F1 z / z complex / varying a | 0.26 / 0.68 / 1.03 | 0.20 / 0.40 / 0.86 | 0.20 / 0.70 / 0.84 |

### Remaining gaps, and why

- **Small scalar point sets against SciPy** (0F1 complex 5.2x, 0F1 real 1.9x,
  1F1 real 1.8x, 2F1 complex 1.4x, the regularized twins 1.1-3.2x). On an
  ordinary point Mathilda's per-call cost is below SciPy's (0.7 us against
  1.5 us); each set holds two or three hard-regime points where the double
  kernels cannot certify their value and the certified arb path answers in
  20-100 us: 0F1 and 1F1 at complex |z| ~ 500-1000 (no complex asymptotic
  double kernel yet), 1F1(50.5; 25.5; -75.25) (large parameters with Re z < 0).
  SciPy answers these from plain double formulas (and gets complex 1F1 wrong).
  Remedy: complex Hankel / Kummer asymptotic expansions in double with a
  truncation-error certificate.
- **3F2 at 30 digits (1.1x mpmath) and exact (1.3x sympy)**: points near z = 1
  go through the p+1Fp ODE continuation in arb at every rung.
- **2F1 with a varying negative a at 10^4 points (1.03x)**: noise-level; at
  10^5 / 10^6 Mathilda is ahead.
