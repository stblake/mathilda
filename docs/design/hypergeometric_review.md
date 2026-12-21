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
performance, **G** missing feature, **C** a value accepted on an estimate
rather than a bound. All are fixed unless marked otherwise.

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
| 21 | W | the Kummer branch of 1F1 (real and complex, `Re z < 0`) formed `e^z` alone, a subnormal with few significant bits below `Re z ~ -708`: `1F1(6; 17.625; -730.5 + 28.6 i)` lost 21 bits | `e^z` applied as two halves `e^(z/2) e^(z/2)` |
| 22 | W | Miller's recurrence (0F1 at `z << 0`) is accurate to the oscillation's envelope, not to the value: at a zero of `J`, `0F1(; 3/2; -5684.892...)` = `1.6e-17` for `1.2e-17` | declined (to arb) when the value is more than 8x below the envelope `|(J_nu, J_nu+1)|` |
| 23 | P | 0F1 and 1F1 at large complex `|z|` had no double kernel and went to arb (20-110 us a point) | certified Kummer/Olver kernel, below |
| 24 | C | the real `z > 900` Hankel expansion of 0F1 was accepted on an ESTIMATE (its least term below 2^-54) | replaced by the certified kernel |
| 25 | P | 3F2 for `3/4 < |z| <= 0.95` walked the ODE (14 ms at 30 digits) where the series needs <= 13.5 wp terms (0.5 ms); in the log case at `|z|` just past 5/4 the perturbed connection formula cost 5x the walk | series to 0.95; walk while `|z| <= 1.5 + wp/96` |
| 26 | P | exact `0F1(; 1/2 or 3/2; rational z)` (and its regularized form) built its closed form through the generic rewrite passes (105 us) | written in its final form (25 us) |

### The certified double kernels (findings 23, 24)

`hy1f1_asym_cw` (`src/special_functions/sf_machine_hyper.c`) evaluates
`1F1(a; b; w)` for real `a`, `b` and complex `w` of large modulus. It uses the
connection formula DLMF 13.2.41, `M/Gamma(b) = e^(-s pi i a) U(a,b,w)/Gamma(b-a) +
e^(s pi i (b-a)) e^w U(b-a,b,e^(s pi i) w)/Gamma(a)`, with `s` chosen so that
the second argument stays on the principal sheet. Each `U` is summed from its
Poincare expansion. The value is CERTIFIED:

- **Truncation** is bounded by Olver's theorem (DLMF 13.7.5-13.7.9):
  `|eps_n| <= 2 alpha C_n |t_n| exp(2 alpha rho C_1/|w|)`, with `C_n = 1` in
  region R1 (`Re w >= |b - 2a|`) and `chi(n) < sqrt(pi (n/2 + 1))` in R2
  (`|Im w| >= |b - 2a|`). Region R3 and the disc are declined. The region is
  decided for every point within the argument's error, at an upper bound of
  `r`.
- **Rounding** is bounded by a running error analysis (Higham, *Accuracy and
  Stability*, sec. 3):
  - each term carries `prod (1 + eps_k) - 1`, where `eps_k` counts `gamma_5`
    for the ratio, `sqrt2 gamma_2` for the complex product, and the error of
    `1/w`;
  - each addition is charged `u |partial sum|`;
  - every prefactor factor is charged: `tgamma` and `1/tgamma`, `pow` with the
    error of `|w|` raised to its exponent, `exp` of the exact high part times
    `(1 + low part)` (`|e^x - 1 - x| <= x^2`), the phase's absolute error
    (atan2, `|M_PI - pi|`, products) as a relative error of `cis`, and the
    products.
- **Inexact parameter differences** (`b - a`, `a - b + 1`, `1 - a`, and a 0F1's
  `b - 1/2`, `2b - 1`) are carried as hi + lo. An inexact Gamma argument costs
  `e^(|psi| |lo|) - 1`, from `log x - 1/x < psi(x) < log x - 1/(2x)` and the
  reflection formula.
- **Acceptance.** The value is returned only when the whole bound is at most
  `256 u |M|` (`u = 2^-53`, so `2.8e-14`); otherwise the dispatcher goes on to
  the series or to arb.
- **The one stated assumption** is libm accuracy on exact inputs: 4 ulp for
  exp, log, pow, sin, cos, atan2, hypot, cosh and sinh, and 16 ulp for
  tgamma. Measured worst cases on this platform against arb, over 300000
  points each, are 3.4 ulp (tgamma), 1.45 (sin, cos) and 0.73 (atan2).

`0F1(; b; z) = e^(-w/2) 1F1(b - 1/2; 2b - 1; w)`, `w = 4 sqrt z`, uses the same
kernel. Its double-double root is bounded from its Newton residual: with
`Re(r conj s0) >= 0`, `|r - s0| <= |R|/|s0|`, and the step errs by at most
`|R|^2/(2|s0|^3)`. `0F1(; 1/2; z) = cosh t` and `0F1(; 3/2; z) = sinh(t)/t`
are certified on their own (64 u): libm's error on cos and sin is relative to
each component, so a value near a zero of the oscillation is either certified
from the tl correction or declined.

`tests/test_sf_machine_hyper.c` (`test_hyper_asym_certified`) checks every
point the kernels accept in a 4000-point sweep (every direction of `z`, `|z|`
from 16 to `2^15`, dyadic parameters) against arb within the certified bound.
The worst errors are 41 u (1F1), 11 u (0F1) and 4 u (the elementary forms).
A 6000-point Mathilda-level sweep at the exact double inputs gives worst errors
of `2.5e-15` (complex 1F1), `9.6e-16` (complex 0F1) and `1.3e-14` (real 0F1,
from the Miller path).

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

### How the numbers were taken

Measured 2026-12-22 on the development Mac (x86-64, 16 threads). The machine was
shared with other agents' test runs (load 6-11), so absolute times are 10-30%
above a quiet machine's, and threaded buffer paths are handicapped most.
Times are in ms; every Mathilda and reference figure is a median of 5 runs, and
each run is itself the harness's minimum of 3.

- **Fairness.** The scalar cells of 277 ran Mathilda and the reference
  INTERLEAVED (before/reference, then after/reference), so both columns saw the
  same load.
- **SciPy / mpmath / sympy** figures are medians of 5 runs taken earlier the
  same night.
- **The reference's vectorised cells** are a single run. A 10^5-point call
  costs it 1-540 s, and five repetitions of every vectorised case would take
  several hours. Every one of them is 100x to 10000x above Mathilda, so no
  measurement noise can change a comparison.
- `x`: that system's check value disagrees (a wrong answer; its time does not
  count).

### Per input class (`benchmarks/277-hypergeometric`, ~20-point sets; vec = one packed 10^5 call)

| case | before | after | reference | SciPy / mpmath / sympy | after / ref | after / SciPy |
|---|---|---|---|---|---|---|
| 0F1 machine real | 0.043 | 0.035 | 0.679 | 0.024 | 0.052 | 1.46 |
| 0F1 machine complex | 0.182 | 0.045 | 1.69 | 0.039 | 0.027 | 1.15 |
| 0F1 30 digits real | 0.524 | 0.532 | 2.56 | 1.58 | 0.208 | 0.34 |
| 0F1 30 digits complex | 0.764 | 0.775 | 5.67 | 2.41 | 0.137 | 0.32 |
| 0F1 100 digits real | 0.903 | 0.922 | 3.77 | 2.28 | 0.245 | 0.40 |
| 0F1 exact -> N[.., 30] | 0.844 | 0.684 | 1.35 | 4.95 | 0.508 | 0.14 |
| 0F1 vec real (10^5) | 29.6 | 3.38 | 6806 | 25.3 | 0.000 | 0.13 |
| 0F1 vec complex (10^5) | 46.8 | 3.58 | 9709 | 59.7 | 0.000 | 0.06 |
| 0F1R machine real | 0.043 | 0.034 | 0.638 | 0.029 | 0.053 | 1.17 |
| 0F1R machine complex | 0.184 | 0.046 | 1.8 | 0.045 | 0.026 | 1.02 |
| 0F1R 30 digits real | 0.553 | 0.567 | 2.69 | 1.73 | 0.211 | 0.33 |
| 0F1R 30 digits complex | 0.793 | 0.812 | 6.29 | 2.63 | 0.129 | 0.31 |
| 0F1R 100 digits real | 0.967 | 0.993 | 3.97 | 2.53 | 0.250 | 0.39 |
| 0F1R exact -> N[.., 30] | 1.03 | 0.826 | 1.27 | 9 | 0.651 | 0.09 |
| 0F1R vec real (10^5) | 29.1 | 3.48 | 1300 | 25.4 | 0.003 | 0.14 |
| 0F1R vec complex (10^5) | 44.9 | 3.52 | 1911 | 58.7 | 0.002 | 0.06 |
| 1F1 machine real | 0.072 | 0.075 | 2.04x | 0.036 | 0.037 | 2.08 |
| 1F1 machine complex | 0.474 | 0.158 | 5.21x | 0.043x | 0.030 | n/a |
| 1F1 30 digits real | 0.933 | 0.953 | 4.92 | 1.97 | 0.194 | 0.48 |
| 1F1 30 digits complex | 1.4 | 1.42 | 12.8 | 3.29 | 0.111 | 0.43 |
| 1F1 100 digits real | 1.86 | 1.91 | 19.9 | 3.25 | 0.096 | 0.59 |
| 1F1 exact -> N[.., 30] | 1.89 | 1.93 | 105 | 6.78 | 0.018 | 0.28 |
| 1F1 vec real (10^5) | 8.72 | 8.45 | 104000 | 21.6 | 0.000 | 0.39 |
| 1F1 vec complex (10^5) | 133 | 123 | 93980 | 135 | 0.001 | 0.91 |
| 1F1R machine real | 0.073 | 0.076 | 2.57x | 0.041 | 0.030 | 1.85 |
| 1F1R machine complex | 0.475 | 0.158 | 5.31x | 0.051x | 0.030 | n/a |
| 1F1R 30 digits real | 0.945 | 0.972 | 5.39 | 2.11 | 0.180 | 0.46 |
| 1F1R 30 digits complex | 1.41 | 1.44 | 12.9 | 3.47 | 0.112 | 0.42 |
| 1F1R 100 digits real | 1.9 | 1.96 | 21.0 | 3.48 | 0.094 | 0.56 |
| 1F1R exact -> N[.., 30] | 2.14 | 2.21 | 1833 | 11.3 | 0.001 | 0.20 |
| 1F1R vec real (10^5) | 8.8 | 8.15 | 34300 | 21.6 | 0.000 | 0.38 |
| 1F1R vec complex (10^5) | 131 | 116 | 85520 | 134 | 0.001 | 0.86 |
| U machine real | 0.085 | 0.089 | 15.5 | 0.166 | 0.006 | 0.54 |
| U machine complex | 0.879 | 0.834 | 28.4 | 13.1 | 0.029 | 0.06 |
| U 30 digits real | 2.52 | 2.59 | 14.1 | 8.74 | 0.183 | 0.30 |
| U 30 digits complex | 3.85 | 4.04 | 31.2 | 16.0 | 0.129 | 0.25 |
| U 100 digits real | 4.35 | 4.45 | 47.6 | 24.2 | 0.093 | 0.18 |
| U exact -> N[.., 30] | 3.38 | 3.46 | 16.8 | n/a | 0.206 | n/a |
| U vec real (10^5) | 1.27 | 1.12 | 776 | 12.9 | 0.001 | 0.09 |
| U vec complex (10^5) | 2.66 | 2.34 | 806 | 5300 | 0.003 | 0.00 |
| 2F1 machine real | 0.035 | 0.036 | 0.623 | 0.031 | 0.058 | 1.16 |
| 2F1 machine complex | 0.077 | 0.078 | 1.71 | 0.043 | 0.046 | 1.81 |
| 2F1 30 digits real | 1.93 | 1.98 | 7.12 | 7.11 | 0.278 | 0.28 |
| 2F1 30 digits complex | 3.43 | 3.5 | 12.0 | 32.8 | 0.291 | 0.11 |
| 2F1 100 digits real | 4.9 | 5 | 14.0 | 26.3 | 0.358 | 0.19 |
| 2F1 exact -> N[.., 30] | 4.24 | 4.36 | 11.5 | 14.6 | 0.380 | 0.30 |
| 2F1 vec real (10^5) | 7.76 | 7.78 | 1644 | 19.0 | 0.005 | 0.41 |
| 2F1 vec complex (10^5) | 53.8 | 50.5 | 4834 | 76.3 | 0.010 | 0.66 |
| 2F1R machine real | 0.036 | 0.036 | 0.694 | 0.037 | 0.052 | 0.97 |
| 2F1R machine complex | 0.078 | 0.079 | 1.5 | 0.048 | 0.053 | 1.65 |
| 2F1R 30 digits real | 1.92 | 1.96 | 6.45 | 7.15 | 0.303 | 0.27 |
| 2F1R 30 digits complex | 3.41 | 3.49 | 13.6 | 32.6 | 0.257 | 0.11 |
| 2F1R 100 digits real | 4.83 | 4.97 | 14.0 | 26.4 | 0.354 | 0.19 |
| 2F1R exact -> N[.., 30] | 4.36 | 4.47 | 16.6 | 22.2 | 0.269 | 0.20 |
| 2F1R vec real (10^5) | 8.63 | 7.68 | 3181 | 19.0 | 0.002 | 0.40 |
| 2F1R vec complex (10^5) | 51.4 | 49.8 | 9303 | 75.3 | 0.005 | 0.66 |
| 3F2 machine real | 6.58 | 4.01 | 36.9 | 10.9 | 0.109 | 0.37 |
| 3F2 machine complex | 11.7 | 10.8 | 284 | 24.8 | 0.038 | 0.43 |
| 3F2 30 digits real | 33.1 | 10.0 | 42.0 | 21.2 | 0.238 | 0.47 |
| 3F2 30 digits complex | 48.9 | 25.2 | 252 | 112 | 0.100 | 0.22 |
| 3F2 100 digits real | 111 | 26.8 | 130 | 86.4 | 0.206 | 0.31 |
| 3F2 exact -> N[.., 30] | 52.3 | 14.5 | 387 | 28.4 | 0.038 | 0.51 |
| 3F2 vec real (10^5) | 16.1 | 13.2 | 25180 | 8925 | 0.001 | 0.00 |
| 3F2 vec complex (10^5) | 54.6 | 50.4 | 536000 | 19220 | 0.000 | 0.00 |
| issue #195 machine | 0.672 | 0.687 | 4.73x | 0.0081x (NaN) | 0.145 | n/a |
| issue #195 30 digits | 0.674 | 0.687 | 4.02x | 0.866 | 0.171 | 0.79 |
| issue #195 exact | 0.851 | 0.874 | 10.9 | 1.32 | 0.080 | 0.66 |

**Against the reference implementation every cell is faster.** The closest are
0F1R exact (0.65), 0F1 exact (0.51), and 2F1 at 30 and 100 digits (0.29-0.36).
Before this round the closest were 3F2 at 100 digits (0.85), 3F2 at 30 digits
(0.80) and 0F1R exact (0.76). Maxima and FriCAS are unchanged from the previous
measurement: they are far slower or wrong everywhere.

### Vectorised (`benchmarks/278-hypergeometric-vectorised`, vs NumPy + scipy.special)

| case | n | packed before / after | NDArray before / after | SciPy | after / SciPy (packed, nd) | reference (packed, 1 run) |
|---|---|---|---|---|---|---|
| 0F1.z | 1e4 | 2.95 / 0.508 | 2.99 / 0.49 | 2.593 | 0.20, 0.19 | 205 |
| 0F1.z | 1e5 | 27.9 / 3.23 | 28.5 / 3.08 | 25.29 | 0.13, 0.12 | 4743 |
| 0F1.z | 1e6 | 319 / 29.1 | 318 / 28.8 | 258.2 | 0.11, 0.11 | - |
| 0F1.zc | 1e4 | 4.49 / 0.536 | 4.52 / 0.503 | 5.821 | 0.09, 0.09 | 324 |
| 0F1.zc | 1e5 | 43.2 / 3.27 | 43.5 / 3.22 | 59.2 | 0.06, 0.05 | 6720 |
| 0F1.zc | 1e6 | 498 / 31.6 | 501 / 30.3 | 614.8 | 0.05, 0.05 | - |
| 0F1.p | 1e4 | 1.93 / 1.73 | 1.86 / 1.74 | 1.767 | 0.98, 0.99 | 89 |
| 0F1.p | 1e5 | 17 / 15.6 | 17.1 / 15.8 | 17.82 | 0.87, 0.89 | 1075 |
| 0F1.p | 1e6 | 188 / 174 | 183 / 179 | 183.4 | 0.95, 0.97 | - |
| 1F1.z | 1e4 | 1.26 / 1.11 | 1.23 / 1.11 | 2.16 | 0.51, 0.51 | 3641 |
| 1F1.z | 1e5 | 7.73 / 6.84 | 9.01 / 8.02 | 21.64 | 0.32, 0.37 | 37580 |
| 1F1.z | 1e6 | 74.5 / 72.2 | 73.5 / 69.2 | 221 | 0.33, 0.31 | - |
| 1F1.zc | 1e4 | 13.1 / 13.3 | 13 / 13.3 | 13.48 | 0.99, 0.99 | 9015 |
| 1F1.zc | 1e5 | 126 / 134 | 128 / 137 | 135.7 | 0.99, 1.01 | 122600 |
| 1F1.zc | 1e6 | 1.31e+03 / 1.4e+03 | 1.31e+03 / 1.4e+03 | 1428 | 0.98, 0.98 | - |
| 1F1.p | 1e4 | 2.74 / 2.64 | 2.8 / 2.65 | 3.12 | 0.85, 0.85 | 98 |
| 1F1.p | 1e5 | 26.7 / 26.2 | 26.9 / 25.5 | 31.68 | 0.83, 0.81 | 1402 |
| 1F1.p | 1e6 | 274 / 267 | 275 / 272 | 330 | 0.81, 0.82 | - |
| U.z | 1e4 | 3.77 / 3.44 | 3.63 / 3.47 | 6.855 | 0.50, 0.51 | 34960 |
| U.z | 1e5 | 35.5 / 35.1 | 36.1 / 35.6 | 69.23 | 0.51, 0.51 | - |
| U.z | 1e6 | 369 / 357 | 371 / 358 | 700.1 | 0.51, 0.51 | - |
| U.zc | 1e4 | 31.6 / 29.9 | 31.8 / 29.6 | 1.381e+04 | 0.00, 0.00 | 71610 |
| U.zc | 1e5 | 339 / 324 | 347 / 334 | nan | n/a | - |
| U.zc | 1e6 | 3.53e+03 / 3.39e+03 | 3.56e+03 / 3.5e+03 | nan | n/a | - |
| U.p | 1e4 | 4.96 / 4.71 | 3.69 / 4.7 | 4.92 | 0.96, 0.96 | 22630 |
| U.p | 1e5 | 39.5 / 39.6 | 38.8 / 39 | 49.16 | 0.81, 0.79 | - |
| U.p | 1e6 | 469 / 456 | 452 / 433 | 514.8 | 0.88, 0.84 | - |
| 2F1.z | 1e4 | 0.835 / 0.915 | 0.808 / 0.892 | 2.387 | 0.38, 0.37 | 827 |
| 2F1.z | 1e5 | 8.27 / 6.83 | 9.07 / 7.32 | 24.05 | 0.28, 0.30 | - |
| 2F1.z | 1e6 | 75.2 / 69 | 74 / 68 | 244.4 | 0.28, 0.28 | - |
| 2F1.zc | 1e4 | 7.54 / 7.53 | 7.41 / 7.88 | 7.764 | 0.97, 1.01 | 2492 |
| 2F1.zc | 1e5 | 80.9 / 79 | 79 / 74.6 | 79 | 1.00, 0.94 | - |
| 2F1.zc | 1e6 | 815 / 775 | 812 / 759 | 813.6 | 0.95, 0.93 | - |
| 2F1.p | 1e4 | 1.62 / 1.6 | 1.62 / 1.56 | 1.427 | 1.12, 1.09 | 406 |
| 2F1.p | 1e5 | 16.4 / 15.9 | 16.4 / 15.8 | 14.47 | 1.10, 1.09 | - |
| 2F1.p | 1e6 | 172 / 157 | 168 / 156 | 148.1 | 1.06, 1.05 | - |

### Remaining gaps, and why

**Against the reference implementation: none.** The closest cell is exact 0F1R
at 0.65 of its time. That cell is dominated by the evaluator building the
closed forms (`Sqrt[2/2001] Sin[Sqrt[4002]]/Sqrt[Pi]`) and the 30-digit arb
values of the unevaluated points, about 20 us each.

**Against SciPy, the small scalar point sets** (0F1 real 1.5x, 0F1 complex
1.15x, 1F1 real 2.1x, 2F1 complex 1.8x, 2F1 real 1.2x, the regularized twins
about the same). For 20 points through `f @@@ pts` the interpreter alone costs
~0.012 ms, half of SciPy's whole set (0.024-0.043 ms). The sets now hold a few
points that still take 3-40 us each:
- 1F1(50.5; 25.5; -75.25), real and complex: a degree-25 terminating Kummer
  series cancelling past 2^45, so arb answers.
- 1F1(10; 20; -50 + i), whose terminating U-expansions cancel past the
  certified budget.
- 0F1(; 21/2 or 9; -30 .. -40), the double-double re-sum.
- 0F1(; 40; -400): Miller's recurrence, since Olver's bound fails there
  (rho ~ 1500 > |w| = 80).

SciPy answers these from plain double formulas: it is wrong on the complex 1F1
set and returns NaN for issue #195. Each of them needs another certified
double regime, not a faster version of an existing one.

**Vectorised against SciPy.**
- 1F1 and 2F1 on the complex grid are at parity (0.94-1.02).
- 2F1 with a varying `a` at z = 0.6 is 1.06-1.12, unchanged by this work. Every
  element then needs its own series (no parameter-hoisted plan), and the
  threaded buffer is what this shared machine handicaps.
- Everything else is at 0.05-0.97 of SciPy. The certified kernels make the 0F1
  grids 8-15x faster than before (0F1 z at 10^6: 319 -> 29 ms; complex 498 ->
  32 ms).

**The real 1F1 asymptotic** (`hy1f1_asym`, DLMF 13.7.2 with the Stokes-line
average) still accepts on an estimate: its least term below 2^-54. On the real
axis one of its two `U`'s lies in Olver's region R3, which the certified kernel
declines, so there is no certified replacement there yet.
