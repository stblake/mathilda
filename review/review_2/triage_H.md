# Triage H: missing or broken builtins (report section 7 and the section 3.5 "Not implemented" list)

Baseline: the v0.7138 binary (main at 672db8ccf); every name below gave `Length[Names[...]] == 0`
or stayed unevaluated there. Commits: `0667a62d2` (h-c1, the new heads), `19e4bec59` (h-c2,
Minimize/Maximize and MinValue family), `a6747054f` (h-c3, transforms and InverseSeries).
Tests: `tests/test_review2_builtins.c` (suite `review2_builtins_tests`), expected values from
definitions and cross-checked against independent formulas (round trips, recurrences, 30-digit
templates), never an external oracle.

| id | item | status | evidence / reason | commit |
|---|---|---|---|---|
| H1 | `IntegerSqrt[16]` unevaluated, no docstring | FIXED | was not registered at all; now `4`, exact for any nonnegative number (`isqrt(Floor[n])`), int64 kernel + Compile | 0667a62d2 |
| H2 | `Roots[x^3-6x^2+11x-6==0,x]` unevaluated | FIXED | `x == 1 \|\| x == 2 \|\| x == 3`; multiplicity kept (`x == -2 \|\| x == 1 \|\| x == 1`); `Roots::poly` for a non-polynomial | 0667a62d2 |
| H3 | `f /* g` parse error | FIXED | parser (ladder 7190, below `@*`), n-ary held form, `RightComposition` builtin (Flat, OneIdentity), evaluator and Compile application, InverseFunction. Printing stays `RightComposition[f, g]`, the same FullForm-style printing `Composition` already has (operator printing is agent E's area) | 0667a62d2 |
| H4 | StirlingS1, StirlingS2, CatalanNumber, Subfactorial, IntegerReverse, CarmichaelLambda, PerfectNumberQ, DivisorSum, CompositeQ | FIXED | `src/numbertheory/combinatorial.c`; int64 kernels (`src/ndinteger.c`) shared by scalar / packed / NDArray / Compile; new generic `KERN_II` opcode; `compile_coverage.py` reports all seven integer heads lowering scalar and array | 0667a62d2 |
| H5 | Nand, Nor, Xnor, TautologyQ, SatisfiableQ, BooleanMinimize, BooleanTable | FIXED | `src/logic.c`; bit-parallel truth table; exact minimal DNF | 0667a62d2 |
| H6 | Assert, FoldPair, FoldWhile, BlockMap, SequenceReplace, SequenceCases | FIXED | `src/funcutil.c` (+ FoldPairList, FoldWhileList, SequencePosition); Assert through mth_message | 0667a62d2 |
| H7 | StringTemplate (+ TemplateApply), TextString, PrintableASCIIQ, BaseForm, DateString | FIXED | `src/strings/stringtemplate.c`, `src/print.c` (BaseForm prints `b^^digits`, a one-line form), `src/datestring.c`. Not done inside StringTemplate: `<* *>` template expressions | 0667a62d2 |
| H8 | BinCounts, GeometricMean, HarmonicMean, VectorAngle | FIXED | `src/stats/means_extra.c`; Geometric/HarmonicMean on AWARE (buffer through Log/Mean), compile lowering recorded on BASELINE; BinCounts[data] (automatic bins) not implemented | 0667a62d2 |
| H9 | Haversine, Gudermannian | FIXED | `src/special_functions/sf_extra.c` (+ InverseHaversine, InverseGudermannian); double kernels, Compile, WorkingPrecision rows | 0667a62d2 |
| H10 | DawsonF, GammaRegularized, Hypergeometric2F1Regularized, EllipticNomeQ, InverseEllipticNomeQ, KleinInvariantJ, DedekindEta | FIXED | same file; real+complex kernels, templates for MPFR/exact; KleinInvariantJ and DedekindEta exempt from the precision pass (domain Im tau > 0), reason in `tools/compile_coverage.py` | 0667a62d2 |
| H11 | SphericalHarmonicY, ClebschGordan | FIXED | explicit trig form (integer l) / exact Racah formula; no kernels (spins; the Y value is elementary and threads through Sin/Cos kernels) -- documented | 0667a62d2 |
| H12 | `Minimize[Exp[x]+Exp[-x],x]`, `Maximize[Sin[x],x]` unevaluated | FIXED | `{2, {x -> 0}}`, `{1, {x -> Pi/2}}`; new stage for continuous elementary univariate objectives (periodic families, numerically confirmed limits, 4001-sample check) | 19e4bec59 |
| H13 | MinValue (and MaxValue, ArgMin, ArgMax) | FIXED | wrappers over Minimize/Maximize | 19e4bec59 |
| H14 | InverseLaplaceTransform, FourierTransform | FIXED (partial coverage, documented) | rational F by residues + E^(-a s) shifts; Fourier via Integrate with FourierParameters {0,1}; no table of non-rational pairs, no distributions | a6747054f |
| H15 | InverseSeries | FIXED | series reversion, any expansion point with a1 != 0 | a6747054f |
| H16 | MathieuCharacteristicExponent | NOT FIXED (out of scope) | assigned to agent F | -- |

## Found while working (outside scope, for the owners)

- **Limit sign error (calculus, agent C):** `Limit[x Exp[-x], x -> -Infinity]` gives `Infinity`
  (true value `-Infinity`), and `Limit[-x Exp[-x], x -> -Infinity]` gives `-Infinity`. The new
  Minimize stage confirms every limit numerically, so it declines on these instead of answering
  wrongly (`Maximize[x Exp[-x], x]` stays unevaluated until Limit is fixed).
- **Solve over Reals returns complex families:** `Solve[Sinh[x - 1] == 0, x, Reals]` gives
  `x -> 1 + I Pi + 2 I Pi C[1]` and `x -> 1 + 2 I Pi C[1]`, which are not real solutions; the
  Minimize stage filters them.
- **Simplify undoes trig forms:** `Simplify[ExpToTrig[ComplexExpand[...]]]` turns
  `Cos[2 t]/E^t - Sin[2 t]/(2 E^t)` back into complex exponentials.
- `Coefficient[Expand[FactorialPower[x, 40]], x, 20]` is `0` (FactorialPower is not expanded for
  large k), so it cannot stand in for a polynomial there.

## Verification

- `make check-c99`, `check-messages`, `check-tc-unwind`, `check-packed-aware`: OK.
  `tools/compile_coverage.py --only <new heads>` reports every integer and special-function kernel
  head compiling at scalar and array shape; the `--precision` pass lowers all new special
  functions except the two documented exemptions.
- `review2_builtins_tests`: all checks pass.
- Unit tier (`ctest -LE nightly`, run in three chunks because the runs were killed externally,
  load 120-470): one real failure, `compile_coverage_tests` (CatalanNumber, Subfactorial,
  SphericalHarmonicY newly in the NumericFunction audit), fixed in 766f9464d. The rest were
  timeouts or flakes that pass when run alone at low load: alg_curves_modp, alg_curves_tuitman,
  zero_test, image, expand_internal_overflow, parallelmixedspecial, integrate_gr132_poles,
  bronstein_nf (SIGALRM 120 s; image_tests used 61 s of CPU in 121 s of wall time), and
  dsolve_tests (the 6 s TimeConstrained guard; passes alone). Lean suites skipped (no Lean).
