# Verification of indefinite `Integrate` answers

Which antiderivatives the Automatic `Integrate` cascade differentiates back
before returning them, with which test, and what happens when the test fails
or cannot decide. Code: `src/calculus/integrate.c` (`integrate_verify_stage`,
`integrate_verify_rewrite`, `iv_residual_verdict`); counters:
``Integrate`VerificationStats[]``.

## The statement

> For an algebraic integrand f, every antiderivative F that `Integrate[f, x]`
> returns under the default `Method -> Automatic` has been differentiated and
> compared with f before it is returned (an answer the Linearity stage assembles
> from term-by-term integrals: each term, against its own integrand). The comparison is exact (a zero test of
> D[F, x] - f) for every stage except three: the two table lookups (`CRCTable`,
> `GRTable`) and Roach's Meijer-G stage after its exact test ran out of time,
> which compare D[F, x] with f numerically at sample points. The final
> normalisation that every answer goes through is itself checked: it is kept
> only if D[F_normalised - F, x] is shown to be zero, and is undone otherwise.
> No answer is returned whose check returned a decisive "not zero".

"A zero test" means `zero_test_decide`, the engine behind `PossibleZeroQ`:
rational normalisation, then a numeric precision ladder and a Schwartz-Zippel
identity test at random complex points (`src/zero_test.h`). It answers TRUE,
FALSE or UNKNOWN. `PossibleZeroQ` reports UNKNOWN as `True`. Every stage that
uses `PossibleZeroQ` therefore accepts an undecided answer, and the checks added
here do the same for stage answers (see "Inconclusive" below).

## The verdict

For a residual R that must vanish identically (`iv_residual_verdict`):

| verdict | condition |
|---|---|
| Pass | `zero_test_decide[R]` is TRUE |
| PassPowerExpand | otherwise `zero_test_decide[PowerExpand[R]]` is TRUE: the principal-branch convention (free symbols positive), the same second pass `rt_answer_verified` gives the Risch stages |
| Inconclusive | neither is TRUE, and at least one is UNKNOWN |
| Fail | both are FALSE |

## Stages 02-06 and the Chebychev answers

The substitution stages are correct by construction and were never
differentiated back: 02 BronsteinRational, 03 LinearRadicals, 04
QuadraticRadicals, 05 LinearRatioRadicals, 06 ChebychevAlgebraic (both of its
cascade slots: the strict binomial form and the general form after
DerivativeDivides), and the Chebychev 2F1 of a non-elementary binomial
(`try_binomial_special`, counted in the 18 ParallelMixedSpecial row because it
competes with a PMS elliptic pencil there). Each answer is now checked by
`integrate_verify_stage` with R = D[F, x] - f, f the integrand the stage was
given. The 2F1 is checked in its named form (the `EllipticF`/`EllipticE`
expression `FunctionExpand` gives) and, if that fails, again as the bare 2F1:
the named form is not always the same function on the cut of the 2F1 (see
"Bugs found").

- **Fail** is a bug in the stage. The answer is dropped, the stage declines,
  and the cascade continues with the next stage. The failure is counted in
  ``Integrate`VerificationStats[]`` and, under `MATHILDA_INTEGRATE_PROFILE=1`,
  printed to stderr with the integrand. It is never a user message.
- **Inconclusive** is accepted. It is what `PossibleZeroQ[D[F, x] - f]` calls
  `True`, the verifier policy of every other exact stage, and these stages are
  correct by construction. On the shootout corpus no stage answer was
  inconclusive.
- **Skipped**: an inexact integrand or answer (the inexact path rationalises
  first, so this is rare), and any check nested inside another check.

## The final normalisation

`intsimp_finalize` rewrites every closed answer by identities: x-free powers
(`(1/a)^(1/3) -> a^(-1/3)`, under the convention that parameters are positive),
recombination of the algebraic part, the real branch of `ArcTanh`, sign and
argument tidying of inverse-trig kernels, merging the coefficients of a shared
kernel, `E^(a + c Log[b]) -> E^a b^c`. It is checked as an identity between the
answer before (F) and after (G) it (`integrate_verify_rewrite`), cheapest test
first:

1. G and F are structurally equal: nothing to check (most answers).
2. G - F is free of x: a constant, Pass.
3. G - F with every transcendental kernel (a subexpression in x not built by
   `+`, `*` and powers with x-free exponents: `Log`, `ArcTan`, `EllipticE`,
   `E^x`, ...) replaced by an independent symbol has a TRUE zero test: Pass. A
   rewrite that is an exact identity (recombination, merged coefficients, x-free
   powers) passes here without differentiating its kernels.
4. Otherwise the verdict on R = D[G - F, x].

The evaluator cancels every summand the rewrite left alone, so G - F holds only
the changed terms. Pass and PassPowerExpand keep G. Inconclusive and Fail return
F, which the stage already verified. The rewrite is cosmetic, so an uncertain one
is never worth keeping.

The rewrite check runs for every method, pinned ones included: it guards
`intsimp_finalize`, not the cascade.

## The other stages (algebraic integrands)

What every other stage that can answer an algebraic integrand checks, as of
2026-12-20:

| stage | check |
|---|---|
| 08a Bertrand, 08a+ GeneralisedGunther (and its held answer), 08b/16a/18b/17b Trager | `PossibleZeroQ` on D[F, x] - f, and again on every presentation pass (`trager/Pipeline.m` `antiderivativeQ`, `bertrand/Pipeline.m`, `gunther/GeneralisedGunther.m`) |
| 08c Bronstein | `PossibleZeroQ`, or an exact per-component identity (`bronstein/Pipeline.m`) |
| 09 Linearity | none on the sum: each term is a recursive `Integrate`, checked at its own level |
| 12 DerivativeDivides | `PossibleZeroQ` (`integrate_derivdivides.c`) |
| 13 RischTranscendental, 08d RischEarly, 15c ExpRewrite | `rt_answer_verified` (zero test, then its `PowerExpand`); a radical of x declines these |
| 16 ParallelMixedTower | `PossibleZeroQ` with x complex and a unit in {+-1, +-I}; a timeout of `$ParallelMixedVerifyBudget` declines |
| 17 GeneralisedGoursat | an identity in Q(t)[y]/(y^n - R), else `PossibleZeroQ` (`goursat/Verify.m`); a timeout declines |
| 18 ParallelMixedSpecial | numeric samples and `PossibleZeroQ` with x complex (`ComplexSoundQ`) |
| 19 Roach | `PossibleZeroQ` under a 5 s budget; on timeout, numeric samples |
| 14 CRCTable, 20 GRTable | numeric samples on the real line, parameters positive |

Stages that do not answer algebraic integrands (Undefined, UnitStep, the
elliptic-trig and sawtooth recognisers, Fresnel, GammaPower, LinearArgSubst,
Weierstrass, PolyLog, Holonomic, BesselHypergeometric, LogByParts,
SpecialByParts) are outside the statement.

Two further points qualify "every answer". Trager's `ParamRadicals` route keeps an
answer whose check over the parameters times out, relying on the check it passed
over Q(kappa). An answer for an integrand with decimal numbers is computed
exactly, checked, and numericalised afterwards; the numerical form is not
checked again.

## Inconclusive: the choice

A check that cannot decide must neither turn a correct answer into an
unevaluated integral nor let a wrong one through. The two places differ:

- A stage answer comes from an algorithm that is correct by construction, and
  the cascade has no other verifier to offer: an undecided check keeps it,
  exactly as `PossibleZeroQ` would. Only a decided FALSE (on both the plain and
  the PowerExpand residual) is treated as a bug.
- A normalisation is optional: the verified answer before it is always
  available. An undecided check returns that answer.

In both places a decided FALSE never reaches the user.

## Cost

The checks are budget-free. On the 985 rational and algebraic integrands of the
integration shootout (`benchmarks/256-integration-shootout/corpus.tsv`, classes
R, A, M, B), the final run spent 2.3 s in checks out of 1502 s of integration
(0.15 %): 1.2 s on 459 answers of stages 02-06, 0.6 s on 63 binomial
special-function answers, and 0.5 s on 57 rewrites. That is a few milliseconds
per answer, at most a few tens; a rational answer of stage 02 costs about
0.5 ms.

On the push tier of the integration family (`ctest -L integrate-family -LE
nightly`, 266 suites), each suite was run with the library before and after the
change back to back. The 264 suites that pass under both took 3940 CPU s before
and 3853 CPU s after (-2.2 %). That is within the noise of a shared machine: no
suite moved by more than its run-to-run spread, checked by re-running the largest
mover.

The kernel abstraction (step 3) brings the most expensive rewrite check seen,
on a Trager answer with merged `EllipticE` coefficients
(`x^3 (1 + x^3)^(3/2)/(x - 2)`, 457 leaves), from 0.78 s to 0.10 s. The largest
answers in the corpus, Bronstein's 3800-4400-leaf answers to the `constk` and
`logxy` families, cost nothing: the normalisation leaves them unchanged, so step
1 settles them.

## Bugs found

The first corpus run under the check found two answers that failed it, both
from 04 QuadraticRadicals, both `Indeterminate` (with `Power::infy` and
`Infinity::indet`), and both returned by the Automatic cascade before the check
existed:

```
(4 - 27 x + 16 x^2 + 12 x^3 - 8 s - 2 x s + 12 x^2 s + 6 r + 4 x r + 4 r^(3/2))/(3 s + 2 x s + 2 r),
    r = 3 - x + 3 x^2, s = Sqrt[r]
(-1 - 2 x - s)/(-1 + 2 x + 2 x^2 - s + x s),  s = Sqrt[-1 + 2 x + 2 x^2]
```

The Euler substitution writes Sqrt[a] for an irrational a as an opaque symbol
sq, so that the rational integrator sees a rational function over Q. The
u-antiderivative is then correct for a generic sq, but not at sq^2 = a. In the
second case it divides by Sqrt[-128 + 96 sq^4 - 32 sq^6], which is 0 at
sq = Sqrt[2]. The stage now makes that substitution quietly (hidden from
`Check[]` as well) and declines on an `Indeterminate` or infinite value. The
cascade then answers `2 x s - 4 Log[3 + 2 x + 2 s]` and
`-Log[3 x^2 + (2 x - 2) s]/2`, which the check verifies.

The second corpus run found one more, in the binomial special-function answer:
`Integrate[(2 x^4 - 1)^(1/4), x]` was

```
x (2 x^4 - 1)^(1/4) (((1 - 2 x^4)^(3/4) Sqrt[-1/(2 x^4 - 1)])/2
    + EllipticF[ArcSin[(2 x^4/(2 x^4 - 1))^(1/4)], -1]/(2 (1 - 2 x^4)^(1/4) (1 + 1/(2 x^4 - 1))^(1/4)))
  / (1 - 2 x^4)^(1/4)
```

and D[F, x] - f is -4.72 at x = 2, wrong for every real x > 2^(-1/4). The
Chebychev 2F1, x (2 x^4 - 1)^(1/4) (1 - 2 x^4)^(-1/4) 2F1(-1/4, 1/4; 5/4; 2 x^4),
is right. The fault is the named form: `FunctionExpand` writes
2F1(-1/4, 1/4; 5/4; z) as an `EllipticF` expression that agrees with it off the
real axis but not on the cut z > 1 (at z = 2 they differ by 0.954 + 0.954 I).
The named answer now fails the check, and the bare 2F1 is returned.
`FunctionExpand` itself is unchanged; the identity it applies holds only off the
cut.
