# The canonical form Solve and Reduce dispatch on

**Module:** `src/solve/solve_canon.{c,h}`. **Audit:** `tools/solve_form_invariance.m`
(`make check-solve-invariance`).

## 1. The problem

Three issues in a row had one cause: Solve's answer depended on how an
equivalent input was *written*.

- #258: `(1 + Erf[s])/2 == 1/4` stayed unevaluated while `1/2 + Erf[s]/2 == 1/4`
  solved.
- #254: the answer depended on the order of the equations.
- v0.7495: Reduce's periodic-region code read only one spelling of Solve's
  integer families.

Each was patched where it surfaced. Solve dispatches by *pattern*: a specialist
recognises a shape (a single variable term, a sum of logarithms, a polynomial in
`E^x`, a literal product), and an equivalent spelling of the same equation
misses the pattern. The cure is to fix the spelling before dispatch. Every
equation is rewritten into one canonical spelling, so equivalent inputs reach the
same specialist.

## 2. The audit (Phase 1)

`tools/solve_form_invariance.m` is a metamorphic test, run by `./Mathilda -file`
with no external oracle. Each case of its corpus (172 cases: polynomial,
rational, radical, exp/log, trig/hyperbolic, special functions, parametric,
systems, Integers/Reals domains, Reduce equations and inequalities; drawn from
the test suites, the documented examples and new cases) is rewritten into
equivalent spellings:

- sides swapped; everything on one side, or on the other;
- `Expand`, `ExpandAll`, `Factor`, `Together`, `Apart`, `Simplify` and `Collect`
  applied;
- scaled by `3`, `1/7`, `-2` (the relation flipped), and the irrational
  `2 + Sqrt[3]`;
- nested in an affine layer (`(d + 5)/2 == 5/2`, `3 (2 (d/6 + 1) - 1) == 3`);
- shifted by `1` and by `Pi`;
- divided by the right side;
- `TrigToExp` and `TrigExpand` applied;
- for systems: the equations reversed and rotated, `List` against `And`, the
  variables reversed, and each rewriting applied to every equation;
- a domain argument replaced by `Element` conditions.

Each rewriting is then solved, and its answer is compared with the base answer
mathematically:

- **Solve.** Each answer becomes a cloud of numeric points:
  - free parameters and unbound variables take fixed rational values, and the
    generated `C[k]` range over `-2..2`;
  - each `ConditionalExpression` is decided at the point.

  Then:
  - each point must satisfy the original equations;
  - each point must lie in the problem's domain;
  - each point must be a point of the other answer, searched with `C[k]` over a
    wider window, so a shifted family still matches.
- **Reduce.** Both formulas are evaluated at a common set of sample points: the
  boundary and isolated points of either formula, their neighbours, and fixed
  interior points.

Categories: `UNEVAL`/`UNEVALBASE` (one spelling answered, the other did not),
`TIMEOUT`, `MISSING`/`EXTRA` (a point of one answer absent from the other),
`UNSOUND` (an answer point that fails the equations or the domain), `DIFFER`
(Reduce).

### Catalogue (before the canonical form)

On the first 135 cases there were 88 divergences: UNEVAL 77, EXTRA 5, MISSING 4,
and 2 base cases that no spelling answered. Each class, with its root cause in
the v0.7507 code:

| # | Class | Example | Root cause |
|---|-------|---------|------------|
| 1 | Constant scale | `(2 + Sqrt[3]) (x^2 + y^2) == 25 (2 + Sqrt[3])` and 12 other systems unevaluated; `x/(x-1) == 2/(x-1)` scaled kept the pole `x == 1`; over the Integers it lost roots; over the Reals it lost the sum-of-squares split | No equation was normalised by its variable-free scale. The Gröbner and linear-system parsers (`solvenlsys.c`, `solvelinsys.c`) reject algebraic coefficients. The quadratic formula over `Q(Sqrt[3])` never cancels, so the pole test misses its root. The Reals sum-of-squares test (`solve.c`) read the raw `lhs - rhs`. |
| 2 | Affine layer over a sum | `3 (Log[x] + Log[1 + x]) == 3 Log[6]`, `(2 + (1 + 2^x)/3)/2 == 5/2`, `(5 - E^(-x) + x)/2 == 5/2` | `peel_affine_layers` (`solveinv.c:1292`) distributed a coefficient only when the variable sat in a single summand. The log fuse, the Reals exponential path and the Lambert peel read only top-level sums. |
| 3 | One kernel, factored | `(E^x - 1) (E^x - 2) == 0` gave principal values only, while `E^(2 x) - 3 E^x + 2 == 0` gave the families; the same held for `(Sin[x] - 1) (2 Sin[x] + 1)` | `solve_zero_product` (`solve.c:1730`) runs before the polynomial-in-kernel path and takes principal values. The reference gives the families whenever the factors share one kernel. |
| 4 | Several kernels, expanded | `y^2 Cos[y] - Cos[y] == 0` and `2 x^a - 3 x^(1 + a) == 0` unevaluated; their factored forms solved | The zero-product split saw only a literal `Times` residual (`solve.c:1733`). |
| 5 | Exponential generator | the `TrigToExp` spellings (`E^(I x)`, `E^(-I x)`), `E^(x/2)` against `E^x`, `2^x` | `try_exp_kernel` (`solvetrig.c:461`) accepted only `E^(n x)` with an integer `n`. |
| 6 | Removable pole | `TrigExpand` of `Sec[x + y] - Tan[x + y] == 0` returned the poles `y == Pi/2 - x` | `Together` cancelled the pole. The trig-pair pole gate (`solvetrigpair.c:156`) tested only the primary trig leaves, never the denominator as a whole. The `TrigToExp` path kept no exclusions. |
| 7 | Element against domain | `E^x == 5 && Element[x, Reals]` and every Reduce case with an `Element` condition: 35 entries | `solve_element_domain` (`solve.c:1417`) handled `Integers` only, and Reduce had no such step. |
| - | Capability gaps (not form) | `Reduce[a x > 1 && a > 0, x, Reals]`, `Reduce[x^2 < a, x, Reals]` | Unevaluated in every spelling. |

Extending the audit found one more message bug. `Simplify`'s log-fuse
positivity test compared a complex literal with 0 (`symbols_all_real` in
`simp_log.c` accepted `Complex[-1, 1]`), so `Greater::nord` leaked from every
`TrigToExp` root.

## 3. The canonical form

For an equation `lhs == rhs` in the variables `V`, let `R = lhs - rhs`.

1. **Affine flattening.** Write `R` as a sum of terms `c t`. Each `c` is free of
   `V`. Each `t` is a product of `V`-dependent factors, or `1`. A term
   `c (p + q + ...)` with a single `V`-dependent factor is distributed, at every
   depth. Terms with equal `t` are merged, and zero coefficients dropped. A `t`
   with several `V`-dependent factors (`x Sin[x]`, `(x - 1) (x - 2)`) is kept
   whole.
2. **Kernel analysis.** A *kernel* is a maximal `V`-dependent subexpression that
   is not a sum, a product, or an integer power of a `V`-dependent base. Two
   kinds are merged into one exponential generator:
   - Exponentials `b^e` (base free of `V`) are read as `E^(e Log[b])`, and those
     whose `V`-dependent exponent parts are rational multiples of each other
     form one generator.
   - Circular and hyperbolic functions of `g` join the generator `E^(I g)` or
     `E^g`, since they are rational functions of it under `TrigToExp`.

   `R` then falls into one of three classes:
   - *POLY*: only the variables themselves occur;
   - *SINGLE*: exactly one non-variable kernel, or one generator;
   - *MULTI*: anything else.
3. **Kernel expansion (SINGLE).** When `R` is a polynomial in its single kernel,
   every `t` that holds a sum outside the kernel is expanded. A factored
   polynomial in `E^x`, `Sin[x]` or `Erf[s]` becomes the expanded one, which the
   polynomial-in-kernel path solves as a polynomial and inverts with the full
   families.
4. **Factor split (MULTI).** `Factor` reads each kernel as an indeterminate. If
   it splits `R` into two or more factors that can vanish, `R` becomes the
   product of its `V`-dependent factors. So `y^2 Cos[y] - Cos[y]` and
   `(y^2 - 1) Cos[y]` both reach the zero-product split. A factor `b^u` with a
   `V`-free base never vanishes and does not count toward the two.
5. **Scale normalisation.** With a single variable term `c1 t` the spelling is
   the isolated `t == -c0/c1` (`Sin[x] == 1/2`, `Sinh[x] == 1/a`), the shape
   the inverse-function peels and the Reals parameter conditions read.
   Otherwise the pivot is the term whose `t` comes first in canonical order,
   and every coefficient is divided by its coefficient. The
   ratios `r_i` do not depend on a constant scale of the equation.
   - If every `r_i` is rational, the coefficients become the primitive integer
     vector with a positive pivot.
   - If every `r_i` is a number but not every one is rational (`Sqrt[2]`,
     `Log[6]`), the pivot coefficient becomes 1:
     `(Log[x] + Log[1 + x])/Log[6] == 1` is `Log[x] + Log[1 + x] - Log[6]`.
   - If some `r_i` involves a parameter, only two things are divided out:
     the non-numeric factors that every coefficient shares, and the rational
     content (the GCD of the coefficients' numeric factors, with the sign of
     the pivot's). `(2 + Sqrt[3]) (a x + b)` loses `2 + Sqrt[3]`,
     `3 (x + y) == 3 a` becomes `x + y == a`, and both `a x^2 + b x + c` and
     `3 Log[t] - Log[t^3 - x] == C[1]` keep their spelling. Clearing
     parametric denominators would rewrite a user's parametric equation into
     a larger one, and the answers with it: a characteristic system of DSolve
     came back with an uncancelled factor that blew up its verifier.
6. The result is spelled `sum_{t_i != 1} c_i t_i == -c_0`, which keeps the
   familiar `f(x) == c` shape (`reduce_reals_rhs_assumption` reads the sides).

Inequality constraints in Solve get steps 1 and 5 with a nonzero numeric
pivot of known sign (the relation flipped for a negative one): `3 n > 0` is
`n > 0`. A list that mixes equations with other relations is their
conjunction (a nested list is left alone, as the reference leaves
`Solve[{{x^2 == 4, x < 0}}, x]` unevaluated).

A POLY residual is neither expanded nor factored. The polynomial specialist
factorises it itself, and expanding `(x + 1)^50` would only cost time.

### Element conditions

`solve_canon_element_domain` turns the conjuncts `Element[v, D]` into a domain
argument when they cover every variable with one domain `D`:

- **Integers, Complexes:** always.
- **Reals:** only when the statement is *real-closed*: every function value is
  real at real arguments, and every variable-free part is a real number. The
  Reals domain also makes function values and parameters real, so it means the
  same thing only then. `x^(1/3) == -1 && x ∈ Reals` has no solution, while the
  Reals domain reads the real cube root.
- **Otherwise:**
  - Solve solves over the Complexes and keeps the solutions whose values are
    provably real. It collapses families first and leaves the call unevaluated
    when a value's reality is undecided.
  - Reduce maps a pure-inequality statement without `Abs`/`Re`/`Im`/`Arg` to the
    Reals domain, since an inequality compares real quantities. It filters a
    Complexes disjunction of points by reality.

### Where it runs

- **Solve** (`solve.c`): on the working statement, after the compound-variable
  substitution and rationalisation, and before every pre-pass and specialist.
  Each equation of a system or of a mixed relation list is rewritten. Not under
  `Modulus`, where dividing by a rational is not an identity. The Element step
  runs at the router's entry. The Reals sum-of-squares test reads the canonical
  residual.
- **The inverse-function driver** (`solveinv.c`): the affine flattening alone
  (`solve_canon_flatten`) replaces `peel_affine_layers`. It also covers an
  inner equation that re-enters the driver under an invertible head without
  passing through Solve.
- **Reduce** (`reduce.c`): the Element step at the entry. Reduce's own
  algorithms (CAD, the univariate engines) already canonicalise; the audit
  found no other Reduce divergence.
- **NSolve**'s symbolic fallback calls `Solve` through the evaluator, so it
  inherits the form.

The specialists themselves were generalised where the canonical form exposed a
shape they could not read:

- `try_exp_kernel` (`solvetrig.c`) solves any rational function of one
  exponential generator, excluding the roots of the denominators taken *before*
  `Together`, which cancels removable poles.
- The `TrigToExp` path and the trig-pair pole gate exclude poles the same way.
- In a zero-product split (principal values), a factor that is a rational
  function of one exponential generator takes the principal `Log` of each root
  (`solvetrig_solve_exp_principal`).

## 4. Why it is well defined

- **Invariance.** Every rewriting of §2 changes `R` only by:
  - a nonzero variable-free factor, which step 5 removes because the ratios are
    unchanged;
  - the distribution or factoring of variable-free coefficients, which step 1
    removes because the terms are the same;
  - the expansion or factorisation of a polynomial in one kernel, which step 3
    removes because the expanded monomials are the same;
  - for a MULTI residual, the expansion of a product, which step 4 removes
    because `Factor` is canonical up to a unit absorbed by step 5;
  - a swap of the sides, which is a factor of `-1`.

  Reordering equations and conjuncts is handled where it matters: the
  elimination pivot is ranked by difficulty (#254).
- **Idempotence.** The canonical spelling is a fixed point of steps 1–5:
  - its terms are its own terms;
  - its pivot ratio is 1;
  - its coefficients are primitive, or their denominators are already cleared;
  - a SINGLE polynomial has no outer sum left;
  - `Factor` of a product of irreducible factors returns it.

## 5. Soundness

- Steps 1–3 are identities of `R`.
- Step 4 replaces `R` by `R/c` for its variable-free content `c`, which is
  nonzero because the factored `R` is not identically zero. Denominators and
  never-vanishing factors are kept, so no pole is added.
- Step 5 divides by a nonzero variable-free quantity:
  - with rational or numeric ratios, by the pivot coefficient, a nonzero
    number;
  - with parametric ratios, by factors common to every coefficient;
  - in the isolated spelling `t == -c0/c1`, by `c1`. When `c1` is symbolic,
    this is the generic reading. Solve's answers are generic solutions, so a
    parameter value that makes `c1` vanish is already outside them (as in
    `a x == b`, which gives `x -> b/a`).

  With `generic` false (Reduce's use), only a nonzero numeric scale is
  divided out.
- The specialists' exclusions keep poles out. A root of the `u`-equation at
  which an input denominator vanishes is dropped, even when `Together`
  cancelled that denominator.
- A pole shared by both sides vanishes already in `lhs - rhs`, before any
  specialist sees it. `solve_canon_keep_poles` runs first, in Solve, Reduce and
  NSolve, and keeps every singular base the subtraction cancelled as `b != 0`.

## 6. Cost

- **Per equation:**
  - one linear pass over `R`;
  - one `Together` per coefficient ratio, skipped when every coefficient is
    already a rational number, as in every integer polynomial;
  - one `LCM`/`GCD`, or a `NumericQ` test per ratio.
- **Only when the residual is SINGLE with an outer sum:** one `Expand`, whose
  size is that of the input polynomial in the kernel.
- **Only when the residual is MULTI:** one `Factor`.

Nothing is expanded in the variables themselves. On the audit corpus (2323
solver calls, 172 cases), the solvers spend 1.17 s in total with the
canonical form against 1.11 s on v0.7507 for the same calls (+5%). The new
build also answers about 130 calls that used to stay unevaluated, which
accounts for part of the difference. The per-call overhead on a plain
polynomial (`x^2 - 5 x + 6 == 0`, every coefficient rational) is one
flattening pass and one `LCM`/`GCD`.

## 7. What remains

The audit's `$sfiBaseline` lists every remaining divergence with its reason
(7 on 172 cases; the same corpus gives 138 on v0.7507):

- `Element[x, Reals]` with a free parameter (3): the parameter stays complex
  under `Element`, and the reality of the answer depends on it.
- A principal-value convention (1): `x Sin[x] == 0` keeps `ArcSin`'s branch,
  while its exponential spelling keeps `Log`'s branch of each generator root.
- An undecided Integers membership (1): `E^(-I x)/2 + E^(I x)/2 == Cos[2]`. The
  polynomial solver does not factor over the transcendental coefficient field.
- Two Reduce capability gaps that are not form dependences.
