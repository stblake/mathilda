# Solutions of Equations

The equation solver and its supporting machinery: `Solve`, `Reduce`, the quantifier family (`Exists`, `ForAll`, `Resolve`), and `SolveAlways`, the algebraic-number representation `Root` and its radical conversion `ToRadicals`, and the cubic/quartic closed-form helpers (`Cubics`, `Quartics`). Related options documented elsewhere include `GeneratedParameters`, `InverseFunctions`, `VerifySolutions`, and `Eliminate`.

## Solve

**Canonical form (form invariance; `src/solve/solve_canon.c`,
[`docs/design/solve_canonical_form.md`](../../design/solve_canonical_form.md)).**
Every equation goes through one canonical spelling before any specialist sees
it, so equivalent inputs get the same answer:
- **The residual.** `lhs - rhs` is flattened into terms `c t`, with every
  constant coefficient distributed over every sum it multiplies, at any depth.
- **One kernel.** A polynomial in one kernel is expanded. Here `E^(x/2)`,
  `E^x`, `E^(-I x)`, `Sin[x]` and `Cos[2 x]` all count as one exponential
  generator.
- **Several kernels.** The residual is factored over its kernels.
- **The scale.** The variable-free scale is divided out, and one variable term
  is isolated (`t == -c0/c1`).

What this means for the answers:
- **Constant scales.** `3 (Log[x] + Log[1 + x]) == 3 Log[6]`,
  `(Log[x] + Log[1 + x])/Log[6] == 1` and
  `(2 + Sqrt[3]) (x^2 + y^2) == 25 (2 + Sqrt[3])` (in a system) solve like
  their unscaled forms.
- **One kernel, factored.** `(E^x - 1) (E^x - 2) == 0` gives the families
  `2 I Pi C[1]` and `Log[2] + 2 I Pi C[1]`, like `E^(2 x) - 3 E^x + 2 == 0`.
  The zero-product split, with principal values, is kept for factors in
  different kernels (`x Sin[x] == 0`).
- **Several kernels, expanded.** `y^2 Cos[y] - Cos[y] == 0` gives `-1, 1, -Pi/2,
  Pi/2`, like `(y^2 - 1) Cos[y] == 0`.
- **Constraints.** Inequality constraints are scaled the same way: `3 n > 0` is
  `n > 0`. A list that mixes equations with other relations is their
  conjunction.

`make check-solve-invariance` (`tools/solve_form_invariance.m`) audits this
with about 2300 equivalent-form pairs and keeps a ratchet of the explained
exceptions.

**Element conditions as the domain.** `Element[v, D]` conjuncts that name every
variable act as the domain argument:
- **Integers and Complexes:** always.
- **Reals:** when every value of the statement is real at real arguments.
  `Solve[E^x == 5 && Element[x, Reals], x]` is `{{x -> Log[5]}}`.
- **Otherwise** (`Log`, `Sqrt`, ...), the Complexes answer is restricted to its
  provably real solutions:
  - `Solve[Sqrt[x - 1] == 2 && Element[x, Reals], x]` is `{{x -> 5}}`;
  - `Solve[Log[x] == I Pi && Element[x, Reals], x]` is `{{x -> -1}}`, which the
    Reals domain would exclude;
  - `Solve[x^(1/3) == -1 && Element[x, Reals], x]` is `{}`.
  - A value whose reality depends on a parameter leaves the call unevaluated.

**Soundness fixes found by the audit:**
- **Principal powers.** A principal power equated to a value outside its range
  has no solution: `Solve[Sqrt[E^c] == -5, c]` and `Solve[Sqrt[Log[x]] == -2, x]`
  are `{}` (they returned the solutions of the `+5` and `+2` equations).
- **Poles cancelled by `Together`.** A pole that `Together` cancels is still
  excluded: the `TrigExpand` spelling of `Sec[x + y] - Tan[x + y] == 0` is `{}`.
  The trig-pair pole gate tests the whole denominator, and the exponential
  kernel and `TrigToExp` paths take their exclusions before `Together`.
- **Exponential generators.** A rational function of one exponential generator
  is solved, `E^(I x) + E^(-I x) == 1` and `2^x + 2^(x + 1) == 6` included.
  Before, only polynomials in `E^(n x)` with an integer `n` were.
- **The integer engine** reads the negated and scaled spellings:
  - the parabolic binary quadratic with a negative leading coefficient
    (`3 x - x^2 + 4 x y - 4 y^2 == 0`) returned a family off the curve;
  - the bounded power leaf `m^2 - n! == 1` now solves like `n! + 1 == m^2`;
  - `Solve[{1 + n! == m^2, n > 0, ...}, {n, m}, Integers]` (a list) returned a
    wrong `{}`.

**Rational powers and the real root `Surd` (`src/solve/solve_surd.c`).**
`x^(p/q)` is the principal power in every domain, as in the reference:
`(-1)^(1/3)` is `1/2 + Sqrt[3] I/2`, so `Solve[x^(1/3) == -1, x, Reals]`,
`Solve[x^(3/5) == -8, x, Reals]` and `NSolve[x^(1/3) == -1, x, Reals]` are `{}`
whatever the parity of `q`. The real root is `Surd[g, n]`. Each distinct
`Surd[g, n]` of a variable-dependent `g` becomes an auxiliary unknown `u`
(`1/u` for `n < 0`) with `u^|n| == g`. A solution survives when `u` is the
real root: `u` real, `u >= 0` for even `n`, `u != 0` for negative `n`. The
variables that a Surd argument mentions are real, as in the reference;
other variables keep the domain of the call.
- `Solve[Surd[x, 3] == -1, x]` is `{{x -> -1}}` in every domain, and
  `Solve[Surd[x, 3] == x, x]` is `{{x -> -1}, {x -> 0}, {x -> 1}}`.
- `Solve[Surd[x^2, 3] == -4, x]` and `Solve[Surd[x, 3] == I, x]` are `{}`.
- `Solve[Surd[x, -3] == -2, x]` is `{{x -> -1/8}}`, and the nested
  `Solve[Surd[Surd[x, 3] + 1, 3] == -1, x]` is `{{x -> -8}}`.
- `Solve[Surd[x, 3] == -1 && y^2 == -1, {x, y}]` keeps `y -> +-I`.
- `Solve[Surd[x, 3] == -2, x, Integers]` is `{{x -> -8}}`.
- An undecided sign over the Reals is a condition:
  `Solve[Surd[x, 2] == a, x, Reals]` is
  `{{x -> ConditionalExpression[a^2, a >= 0]}}`.
- An undecided reality over the Complexes leaves the call unevaluated
  (`Solve[Surd[x, 3] == y, x]`).
- When the variables occur only inside Surd arguments, the statement is first
  solved for the unknowns, then the radicands for the variables. This keeps
  the polynomial-system solver from having to carry algebraic coefficients
  (`Solve[Surd[x, 3] == Sqrt[2], x]` is `{{x -> 2 Sqrt[2]}}`); its machine
  Groebner path declines any system with an irrational constant, such as
  `Solve[{u == Sqrt[2], u^3 == x}, {x, u}]`.

**Parameters over the Reals (`src/solve/reduce_eq.c`, `reduce_reals_param_rows`).**
Over the Reals every parameter is real, as in the reference, so a solution with
parameters is real for all, some or none of their values, and Solve says which.
A pass at the Reals funnel decides each row:
- **Never real: dropped.** `Solve[(x - a)^2 + 1 == 0, x, Reals]`,
  `Solve[x^2 + a^2 + 1 == 0, x, Reals]`, `Solve[x == I + a, x, Reals]` and
  `Solve[x - I a == 0, x, Reals]` are `{}`. Before, they returned `a +- I`,
  `+-Sqrt[-1 - a^2]`, `I + a` and `I a`, and definite `Integrate` read the
  roots as poles inside the interval: `Integrate[1/((x - a)^2 + 1), {x, 0, 1},
  Assumptions -> Element[a, Reals]]` claimed divergence.
- **Real on a region: kept with the condition.** `Solve[x^2 == a, x, Reals]` is
  `{{x -> ConditionalExpression[-Sqrt[a], a >= 0]}, ...}`,
  `Solve[x^2 + b x + c == 0, x, Reals]` carries `c <= b^2/4`, and a root of a
  cubic in one parameter carries the region where it exists
  (`Solve[x^3 - 3 x + a == 0, x, Reals]`: `Root[..., 1]` plain, `Root[..., 2]`
  and `Root[..., 3]` with `-2 < a < 2`, from Reduce's cylindrical
  decomposition). The condition is exact, so a boundary point stays in it
  (`a >= 0`, where the reference writes the generic `a > 0`).
- **Generic, as Solve always is.** A root real only on a measure-zero set of
  parameter values (`I a`, real only at `a == 0`) is dropped; a condition that
  fails only on such a set (`a < 0 || a > 0`) and an exclusion `b != 0` are left
  out.
- **Assumptions.** The `Assumptions` option, else `$Assumptions`, decides the
  condition: one they imply is dropped, one they contradict drops the row.
  `Solve[x^2 == a, x, Reals, Assumptions -> a > 1]` is `{{x -> -Sqrt[a]},
  {x -> Sqrt[a]}}`; `Assuming[a > 0, Solve[x^2 + a == 0, x, Reals]]` is `{}`.
- **Parameter-only conjuncts** are a condition of every solution:
  `Solve[x^2 == a && a > 1, x, Reals]` is `ConditionalExpression[+-Sqrt[a], a > 1]`
  and `Solve[x^2 == 4 && a > 0, x, Reals]` is `ConditionalExpression[+-2, a > 0]`
  (both stayed unevaluated).
- A value whose reality cannot be decided (a Root of a polynomial with several
  parameters) is kept as it is. The decision is exact (the reality condition of
  each radical, ComplexExpand's imaginary part for an explicit `I`, the real-root
  count for a `Root`), and a negative or conditional verdict is cross-checked at
  sample points; any disagreement keeps the row unchanged.

The polynomial solver feeds the pass the real candidates only: an odd binomial
of undecided sign gives the real root `Surd` (`Solve[x^3 == a, x, Reals]` is
`{{x -> Surd[a, 3]}}`, not the principal `a^(1/3)`, which is not real for a
negative `a`), an even one gives `+-a^(1/n)` (the roots `+-I a^(1/4)` of
`x^4 == a` are real for no real `a`), and a quadratic's discriminant is expanded
before its sign is read (`(x - a)^2 + 1` has discriminant `-4`). A corpus of 50
parametric Reals cases, checked at real parameter points against `NSolve`, is in
`tests/test_solve_radicals_reals.c` (8 passed before, 50 after).

Over the Reals, Reduce reads a non-real constant the same way: `p == 0` holds
exactly where its real and imaginary parts both vanish, so
`Reduce[x - I a == 0, x, Reals]` is `a == 0 && x == 0` (it was `x == I a`) and
`Reduce[(x - a - I b) (x - a + I b) == 0, x, Reals]` is `b == 0 && x == a`.

**`Modulus -> 0`**, the registered default (`Options[Solve]`), is characteristic 0: the ordinary solve. It reached the modular solver, which declined, and the call stayed unevaluated.

**Equations between lists (issue #161).** Every solver reads an equation
between lists as the equations between their elements: `{a, b} == {c, d}` is
`a == c && b == d`, recursively for nested lists and matrices, inside `And`,
`Or`, `Not` and lists of equations, and with a non-list member broadcast
(`{x, y} == 0` is `x == 0 && y == 0`). Lists of different lengths are never
equal (`False`); `{a, b} != {c, d}` is `a != c || b != d` (`True` for different
lengths). `Solve[{x, y} == {2 t + 1, t - 3}, {x, y}]` is
`{{x -> 1 + 2 t, y -> -3 + t}}`, `Reduce[{x, y} == {1, 2, 3}, {x, y}]` is
`False`. The reader is one helper, `equation_lists_call` (`src/common.c`),
called on entry by `Solve`, `Reduce`, `Resolve`, `NSolve`, `FindInstance`,
`Minimize`/`Maximize`, `Eliminate`, `GroebnerBasis` and `SolveAlways`, and by
`DSolve`, `NDSolve`, `FindRoot`, `NMinimize`/`NMaximize` without the broadcast
(there `x[0] == {0, 1}` is one equation in a vector-valued unknown). `Equal`
itself never threads: `{x, y} == {1, 2}` stays an `Equal` of lists.

**Equations between power series (issue #215).** An equation with a
`SeriesData` side is read as its coefficient equations, exactly as
`LogicalExpand` expands it, inside a bare equation, a List or an And:
`Solve[(a[1] - 1) + (a[2] - 2) x + O[x]^2 == 0, {a[1], a[2]}]` is
`{{a[1] -> 1, a[2] -> 2}}`, and `Solve[(a[1] - 1) + (a[2] - 2) x + O[x]^2 == 0, a[1]]`
is `{}` (the x^1 coefficient fixes `a[2]`, a parameter here). Before, the
whole `SeriesData` was solved for as if it were a variable. Without variables
the unknowns are those of the coefficient equations, so
`Solve[(a[1] - 1) + (a[2] - 2) x + O[x]^2 == 0]` gives `{{a[1] -> 1, a[2] -> 2}}`;
the reference implementation returns `{}` there, which would say the equation
has no solution.

**Coincident inverse-trig branches.** `Sin`, `Cos`, `Sec`, `Csc`, `Sinh` and
`Cosh` equations give two families sharing one `C[k]`; when their offsets
differ by a whole number of periods they are one family and only the principal
one is returned: `Solve[Cos[x] == 1, x]` is `{{x -> 2 Pi C[1]}}` (it listed
the same family twice), `Solve[Cos[x] == -1, x]` is `Pi + 2 Pi C[1]`,
`Solve[Sin[x] == -1, x]` is `-Pi/2 + 2 Pi C[1]`. Distinct branches stay two
(`Sin[x] == 0`).

**Inequations (issue #319; `src/solve/solve.c`, `solve_with_inequations`).**
Solve gives the *generic* solution: it drops a condition that fails only on a
measure-zero set of parameter values (`Solve[a x == b, x]` is `{{x -> b/a}}`,
with no `a != 0`). An inequation `u != v` beside the equations is treated the
same way. The equations are solved alone, each inequation is substituted into
each solution, and a solution is

- **dropped** when `u - v` vanishes *identically* there (the zero test proves it
  zero): `Solve[{x^2 == a, x != Sqrt[a]}, x]` is `{{x -> -Sqrt[a]}}`, and
  `Solve[a x == b && x != b/a, x]` is `{}`;
- **kept** when `u - v` is non-zero, or depends on the parameters (or on free
  variables) without vanishing identically, or the zero test cannot decide. An
  inequation that fails only where the parameters satisfy an equation (`b/a != 0`
  fails only at `b == 0`) is a generic condition, dropped like `a != 0`.

So `Solve[{a x == b, x != 0}, x]` is `{{x -> b/a}}`,
`Solve[{x^2 == a, x != 0}, x]` is `{{x -> -Sqrt[a]}, {x -> Sqrt[a]}}`, and
`Solve[{a x - b x y + r == 0, d x y - c y == 0, y != 0}, {x, y}]` is
`{{x -> c/d, y -> (a c + d r)/(b c)}}`. These stayed unevaluated: the
zero-dimensional pre-pass decides each inequation exactly or declines, and no
specialist accepts an `Unequal` conjunct. The `Reduce` answer below carries the
dropped cases.

- A **periodic family** is exact in its integer parameter: the members where the
  inequation fails, found by Reduce over the Integers (after `Simplify` under
  `Element[C[k], Integers]`, which sees `Cos[2 Pi C[1]] == 1`), are excluded from
  its condition, and a family is dropped when every member fails.
  `Solve[Sin[x] == 0 && x != 0, x]` gives `2 Pi C[1]` with
  `Element[C[1], Integers] && C[1] != 0` and `Pi + 2 Pi C[1]` unchanged;
  `Solve[Sin[x] == 0 && Cos[x] != 1, x]` keeps only `Pi + 2 Pi C[1]`.
- A variable that **no equation mentions** is free. The other variables are
  solved for, with `Solve::fulldim`: `Solve[x^2 == 1 && y != 0, {x, y}]` is
  `{{x -> -1}, {x -> 1}}`. Inequations alone are `{{}}` with `Solve::fulldim`
  (`Solve[x != 0, x]`), or `{}` when one fails identically (`Solve[x != x, x]`).
  Over the Integers, inequations alone give `Solve::nsmet` and stay unevaluated,
  as in the reference. Neither message is issued from inside `Reduce`.
- A pole that both sides of an equation share is not a solution, though `lhs - rhs`
  cancels it: `Solve[1/x + x == 1/x, x]` is `{}` and
  `Solve[x^2 + 1/(x - 1) == 1 + 1/(x - 1), x]` is `{{x -> -1}}`. The same holds for a
  shared `Log[b]` where `b` is `0`, and for `Reduce` and `NSolve`.
- An **underdetermined** system keeps its free variables generic:
  `Solve[{x != y, x + y == 2}, {x, y}]` is `{{y -> 2 - x}}` with `Solve::svars`.
- `Unequal[a, b, c]` means pairwise distinct; `!(x == 1 || x == 2)` is
  `x != 1 && x != 2`, and `Not` is pushed inward.
- One polynomial equation in several variables that **factors** is the union of
  its factors' solutions: `Solve[x y == 0, {x, y}]` is `{{x -> 0}, {y -> 0}}`
  (it was `{{x -> 0}}`, which lost the `y == 0` component), so
  `Solve[x y == 0 && x != 0, {x, y}]` is `{{y -> 0}}`.

The corpus `tests/test_solve_inequations.c` (218 cases across Solve, Reduce,
NSolve and FindInstance) pins all of this.

**Audit wave 4.** A disjunction is solved disjunct by disjunct (`Solve[x == 1 || x == 2, x]`); a branch whose domain condition is False contributes nothing (`Solve[ArcSin[x] == 2, x]` is `{}`); over the reals a sum of even-power monomials of one sign vanishes only where every monomial does (`Solve[x^2 + y^2 == 0, {x, y}, Reals]` is `{{x -> 0, y -> 0}}`).


Attempts to solve an equation or system of equations for one or more variables.
- `Solve[expr, vars]`: Solve `expr` for `vars` over the complex numbers (default).
- `Solve[expr, vars, dom]`: Solve over the domain `dom`. Supported: `Complexes` (default), `Reals`, `Integers`.
- `Solve[expr, vars, elims]` / `Solve[expr, vars, elims, dom]` (issue #162): a
  third argument that is not a domain names variables to eliminate (a symbol
  or a list). They are removed with `Eliminate`, the Groebner-basis engine,
  and the remainder is solved for the variables of `vars`; an underdetermined
  remainder is solved for the last listed variable, as the reference does.
  `Solve[{x == t + 1, y == t^2}, y, {t}]` is `{{y -> (-1 + x)^2}}`;
  `Solve[{x == Cos[t], y == Sin[t]}, y, {t}]` is `y -> +-Sqrt[1 - x^2]`;
  `Solve[{x == 1, y == 2}, y, {t}]` is `{}` (x == 1 does not hold for a
  generic x); `Solve[{x == t + 1}, y, {t}]` is `{{}}`. When `Eliminate` cannot
  remove the variables, vars and elims are solved together and the principal
  member of each family is kept (`{x == E^t, y == t^2}` gives
  `y -> Log[x]^2`).
- **Inverse-function families over the Integers.** A transcendental equation
  is solved over the Complexes and each family `a + p C[k]` is intersected
  with Z exactly (`src/solve/solve_intfam.c`): with `a`, `p` polynomials in
  `Pi` over the Gaussian rationals, Pi's transcendence pins `k` or leaves a
  linear congruence, whose solutions are merged into the fewest residue
  classes; a non-real period admits one real member; a symbolic period keeps
  only the members independent of the parameter (generic answer). An
  undecidable family leaves Solve unevaluated, never `{}`.
  `Solve[Sin[x] == 0, x, Integers]` is `{{x -> 0}}`, `Solve[Sin[Pi x] == 0, x,
  Integers]` is `C[1]`, `Solve[Sin[Pi x/2] == 1, x, Integers]` is `1 + 4 C[1]`,
  `Solve[Cos[x] == Cos[2], x, Integers]` is `{{x -> -2}, {x -> 2}}`,
  `Solve[Sin[a x] == 0, x, Integers]` is `{{x -> 0}}`. Side relations keep the
  members that satisfy them: `Solve[Sin[Pi x/2] == 1 && 0 < x < 10, x,
  Integers]` is `{{x -> 1}, {x -> 5}, {x -> 9}}`. `Reduce` over the Integers
  reformats the same families (`Element[C[1], Integers] && x == 1 + 4 C[1]`).
- **Parametric right sides over the Reals.** For `f(x) == g` with `f` real on
  the reals, a real solution forces `g` real; the family collapse decides
  offsets under that condition, so `Solve[Sinh[x] == Sqrt[a], x, Reals]` is
  `{{x -> ConditionalExpression[ArcSinh[Sqrt[a]], a >= 0]}}` (it returned the
  complex families). A measure-zero exclusion (`a != 0` for `ArcSinh[1/a]`)
  is not part of Solve's generic condition.
- **Zero products (issues #164, #165).** A product equation that is not a
  polynomial is solved factor by factor, in one variable and inside systems
  (each branch replaces the product by one factor `== 0` and is solved with
  the rest of the system). Over the Complexes a transcendental factor gives
  its principal inverse values with `Solve::ifun`, as the reference does:
  `Solve[{x == 0, y Cos[y^2] == 0}, {x, y}]` gives `y -> 0, +-Sqrt[Pi/2],
  +-I Sqrt[Pi/2]`, `Solve[x Sin[x] == 0, x]` gives `{{x -> 0}}`,
  `Solve[(y^2 - 1) Cos[y] == 0, y]` gives `-1, 1, -Pi/2, Pi/2`. The union is
  listed in canonical order. A factor `b^u` with a constant base is never zero.
  A factor with a negative power is a denominator, so the split declines and
  the rational-function path answers. Over the Reals a family that is not
  affine in `C[k]` keeps the integer range on which its members are real
  (`Solve[Cos[y^2] == 0, y, Reals]`: `C[1] >= 0` / `C[1] >= 1`).
- **Piecewise heads.** An equation or system with `Abs`, `Max`, `Min`,
  `Sign`, `UnitStep`, `Piecewise` or `Clip` of the variables is solved through
  `Reduce`, whose finite answer is read back as rules:
  `Solve[Abs[x - 3] + Abs[x + 1] == 10, x, Integers]` is
  `{{x -> -4}, {x -> 6}}`, as Reduce gives. Over the Complexes a single
  `Abs[u] == c` (c > 0) is inverted to `u == +-c` with `Solve::ifun`
  (`Solve[Abs[x^2 - 4] == 5, x]` gives `-3, -I, I, 3`); any other piecewise
  system is solved over the Reals.
- **Periodic families over the Reals.** Over `Reals` (and its subsets) every
  family `a + b C[k]` an inverse function produces is reduced to its real
  members, with the same collapse `Reduce` uses:
  - An imaginary period (`Sinh`, `Cosh`, `Tanh`, `Coth`, `Sech`, `Csch`, `Exp`:
    `2 I Pi C[k]` or `I Pi C[k]`) leaves at most one member, at the integer
    `C[k] = -Im[a]/Im[b]`. `Solve[Sinh[x - 1] == 0, x, Reals]` is `{{x -> 1}}`
    (it was the two complex families `1 + 2 I Pi C[1]` and
    `1 + I Pi + 2 I Pi C[1]`); `Solve[Cosh[x] == 2, x, Reals]` is
    `{{x -> -ArcCosh[2]}, {x -> ArcCosh[2]}}`; `Cosh[x] == 1/2`,
    `Tanh[x] == 2`, `Sech[x] == 2` and `Sinh[x]^2 == -1` have no real solution.
  - A real period keeps the whole family when its offset is real and drops it
    otherwise: `Solve[Sin[x] == 2, x, Reals]` is `{}`.
  - A parametric offset keeps its reality condition: `Sinh[x] == a` gives
    `ArcSinh[a]`, `Cosh[x] == a` gives `±ArcCosh[a]` under `a >= 1`,
    `Tanh[x] == a` gives `ArcTanh[a]` under `-1 < a < 1`, and `Sin[x] == a`
    conjoins `-1 <= a <= 1` onto both families.
  - A value whose reality cannot be decided leaves the answer as it was
    (`Sinh[x] == Sqrt[a]`). Systems and constrained equations go through the
    same collapse (`Solve[Cosh[x] == 2 && x > 0, x, Reals]` is
    `{{x -> ArcCosh[2]}}`).
  - Unlike the reference, which declines with `Solve::nddc`, an equation
    with a non-real constant is still solved over the Reals:
    `Solve[Sin[I x] == I, x, Reals]` is `{{x -> ArcSinh[1]}}`.
- **Exact exponential equations (v0.6577).** An equation in which the
  variable appears only in exponents of numeric bases,
  `c1 prod b_i^g_i(x) == c2 prod b_j^g_j(x)` or `... == K`, is solved
  exactly and with the domain respected (`src/solve/solve_explog.c`):
  - **Exact logarithms.** Every positive rational involved is written over a
    multiplicative basis of pairwise-coprime, non-perfect-power integers. The
    basis is computed by gcd refinement and `mpz_remove`, with no factoring.
    The `Log`s of the basis are independent over Q, so a dependent log ratio
    is a rational number:
    - `Solve[4^100 + 4^100 == 8^x, x]` is
      `67 + 2 I Pi C[1]/Log[8]`, not `Log[2^201]/Log[8] + ...`.
    - `Solve[4^x == 8^(x + 1), x]` is `-3 + 2 I Pi C[1]/Log[2]`.
    - `Solve[2^x == 3^x, x]` is `2 I Pi C[1]/Log[3/2]`.
  - **Reals.** If every base is a positive real and every exponent is real
    for real x (parameters count as real), the logarithm is a bijection. Only
    the `C[1] = 0` branch remains, and no `Solve::ifun` is emitted:
    - `Solve[2^201 == 8^x, x, Reals]` is `{{x -> 67}}`.
    - `Solve[2^x == -8, x, Reals]` is `{}`.
    - `Solve[2^x == a, x, Reals]` is `ConditionalExpression[Log[a]/Log[2], a > 0]`.
    - `Solve[2^(a x) == 8, x, Reals]` is `3/a`.

    Otherwise, a family `a + b C[1]` keeps its exactly real members, namely
    the integers C with `Im[a] + Im[b] C == 0`. For `(-2)^x == 4` the real root
    `x = 2` is at `C[1] = 1`, not at 0, and `Reduce[(-2)^x == 4, x, Reals]`
    used to answer `False`. If reality cannot be decided, Solve declines.
  - **Integers and Rationals.** A rational x satisfies `sum_k E_k(x) Log[p_k] == 0`
    exactly when it is a common root of every row polynomial E_k, so
    the rational solutions are the rational roots of their `PolynomialGCD`.
    - `Solve[3^x == 81, x, Integers]` is `{{x -> 4}}`; it used to be `{}`.
    - `Solve[4^x == 8, x, Integers]` is `{}`.
    - `Solve[4^x == 8, x, Rationals]` is `{{x -> 3/2}}`.

    When an opaque base (such as `Pi`) breaks independence, a certified
    40-digit integer test is used for Integers. If neither decides, Solve
    declines rather than return an unproven `{}`.
  - **Sums over one generator** are polynomials in `u = B^(d x)`:
    - `4^x - 3 2^x + 2 == 0` gives `x = 0, 1` over Reals.
    - `9^x - 3^(x + 1) - 54 == 0` gives `x = 2`; the root `u = -6` has no
      real logarithm.
  - **Inequality constraints make the problem real.** For example,
    `Solve[2^x == 8 && x > 0, x]` is `{{x -> 3}}`. The constrained solver
    retries over the Reals when the complex answer is a periodic family, and
    decides the sign of a transcendental value by a certified 40-digit test.
  - **Inexact input.** The generated parameter stays exact under the
    numericalisation tail: `C[1]`, not `C[1.0]`.
- **Root forms, as the reference (v0.6137).** The roots of a cyclotomic
  polynomial are written as roots of unity: `Solve[z^2 + z + 1 == 0, z]` is
  `{{z -> -(-1)^(1/3)}, {z -> (-1)^(2/3)}}`, `z^4 + 1` gives `+-(-1)^(1/4)`,
  `+-(-1)^(3/4)` (`FindInstance` keeps radicals, as the reference's does).
  A linear root with symbolic coefficients is put `Together`:
  `Solve[(1 - 4 x)(1 + 3 y) == 0, x]` is `{{x -> 1/4}}`,
  `Solve[2 (1 + y) x == 1, x]` is `{{x -> 1/(2 (1 + y))}}`.
- `Solve[expr]` and `Solve[expr, {}]`: solve for every variable `expr`
  mentions.  A variable is a maximal non-numeric subexpression not built by
  a numeric function: `Sin[x] == a` contributes `x` and `a`, an inert call
  `f[a]` is itself a variable, named constants are not.  The variables are
  sorted canonically (`Solve[{f[a] + b == 1, b == 2}, {}]` is
  `{{b -> 2, f[a] -> -1}}`).  A system with no variable is `{{}}` when every
  statement is `True` (including `Solve[{}, {}]`) and `{}` when one is
  `False`.

**Features**:
- `Protected`.  Uses the standard attribute set -- arguments are
  evaluated by the evaluator before reaching the router.  When the
  second argument has been substituted to a numeric atom (typically
  because an OwnValue like `x = 5` was previously set, or the user
  literally passed `Solve[..., 5]`), the router emits `Solve::ivar`
  and returns unevaluated.
- **Generalised (compound) variables.**  `vars` may contain any
  non-numeric expression, not only symbols: `Solve[lhs == rhs, Dt[y]]`,
  `Solve[f[a] + b == c, f[a]]`, `Solve[a x^2 + b == 0, x^2]`, and
  multi-var forms like `Solve[{...}, {Dt[x], Dt[y]}]` are all
  accepted.  The router substitutes each non-symbol entry with a
  fresh internal symbol (`Solve$var$N`), runs the standard dispatch,
  and reverses the substitution on the result so the user sees Rule
  LHSes like `Dt[y] -> ...` directly.  The substitution is purely
  structural (literal `expr_eq`); polynomial identifications like
  `x^4 == (x^2)^2` are not yet recognised, so `Solve[x^4 - 1 == 0,
  x^2]` returns the substituted form rather than `{{x^2 -> 1},
  {x^2 -> -1}}`.
  The substitution does not reach inside an operator that binds or
  differentiates in a symbol of the unknown (an unevaluated
  `Integrate`/`Sum`/`D`/`Limit`/`Table`, a `Function`, a `Module`, a
  `Hold`): in `Integrate[y'[t]/Sqrt[y[t]], {t, 0, t}]` the `y[t]` under
  the integral is not the unknown `y[t]`.  An unknown left only in such
  places cannot be isolated, and Solve stays unevaluated.  Likewise any
  answer whose rule `v -> rhs` still has `v` free in `rhs` is a
  restatement of the equation, and Solve returns unevaluated (issue #252).
- **Periodic families under side relations (issue #261).**  For one
  equation in one variable conjoined with relations
  (`Exp[I x] == 1 && 0 <= x <= 13`, `Exp[x] == 1 && -10 < Im[x] < 10`,
  `Sin[x] == 0 && 0 <= x <= 6`), the equation is solved alone. Each family
  `x0 + p C[k]` is then intersected with the relations: the body is
  substituted, `C[k]` (an integer, so real) is `ComplexExpand`ed, and the
  relations are solved for `C[k]` over the Integers. A finite value is kept
  when the relations decide `True` at it. No recognizer of the periodic head
  is involved. Relations on `Im[x]` or `Abs[x]` do not force `x` real:
  `Exp[x] == 1 && -10 < Im[x] < 10` gives `{0, -2 Pi I, 2 Pi I}`. It used to
  give only `0`.
- Acts as a router that classifies its input and dispatches to a specialist:
  - Single equality, single variable -> `Solve`SolvePolynomialEquality` (below).
  - Single equality, single variable, polynomial specialist declines because
    the outermost dependence on `var` is an elementary invertible head ->
    inverse-function specialist (`src/solveinv.c`): peels `Log`, `Exp`,
    `Sin`/`Cos`/`Tan`/`Cot`/`Sec`/`Csc`, the hyperbolic counterparts, the
    inverse trig/hyperbolic forms, and `Power[g, n]` for integer `n >= 2`.
    Multi-branch heads introduce a fresh integer parameter `C[k]` and wrap
    each solution in `ConditionalExpression[..., Element[C[k], Integers]]`.
    The index is the smallest one the call has not used: not one the problem
    mentions (the unknowns included), nor another family's, while every branch
    of one unknown's family shares its parameter, as in the reference (issue
    #246): `Solve[2 E^C[1] == 6, C[1]]` uses `C[2]` (it reused `C[1]`),
    `Solve[E^x == C[5], x]` uses `C[1]`, and `Solve[{Sin[C[1]] == 1/2,
    Sin[C[3]] == 1/2}, {C[1], C[3]}]` uses `C[2]` and `C[4]` (both families
    shared `C[1]`).
    Emits `Solve::ifun` (once per call) only where a principal branch stands
    in for a solution set (symbolic-exponent roots, named inverses, a single
    `ProductLog` branch); a complete `C[k]` family carries no advisory, as the
    reference (#179).  Before peeling, a residual with
    two or more `Log` terms in the variable is fused into a single
    `Log[∏ uᵢ^{cᵢ}]` (`simp_log_fuse_all`, with a `Cancel` on the argument), so
    combined-logarithm equations such as `Log[2 t] - Log[x + t] == C[1]`,
    `Log[t] + Log[x - t] == C[1]`, and `3 Log[t] - Log[t^3 - x] == C[1]` reduce
    to a single invertible `Log` and then to a rational/algebraic core.  The
    fused equation supplies *candidates* only (issue #311): the principal strip
    `-Pi < Im[rhs] <= Pi` of the fused `Log` is not the branch condition of the
    equation as written, which is a winding of the separate logs (`Log[y] -
    Log[3 - y]` has the root `-3` at `Im == Pi` and the root `6` at
    `Im == -Pi`).  Each candidate is decided against the original residual: it
    is dropped when a log argument vanishes at it (a root of the `Cancel`ed form
    only: `Log[t^2 - 1] - Log[t - 1] == Log[2]` is `{}`) or when the residual is
    a certainly-nonzero number (a wrong winding); otherwise it is Solve's
    generic root, without a condition (`Solve[Log[y] - Log[b - y] == z, y]` is
    `{{y -> (b E^z)/(1 + E^z)}}`), and `Reduce` attaches the exact condition
    `0 == residual` at the root.  A single `Log` keeps its exact strip.  The
    exponential analogue needs no special step — the evaluator already gathers
    `Exp[a] Exp[b]/Exp[c] → E^{a+b-c}`, and a polynomial/rational in `Exp[t]`
    (e.g. `Exp[2 t] - x Exp[t] + C[1] == 0`, `Exp[t]/(x - Exp[t]) == C[1]`) is
    handled by the `u = Exp[t]` kernel substitution.
  - Single equality, single variable, both specialists above decline (because
    the equation carries `Sqrt[...]` / `x^(p/q)` / nested radicals) ->
    `Solve`SolveRadicalsEquality` (also below).
  - Multi-variable list, or `And`/`List` of equations -> `Solve`SolveLinearSystem`
    (also below).  The linear-system specialist accepts the same input shapes
    that the router uses to decide dispatch; it canonicalises each equation
    `lhs_i == rhs_i` to `lhs_i - rhs_i` and refuses (returns `NULL`) when the
    system is not affine in the variables.
  - A **single non-affine equation in several variables** (linear-system
    specialist declined, but the input is one `Equal`, not a conjunction) is
    solved for the earliest-listed variable it is polynomial in, treating the
    rest as symbolic parameters: `Solve[x y == 1, {x, y}]` -> `{{x -> 1/y}}`,
    `Solve[x^2 + y^2 == 1, {x, y}]` -> `{{x -> -Sqrt[1-y^2]}, {x -> Sqrt[1-y^2]}}`.
    This yields explicit rules only (never inequalities or case splits, which
    belong to `Reduce`).
  - When the linear-system specialist declines a genuine multi-equation
    system -> `Solve`SolveNonlinearSystem` (also below).  This handles
    nonlinear polynomial systems whose solution set is zero-dimensional
    (finitely many solutions) via a lexicographic Gröbner basis and
    triangular back-substitution.  Positive-dimensional systems (infinitely
    many solutions) emit `Solve::nsdim` and leave `Solve` unevaluated.  The
    specialist admits polynomial equations only: an equation with a variable
    inside a transcendental or radical kernel (`Log[k]`, `E^k`, `Sqrt[k]`,
    `Sin[k]`) makes it decline.
  - **Transcendental / radical systems by elimination.** When both algebraic
    specialists decline and some equation has a variable inside such a kernel,
    `Solve` eliminates one variable at a time: it inverts an equation for one
    variable with the single-equation solver, substitutes each root into the
    other equations, and solves the remainder with the full dispatcher.  The
    pivot (equation, variable) is ranked, not taken by position, so the answer
    does not depend on the order of the equations or the variables (issue
    #254): an equation in one remaining variable first, then by difficulty --
    the polynomial degree of the equation in the variable (an affine
    occurrence first), then a variable that enters only rationally, then one
    inside a transcendental or radical kernel -- with canonical order breaking
    ties.  A pivot whose remainder no solver inverts hands over to the next
    one.  `Solve[{z == E^x + y, y == x + 1}, {x, y}]` and its reversal both give
    `{{x -> -1 + z - ProductLog[E^(-1 + z)], y -> z - ProductLog[E^(-1 + z)]}}`.
    Each root keeps the
    single-equation form, `ConditionalExpression` included:
    `Solve[{a == Log[k2], b == k1}, {k1, k2}]` ->
    `{{k1 -> b, k2 -> ConditionalExpression[E^a, -Pi < Im[a] <= Pi]}}`, and
    `Solve[{Y1 == x k1, Y2 == Log[x + k2]}, {k1, k2}]` ->
    `{{k1 -> Y1/x, k2 -> ConditionalExpression[E^Y2 - x, -Pi < Im[Y2] <= Pi]}}`.
    `{}` is returned only on proof: an equation in one variable with no root
    (`{Exp[k1] == 0, k2 == 1}`), a numeric contradiction left after
    substitution (`{k1 == 1, Log[k2] == 2, k2 == 3}`), or an empty remainder
    behind a pivot affine with a nonzero numeric coefficient, whose single root
    holds for every value of the other variables
    (`{y == x + 1, E^x == y - x - 1}`).  A parameter condition
    left over (`{k1 == a, Log[k1] == b}` in `{k1}`), a remainder no specialist
    solves, or a variable no equation determines leaves `Solve` unevaluated.
  - **Equations with inequality / disequation constraints** (`Solve[eqns &&
    ineqs, vars]`): the ordinary system specialists refuse an `And` that mixes
    `==` with `<`/`>`/`!=`, so — like the `Integers` pre-pass — the two are
    separated and the shared zero-dimensional engine (`reduce_zerodim`, see
    `Reduce` below) solves the equations and keeps only the branches that
    satisfy the side relations (and, over the `Reals`, are real), decided
    exactly with the algebraic-number oracle.  Example:
    `Solve[u^2+v^2==9 && u^2+(a+v)^2==36 && (a+u)^2+v^2==25 && u>0 && v>0 && a>0,
    {u,v,a}]` -> the single all-positive branch.  Declines (falls through to the
    ordinary dispatch) for a positive-dimensional or non-polynomial system.
  - **Polynomial in a single transcendental kernel** `g(x)` (single equation,
    single variable, the peel/trig/radical passes all declined): if
    substituting `u = g(x)` makes the equation a polynomial in `u` free of
    `x`, it is solved in `u` and each root `u0` unwound through `g(x) == u0`.
    Two kernel shapes: exponential `E^(c x)` (`Solve[E^(2x)-3E^x+2==0, x]` ->
    `x = 0, Log[2]` with periodic families in `Complexes`) and generic
    invertible heads `H[x]^k` (`Solve[Log[x]^2-3Log[x]+2==0, x]` ->
    `{{x -> E}, {x -> E^2}}`).  Implemented in `src/solvetrig.c`
    (`solvetrig_solve_poly_in_kernel`), reusing the polynomial and
    inverse-function specialists.
  - **Generalized two-argument trigonometric / hyperbolic** `f[A(y)] ± g[B(y)]
    == c` (single variable, more than one trig/hyperbolic head over `y`, so the
    single-peel isolator declines), `src/solve/solvetrigpair.c`. Reciprocal-
    normalizes Tan/Cot/Sec/Csc → Sin/Cos and Tanh/… → Sinh/Cosh (under
    `trig_canon` suppression), combines over a common denominator, and factors
    the numerator into single-argument atoms via sum-to-product / reverse-angle-
    addition identities; each atom is solved through the inverse-function
    specialist and the branches are unioned. A **pole gate** drops any solution
    family on which a denominator factor vanishes identically (so
    `Solve[Sec[x+y]-Tan[x+y]==0, y]` -> `{}`), and factoring to `0`/nonzero-
    constant handles parity identities (`Tan[x+y]+Tan[-x-y]==0` -> `{{}}`, i.e.
    all `y`) and contradictions (`Coth[x+y]-Tanh[x+y]==0` -> `{}`). Handles
    symbolic coefficients (`Solve[Sinh[a x+b y]-Sinh[c x+d y]==0, y]`),
    higher-multiplicity arguments (`Tan[x^2+y]-Tan[x^2-2y]==0`), and
    constant-RHS cases that collapse via product-to-sum
    (`Cosh[x+y]+Cosh[x-y]==2`). Non-collapsing constant-RHS
    (`Tan[x+y]-Tan[x-2y]==1`) and numeric mixed Sinh/Cosh
    (`Sinh[x+y]-Cosh[x-2y]==0`) fall to a **single rational exponential
    generator** `u = E^(σ y)` (σ = I/q circular, 1/q hyperbolic; q the rational
    gcd of the var-coefficients) that reduces to a Laurent polynomial in `u`,
    solved and unwound through the `Exp` peel (`Log[Root[…]]` output).
    Symbolic-coefficient **mixed** Sinh/Cosh (`Sinh[a x+b y]+Cosh[c x+d y]==0`)
    has no generator and declines (documented non-goal).
- **Modular solving.** `Solve[poly == 0, x, Modulus -> p]` solves a
  single-variable polynomial equation over the finite ring `Z/pZ` by residue
  enumeration (`src/solvemod.c`), returning `{{x -> r}, ...}` with `r`
  ascending in `[0, p)`: `Solve[x^2 == 2, x, Modulus -> 7]` -> `{{x -> 3},
  {x -> 4}}`, `Solve[3 x == 1, x, Modulus -> 7]` -> `{{x -> 5}}`.  Supported
  for `2 <= p <= 100000` (prime or composite).  A rational coefficient is read
  through its modular inverse: the residual vanishes mod p where its numerator
  does when the common denominator is a unit mod p (`Solve[x == 1/2, x,
  Modulus -> 5]` is `{{x -> 3}}`; it was `{}`, because `Mod` of a Rational is not
  a residue), and a denominator that is not a unit (`1/5` mod 5) leaves Solve
  unevaluated.  Non-polynomial equations and out-of-range moduli leave
  `Solve` unevaluated -- the option is never silently ignored.
- **Modular inequations.** An inequation (or several equations in one
  variable) beside the equations under `Modulus -> p`: every solution is a
  tuple of residues, so `u != v` is decided exactly by `Mod`.  The equations are
  solved alone (one variable: every residue is tested against every atom; no
  equation: every residue tuple, up to 200000) and the solutions where an
  inequation fails are dropped.  `Solve[{x^2 == 1, x != 1}, x, Modulus -> 5]`
  is `{{x -> 4}}`, `Solve[x != 1, x, Modulus -> 5]` lists `0, 2, 3, 4`,
  `Solve[{x^2 + y^2 == 1, x != 0, y != 0}, {x, y}, Modulus -> 7]` the four
  points; Reduce reformats the same answer (`x == 4`).  These stayed
  unevaluated.
- **Modular systems.** `Solve[{system}, {vars}, Modulus -> p]` with **prime** `p`
  solves a polynomial system over the finite field `GF(p)`: a finite-field
  Gröbner basis (`src/poly/gbmod.c`) is computed and its lex triangular form is
  walked with per-variable residue enumeration.  `Solve[{x^2 + y^2 == 1, x == y},
  {x, y}, Modulus -> 7]` -> `{{x -> 2, y -> 2}, {x -> 5, y -> 5}}`; an
  inconsistent system (unit ideal) -> `{}`; an under-determined system
  enumerates the free variables over `GF(p)` (`Solve[{x + y == 1}, {x, y},
  Modulus -> 3]` -> the three points).  A **composite** modulus is not a field,
  so systems with composite `p` are refused (unevaluated); a coefficient whose
  denominator is divisible by `p` (no image in `GF(p)`) is likewise refused.
- Inequalities, and transcendental systems that elimination cannot reduce
  (see above), are reserved for future work and leave `Solve[...]` unevaluated.  When the
  inverse-function specialist's outermost peel succeeds but the inner
  equation is unsolvable and the peel was over `var` itself, Solve returns
  `{{var -> InverseFunction[head][rhs]}}` under `Solve::ifun`.
- **A power with a symbolic exponent** (v0.6951): `g(x)^p == r` with `p` free of
  `x` and not a number is solved as `g(x) == r^(1/p)` on the principal branch,
  under `Solve::ifun`, as the reference does:
  - `Solve[x^p == y, x]` is `{{x -> y^(1/p)}}`;
  - `Solve[(x + c)^p == y, x]` is `{{x -> -c + y^(1/p)}}`.
  These stayed unevaluated before. Numeric exponents keep their own paths: all
  roots for an integer, the radical solver for a rational.
- **A rational power of a transcendental base** (v0.6958): `g(x)^(p/q) == r`, where
  `g` contains `x` inside `Exp`, `Log`, a trig function and so on (`Sqrt[E^(k + x) - c]
  == w`), is solved as `g(x) == r^(q/p)` on the principal branch under `Solve::ifun`,
  the same rule as a symbolic exponent. The radical solver needs an algebraic radicand
  and declines here. This is the inversion of a characteristic curve such as
  `U == -Sqrt[E^(2 (k + x)) - k1^2]`, which stayed unevaluated before. Algebraic
  radicands keep the radical solver: `Solve[Sqrt[x - 1] == 2, x]` is `{{x -> 5}}`.
- **Approximate-number input**: if the equation contains any inexact numeric
  leaf (`Real` / MPFR), it is force-rationalised via the shared preprocessor
  in `src/common.c` before dispatch (so `1.5` becomes `3/2`, `N[Pi]` becomes
  a bit-exact rational, etc.), then the exact bindings produced by the
  specialist are numericalised on the way out -- same `inexact-in /
  inexact-out` contract `Integrate` and the exact-symbolic builtins
  (`Apart`, `Cancel`, `Together`, `Factor`, ...) follow.  The `vars`
  argument is never rationalised.  The preprocessor also tracks the
  *minimum* precision (in bits) across every inexact leaf and uses it
  both as the rationalisation tolerance and as the output precision, so a
  pure 30-digit-MPFR input flows back out at 30 digits, while a mixed
  Real + MPFR input drops to machine precision (the lower of the two)
  -- matching standard inexact-arithmetic semantics.  An unknown is never
  numericalised: an indexed unknown keeps its index on both sides of the
  rules (`Solve[1.5 f[2] == 3, f[2]]` is `{{f[2] -> 2.}}`, not `f[2.]`), so
  `f[2] /. sol` matches.
- Returns the solution set as a `List` of `List` of `Rule` pairs:
  - `{}` -- no solutions.
  - `{{}}` -- tautology (full-dimensional solution set).
  - `{{x -> v1}, {x -> v2}, ...}` -- one inner list per solution.  Multiplicity
    is preserved (repeated roots appear once per unit of multiplicity).
- **Rational-equality canonicalisation**: both sides are run through `Together`
  to combine into single fractions `N1/D1 == N2/D2`, then cross-multiplied to
  `N1*D2 - N2*D1 == 0` and `Collect`-ed in the solving variable before
  dispatch.  This routes equations like `a/x + b == 0` or `1/(x-1) == 2`
  through the polynomial specialist.  Any candidate root that provably zeroes
  one of the cleared denominators is dropped as extraneous (e.g.
  `Solve[x/(x-1) == 2/(x-1), x]` returns `{{x -> 2}}`, not `{{x -> 1}, {x -> 2}}`).
  Symbolic / undetermined denominator values are kept (parametric inputs like
  `Solve[a/x + b == 0, x]` return `{{x -> -a/b}}`).
- **Hidden-zero coefficient stripping**: after `Collect[Expand[...], var]` the
  per-degree coefficients are tested in turn with `PossibleZeroQ` (top down).
  Coefficients that test as zero but are not structurally zero -- e.g.
  `Sqrt[5 + 2 Sqrt[6]] - Sqrt[3] - Sqrt[2]`, recognised through the Stage-2
  numeric ladder -- are folded out and the polynomial is rebuilt at its true
  degree before the fast-path classifier sees it.  Without this pass the
  quadratic formula would divide by such a hidden-zero leading coefficient
  (`Solve[Sqrt[5 + 2 Sqrt[6]] x^2 - Sqrt[3] x^2 - Sqrt[2] x^2 - x - 1 == 0, x]`
  reduces to the linear `-x - 1 == 0` and returns `{{x -> -1}}`).  A
  hidden-zero constant is treated as a tautology
  (`Solve[Sqrt[5 + 2 Sqrt[6]] - Sqrt[3] - Sqrt[2] == 0, x]` returns `{{}}`).
- Per-degree handling for irreducible factors:
  - Degree 1 / 2: closed-form rules. With exact (Gaussian) rational
    coefficients each quadratic root is put `Together`, so the square factor
    `Sqrt[D]` pulls out cancels against `-b` and `2a`:
    `Solve[x^2 - 6 x + 7 == 0, x]` is `{{x -> 3 - Sqrt[2]}, {x -> 3 + Sqrt[2]}}`
    (it was `(6 - 2 Sqrt[2])/2`), and an irreducible one keeps its denominator
    (`(5 - Sqrt[33])/2`).
  - Quadratic in `Reals`: discriminant-aware (the discriminant is expanded
    before its sign is read).  Δ < 0 → no real roots;
    Δ = 0 → the double root is emitted *twice* (multiplicity preserved
    in step with the `Complexes` path); Δ > 0 → two distinct real
    roots.
  - Binomial `a*x^n + b == 0`: all n complex roots, or the real
    radical(s) in `Reals`.  Odd-`n` real branch: `(−b/a)^(1/n)` when
    `−b/a > 0`, `0` when `−b/a == 0`, and `−((b/a)^(1/n))` when
    `−b/a < 0` -- the last case is the *real* `n`-th root, not the
    principal complex one that `Power[base, 1/n]` produces by default.
    Even-`n`: ±r with `−b/a > 0`, `0` with `−b/a == 0`, `{}` with
    `−b/a < 0`.  An undecided sign gives `Surd[−b/a, n]` for odd `n` and ±r
    for even `n`, with the reality condition added at the Reals funnel.  Complex roots (no Reals constraint) are emitted as
    `r * (-1)^(2k/n)` for the principal radical `r = (-b/a)^(1/n)` and
    `k = 0..n-1`, then folded by `Power`'s rational-exponent canonicaliser
    so output matches the reference's standard form (e.g.
    `Solve[x^5 + 1 == 0, x]` returns
    `{{x -> (-1)^(1/5)}, {x -> (-1)^(3/5)}, {x -> -1},
       {x -> -(-1)^(2/5)}, {x -> -(-1)^(4/5)}}`).
  - n-quadratic `a*x^(2n) + b*x^n + c == 0`: substitution `u = x^n` followed by
    two binomial sub-solves; 2n radical roots regardless of `Cubics` / `Quartics`.
  - Degree 3: held `Root[Function[t, p[t]], k]` objects unless `Cubics -> True`.
  - Degree 4: held `Root[]` objects unless `Quartics -> True`, which emits the
    four roots in closed-form radicals via Ferrari's resolvent-cubic method
    (Complexes only; a `Reals` request still yields `Root[]`).
  - Degree ≥ 5: held `Root[]` objects per irreducible factor.
  - **`Reals`/`Integers`/`Rationals` reality filter for `Root[]`.** Held
    `Root[]` objects are emitted with the *full* index range for an irreducible
    factor; a post-dispatch filter at `Solve`'s funnel then drops every solution
    whose bound value is a *provably non-real* number (numericalised to a
    `Complex[re, im]` with a concrete `|im| > 1e-9`). So
    `Solve[x^5 - x - 1 == 0, x, Reals]` returns the single real `Root[.., 1]`
    (not all five), and `Solve[x^6 - x - 1 == 0, x, Reals]` returns two. The
    filter is conservative — real `Root[]` objects, concrete reals, and
    symbolic/parametric values that do not numericalise (e.g. `Sqrt[a]`) are
    kept — and covers polynomial *systems* the same way (complex `Root`-tuples
    are dropped over `Reals`). The default `Complexes` domain is untouched.
- For a **single univariate polynomial equation** (no constraints), the
  `Integers` domain is implemented as a post-pass over the `Reals` output:
  every candidate value is type-checked against `EXPR_INTEGER` /
  `EXPR_BIGINT` and dropped otherwise.  `Rational[p, q]`, irrational
  radicals (`Sqrt[2]`, `Power[2, 1/3]`, ...), held `Root[]` objects, and
  symbolic / parametric residues are *not* trusted to be integer-valued
  and are silently removed.  This means polynomials with one or more
  rational integer roots are returned correctly (`Solve[x^3 - 6 x^2 + 11
  x - 6 == 0, x, Integers]` -> `{{x -> 1}, {x -> 2}, {x -> 3}}` via
  factoring), but polynomials that only have irrational or symbolic
  integer roots return `{}`.  Higher-degree irreducibles default to
  `Root[]` form (`Cubics -> False`, `Quartics -> False`) and therefore
  yield `{}` under `Integers` unless the user opts into radical output.
- **Diophantine solving (`Integers` with constraints).** When the input is a
  polynomial equation (or system) conjoined with inequality / ordering /
  disequation constraints, a dedicated pre-pass (`src/solve/`) finds *all*
  integer solutions:
  `Solve[x^2 + 2 y^3 == 3681 && x > 0 && y > 0, {x, y}, Integers]` ->
  `{{x -> 15, y -> 12}, {x -> 41, y -> 10}, {x -> 57, y -> 6}}`.
  The method is bound propagation to a finite box (explicit bounds, ordering
  chains like `0 < x <= y <= z`, **absolute-value ordering chains** like
  `Abs[x] < Abs[y] < Abs[z] < B`, and an interval-positivity rule that turns a
  sign-definite term of `Σ term == constant` into a per-variable bound, both
  above and — for odd powers, deducing the sign — below). An abs-value ordering
  is the natural way to ask for the *ordered representatives* of a symmetric
  solution set (one per permutation orbit) instead of every permutation: the
  magnitude chain propagates a box onto every variable (`|x| < |y| ≤ B ⟹
  |x| ≤ B-1`) and filters the result to the ordered subset, so
  `Solve[x^3 + y^3 + z^3 == 63 && Abs[x] < Abs[y] < Abs[z] < 10000, {x,y,z},
  Integers]` returns the 6 ordered solutions rather than the 36 permutations of
  the box form. A partial chain (`Abs[x] < Abs[y] < 10000 && Abs[z] < 10000`)
  bounds and orders only the named variables. A variable that
  appears only with **even exponents** is sign-symmetric, so even without a
  sign constraint it is bounded on both sides to `[-B, B]` — this makes the
  unconstrained sum of even powers finite, so
  `Solve[x^2 + y^2 == 25, {x, y}, Integers]` returns all 12 signed pairs
  (and `x^2 + y^2 == 0` the origin) rather than the empty set. Then recursive
  elimination that enumerates all but one variable and solves the last
  *exactly* (integer k-th root, quadratic discriminant, or rational-root),
  every candidate re-verified against the original conjunction. A **single
  separable additive equation** (`Σ g_i(x_i) == c`, e.g. sums of powers, the
  taxicab equation) is instead solved by **meet-in-the-middle** in
  ~`N^ceil(n/2)` work. Only necessary conditions tighten a bound, so an
  exhausted finite search returns `{}` as a proof of no solutions; an input
  that cannot be bounded to a finite box (an unbounded Pell orbit, a
  constraint-free Thue equation) is left **unevaluated** rather than answered
  wrongly. `Solve`SolveIntegers[eqns, vars]` is the independently-testable
  entry point.
  - **`Solve::svars` diagnostic.** If the system carries a symbol in an
    inequality/ordering constraint (`… && d > 0 && d < 100000`) that is not among
    the solve variables — almost always a mistyped variable list, e.g. the `d`
    dropped from `{x, y, z, y}` — `Solve` emits `Solve::svars` ("Equations may not
    give solutions for all \"solve\" variables") rather than silently declining.
    Operator heads and named constants are skipped, and a bare parameter in an
    *equation* (`a x == b`) is not flagged, so the warning is low-noise.
- **Divisor-factoring and reciprocal special forms.** Two shapes that
  positivity cannot bound are still finite once the right identity is applied:
  - A single **bilinear** equation `a*u*v + b*u + c*v + d == 0` (reached by
    eliminating unit-coefficient linear equations — the router tries each pair
    of variables to keep) factors as `(a*u + c)(a*v + b) = b*c - a*d`, so the
    integer solutions come from the **divisors** of that constant with no
    enumeration of `u, v`.  This solves the Pythagorean-with-perimeter case
    `x^2 + y^2 == z^2 && x + y + z == 3000 && 0 < x < y && z > 0` ->
    `{{500, 1200, 1300}, {600, 1125, 1275}, {750, 1000, 1250}}` (with `z > 0`;
    the constraint-free system also admits negative-`z` solutions, which are
    returned when not excluded).
  - A sum of unit fractions `sum 1/x_i == R` with an ordering chain
    `x_1 <= ... <= x_k` bounds the smallest variable to
    `[ceil(1/R), floor(k/R)]` and recurses, the last variable determined
    exactly.  This solves the Egyptian-fraction case
    `4/2027 == 1/x + 1/y + 1/z && 0 < x <= y <= z`.  Because the equation is
    fully symmetric in its variables, **no ordering need be supplied**: with only
    positivity, the ascending representatives are found and every distinct
    permutation of each is emitted (re-verified), so
    `4/5 == 1/x + 1/y + 1/z && x > 0 && y > 0 && z > 0` returns the full
    unordered set (all 12 permutations of `{2,4,20}` and `{2,5,10}`).
  - A separable **odd-power sum** (e.g. `x^3 + y^3 + z^3 == 42`) over a box too
    large for the leaf search is solved by the **divisor method**: because
    `e` is odd, `s = x + y` divides `m = x^e + y^e`, and the power sum in terms
    of `s` and `p = x y` is a degree-`e/2` polynomial, so for each divisor `s`
    of `m` the integer roots `p` give `(x, y)`.  Fixing the remaining variables
    turns the `O(N^2)` inner search into `O(N * factoring)` --
    `x^3 + y^3 + z^3 == 42 && Abs[...] < 10^5` is settled in ~7 s (the search
    space is 8x10^15), and `x^3 + y^3 == 1729 && 0 < x <= y` gives Ramanujan's
    `{{1, 12}, {9, 10}}`.  It applies to any odd exponent (`x^5 + y^5 == 1267`
    -> `{{3, 4}}`); higher powers are admitted only over boxes small enough
    that `m` stays in the fast-factoring range.
  - A **Pell** equation `x^2 - D y^2 == +/-1` (D a positive non-square) is
    solved from the continued fraction of `sqrt(D)`: the fundamental unit
    generates the whole orbit, enumerated up to any explicit bound.
    `Solve[x^2 - 61 y^2 == 1 && x > 0 && y > 0 && x < 10^10, {x, y}, Integers]`
    -> `{{x -> 1766319049, y -> 226153980}}`; the negative Pell
    `x^2 - 3 y^2 == -1` correctly returns `{}` (unsolvable).
  - **Multi-leaf staged elimination.** A variable that appears in exactly one
    equation and is univariate-solvable there is *peeled* -- resolved by an
    exact root per free-variable assignment rather than enumerated -- so a
    system with several "determined" variables reduces to a search over only
    the coupled ones.  The **Euler brick**
    `x^2+y^2==a^2 && x^2+z^2==b^2 && y^2+z^2==c^2 && 0<x<y<z<500 && a,b,c>0`
    peels `a,b,c` (three square roots) and walks only `x<y<z`, returning all
    three bricks in ~1 s, the smallest `(44,117,240;125,244,267)`.
  - **Ordered box + int64 fast leaf.** The search-space guard divides the raw
    box by the factorial of the longest ordering chain, and a degree-≤2 leaf
    over small coefficients is solved in machine integers (GMP fallback on
    overflow), so a genuinely ordered four-variable box is enumerated rather
    than declined: `2(x^2+y^2+z^2+w^2)==(x+y+z+w)^2 && 0<x<=y<=z<=w<1000` and
    the Markov-Hurwitz `x1^2+x2^2+x3^2+x4^2==x1 x2 x3 x4 && 0<x1<=...<=x4<=1000`.
  - **Non-polynomial power-leaf.** When one side is a pure power `m^e` of a
    leaf that appears nowhere else and every other variable is bounded, the
    others are enumerated, the remaining side is evaluated through the
    interpreter (so `Factorial`, `Binomial`, ... work), and `m` is solved by an
    exact integer `e`-th root.  **Brocard's problem** `n! + 1 == m^2 && 0<n<100`
    returns the Brown numbers `n = 4, 5, 7`.
  - **Binary-quadratic conic.** `Y^2 == A X^2 + B X + C` with a perfect-square
    leading coefficient `A` completes to a difference of squares
    `(2 p Y)^2 - (2 A X + B)^2 = 4 A C - B^2` and factors that constant over its
    divisors -- exhaustive, so an empty result is a proof.  Euler's
    `n^2 + n + 41 == y^2` -> `{n -> 40, y -> 41}`; `x^2 - y^2 == 15` ->
    `{{4,1},{8,7}}`.  (A non-square `A` is a genuine Pell conic, left to the
    continued-fraction path.)
  - **Definite binary quadratic (ellipse).** A single 2-variable degree-2
    equation with a **negative** discriminant `delta = B^2 - 4AC < 0` is a compact
    ellipse -- finite, but a rotated one (`B != 0`) escapes the interval bounder.
    Solved as a quadratic in `x` for each `y` in the finite interval where the
    `x`-discriminant `delta y^2 + (2BD - 4AE) y + (D^2 - 4AF)` (a downward
    parabola) is `>= 0`, exhaustively -- so `{}` is a proof:
    `x^2 + x y + y^2 == 7` -> 12 points; `x^2 + x y + y^2 == 2` -> `{}`.
    Negative-definite forms are normalised; linear terms and constraints are
    handled.
  - **Factorable binary quadratic (Runge's simplest case).** A single 2-variable
    equation `A x^2 + B x y + C y^2 + D x + E y + F == 0` whose quadratic part has
    a **cross term** and a perfect-square discriminant `δ = B^2 - 4AC > 0` factors
    into two rational linear forms, so it is a hyperbola with finitely many
    integer points.  Completing the square (via `U = 2Ax + By + D`) reduces it to
    a difference of squares `(2 k U)^2 - V^2 = W` (`k = √δ`,
    `W = -(P^2 + 4 k^2 Q)`, `P = 4AE - 2BD`, `Q = 4AF - D^2`) and factors `W` over
    its divisors — exhaustive, so an empty result is a proof:
    `x^2 + x y - 2 y^2 == 4` -> six points, and `(x - y)(x + 2 y) == 15` -> `{}`
    (a mod-3 obstruction, not a decline).  Handles non-unit square coefficients
    (`2 x^2 + 3 x y - 2 y^2 == 7` -> `{(-3,1),(3,-1)}`) that the conic form above
    cannot.  A non-square `δ` (Pell-type) or `δ ≤ 0` (parabola/ellipse) is
    declined here.
  - **Prouhet-Tarry-Escott -> {}.** Two `k`-element groups with equal power sums
    for degrees `1..k` are the same multiset (Newton's identities); with a strict
    ordering inside each group they are forced equal, so a disequation such as
    `a != d` proves the system empty -- e.g. `a+b+c==d+e+f && ...(deg 2)... &&
    ...(deg 3)... && 0<a<b<c && 0<d<e<f && a!=d` -> `{}` though every variable is
    unbounded.
  - **Unbounded Mordell.** `y^2 == x^3 + k` factors as
    `x^3 = (y - sqrt k)(y + sqrt k)` in `Z[sqrt k]`; the cube factors give the
    COMPLETE integer-point set whenever the descent is sound -- `k < 0`, `|k|`
    squarefree, `k = 2,3 (mod 4)` (units `{+/-1}`, and a mod-8 argument forces
    the two factors coprime), and `3` not dividing the class number of
    `Q(sqrt k)` (so an ideal cube is a principal cube).  So `y^2 == x^3 - 2` ->
    `(3, +/-5)`, `y^2 == x^3 - 13` -> `(17, +/-70)`, and `y^2 == x^3 - 5` -> `{}`
    (proved).  A bounded `x` uses the ordinary leaf search; the half-integer ring
    (`k = 1 mod 4`), `3 | h`, and the real-quadratic case (`k > 0`, infinite units
    -- e.g. `y^2 == x^3 + 3`) are left unevaluated.
  - **Sum of three cubes (`x^3 + y^3 + z^3 == k`, Booker method).** A box-bounded
    sum of three cubes with a fixed nonzero integer `k` is solved by the
    cube-root-mod-`d` method of A. R. Booker ("Cracking the problem with 33"),
    rather than linearly enumerating one variable and factoring the ~`B^3` value
    `k - c^3` (the classical divisor path, whose reach is capped at the ~3×10⁵
    outer budget). Since `k - c^3 = (a+b)(a^2-ab+b^2)`, the divisor `d = |a+b|`
    satisfies `c^3 ≡ k (mod d)`; enumerating the SMALL `d` up to `α·B`
    (`α = ∛2 - 1`) and cube-rooting `k mod d` pins `c` to arithmetic progressions,
    with `{a,b} = (sgn(m)·d ± √((4|m|/d - d^2)/3))/2`. This reaches coordinates
    up to ~10⁶ where the classical path declines, e.g.
    `Solve[x^3 + y^3 + z^3 == 2 && -200000 <= x <= 200000 && … , {x,y,z}, Integers]`
    returns all 195 solutions (including `(162001, -161999, -5400)`) in ~0.4 s.
    Because its `O(α·B · roots)` work also beats the leaf search's `O(B^2)` and
    the classical divisor path's `O(B · factoring)` for *small* boxes, it now
    engages for any non-trivial box (`|coord| > 100`; validated to return the
    identical solution set to the leaf/divisor pipeline over a wide `(k, box)`
    sweep, including the `(a,-a,∛k)` family and signed equations). E.g.
    `x^3 + y^3 + z^3 == 63 && Abs[...] < 10000` drops from ~0.46 s to ~0.02 s,
    and the `|coord| < 5000` box from ~3.9 s (leaf) to ~0.01 s; only a trivially
    small box (already sub-millisecond) is left to the leaf/mitm paths.
    The result is complete (small-coordinate solutions and the `(a,-a,∛k)` family
    covered by a divisor sub-search, the rest by Booker's `d < α·|c|` bound across
    the three roles). Restricted to `|k| < ~10⁹`; a box that would hold a huge
    parametric family (> 200 000 tuples) is declined rather than materialised. The
    underlying "all cube roots of `k` mod `d`" primitive is
    `Solve`CubeRootsMod[k, d]`. Divisors are factored through a smallest-prime-
    factor sieve (built once per solve, O(log d) per `d`) and the coordinate
    arithmetic is 128-bit, extending the reach to coordinates ~10⁷ (e.g. the
    point at 5 821 795 for a radius-6×10⁶ box in ~16 s); a box beyond the divisor
    budget or the candidate backstop declines (unevaluated) rather than running
    unbounded. The detector accepts coefficient `±1` on each cube: a `−v^3` is
    normalised away by the substitution `u = −v` (mirroring that variable's box),
    so `± x^3 ± y^3 ± z^3 == k` over a pure box reduces to the same solver — e.g.
    `Solve[x^3 + y^3 − z^3 == 227 && −200000 <= x,y,z <= 200000, {x,y,z}, Integers]`
    returns `(24579, 51748, 53534)` (the classic `227 = 24579^3 + 51748^3 −
    53534^3`). The sign substitution is used only for a pure box (no orderings /
    disequations), so it stays exact.
    A **global mod-9 obstruction** (`si_solve_three_cubes_mod9`) short-circuits
    the *unbounded* case the Booker box search must otherwise decline: every cube
    is `≡ {−1, 0, 1} (mod 9)`, so `± x^3 ± y^3 ± z^3` can never be `≡ 4` or `5
    (mod 9)`; hence `x^3 + y^3 + z^3 == k` with `k ≡ ±4 (mod 9)` has no integer
    solution at all, and `Solve[x^3 + y^3 + z^3 == 4, {x, y, z}, Integers] ->
    {}` is returned as a proof with **no bound required** (checked before the
    Booker engine, independent of the cube signs).
  - **Sum of like powers = a like power (ordering-aware 128-bit MITM).** A
    single **separable** additive equation `Σ cᵢ vᵢ^k == c₀ y^k` over an ordered
    box is solved by a meet-in-the-middle that improves on the plain int64
    `mitm_solve` in two ways: partial sums are `__int128` (so k-th powers past
    2⁶³ do not force a decline), and the variables are split along their ordering
    chain into a contiguous hash prefix and iterate suffix, enumerating only
    **ordered** tuples (combinations, not the Cartesian product). This is what
    the **Lander–Parkin** quintic needs:
    `Solve[x^5 + y^5 + z^5 + w^5 == r^5 && 0 < x < y < z < w < r < 1000, {x,y,z,w,r}, Integers]`
    returns the complete set — `27^5 + 84^5 + 110^5 + 133^5 = 144^5` (the 1966
    counterexample to Euler's conjecture) and its 2×–6× multiples — in ~6.5 s,
    where the plain MITM rejects the box because its *unordered* iterate product
    (`~10^9`) exceeds the node budget while the *ordered* count (`C(1000,3) ≈
    1.6×10^8`) fits. A modular residue sieve (built from the collected hash sums
    mod a structured `M`, e.g. mod 11/25/31/41 for fifth powers) skips the
    binary search for iterate tuples whose complement residue is unreachable.
    Engages only when it adds capability the plain MITM lacks (values overflow
    int64, or an ordering chain makes an otherwise-too-big iterate side fit); a
    small box is left to the existing path unchanged. Exhaustive over the box, so
    it returns the complete set or a proven `{}`.
  - **Sum of three biquadrates = a biquadrate (Frye's search).** `x^4 + y^4 +
    z^4 == w^4` over a box is searched by Frye's method (R. E. Frye, "Finding
    95800⁴ + 217519⁴ + 414560⁴ = 422481⁴ on the Connection Machine", 1988) — the
    minimal counterexample to Euler's conjecture. A box up to `10^6` cannot be
    exhaustively verified interactively, so this is a **witness search**: it finds
    and returns the minimal solution, ascending in `w`, and declines (never a
    spurious `{}`) if the node budget is spent with nothing found. The number
    theory: for a primitive solution the fourth powers mod 5 force exactly one
    summand `C != 0 (mod 5)`, the other two `A, B` to be multiples of 5, and
    `w != 0 (mod 5)`; then `625 | (w^4 − C^4)` and `N = (w^4 − C^4)/625 = a^4 +
    b^4` is decomposed by scanning `a` over `[~0.841 N^{1/4}, N^{1/4}]`. Extra
    moduli coprime to 5 (whose sum-of-two-fourth-powers residue set is a proper
    subset) and Frye's prime-factor constraint (any odd prime `P != 1 (mod 8)`
    dividing `N` must appear to an exponent `≡ 0 (mod 4)`) prune the `(w,C)`
    pairs before the decompose — all sound necessary conditions, so no real
    primitive solution is dropped. `__int128` throughout, plus a mod-2¹⁶ 4th-power
    fast reject. The full
    `Solve[x^4 + y^4 + z^4 == w^4 && 0 < x < y < z < w < 1000000, {x,y,z,w}, Integers]`
    finds `{x → 95800, y → 217519, z → 414560, w → 422481}` in ~11 min on a
    single modern core (Frye needed a 16384-processor Connection Machine for
    ~33 hours in 1988). Engages only for a box too large for the exhaustive MITM
    (`w > 20000`); a tunable node cap (`MATHILDA_FRYE_MAXNODES`) bounds the
    no-solution case. The target `w` need **not** be two-sided bounded by the
    user: `w^4 = x^4+y^4+z^4` gives a sound magnitude bound `|w| <= (Σ hi^4)^{1/4}`
    from the summand box, so a one-sided box (`w < 500000`) or an unconstrained
    `w` also engage — the search runs on `|w|` and emits **both** signs, each
    filtered by the user's constraints (so `0 < w` keeps only `+w`). Engagement
    is not tractability: a cold scan of a wide window is intrinsically the 1988
    computation, so the fast path is a witness window near the known `w`.
  - **Modular-sieved leaf search (large non-separable boxes).** When the
    ordering-pruned leaf box still exceeds `SI_MAX_NODES` (so the ordinary leaf
    search declines), a single polynomial equation is searched **exhaustively**
    by pruning the innermost enumerated variable to the residues (mod a small
    `M`) for which the leaf equation can vanish — a sound necessary condition, so
    the search stays complete: it returns the full set / a proven `{}` when it
    finishes in the raised budget, and declines (never a partial list) otherwise.
    This closes the gap for big cross-term boxes, e.g.
    `Solve[x^2 + x y + y^2 == z^2 && 0 < x < y < z < 15000, {x,y,z}, Integers]`
    (16386 solutions, ~6 s), validated identical to the ordinary engine on the
    sub-box it can already exhaust.
  - **Fermat's Last Theorem.** `x^n + y^n == z^n` (n >= 3, equal coefficient
    magnitudes, no constant) with `x, y, z` all strictly positive has no
    solutions (Wiles 1995), so this returns `{}` *immediately*, before any
    search and with no need for a finite box:
    `Solve[x^3 + y^3 == z^3 && z > x > y > 0 && x,y,z < 10000, {x,y,z}, Integers]`
    -> `{}` in ~0.4 ms (was ~2.6 s), and the unbounded
    `Solve[x^3 + y^3 == z^3 && x>0 && y>0 && z>0, {x,y,z}, Integers]` -> `{}`
    instantly rather than declining. The check fires only on the exact
    `a^n + b^n == c^n` shape with every lower bound `>= 1`; `n = 2` still returns
    Pythagorean triples, `x^3 + y^3 == z^3 + 1` still solves normally, and a box
    admitting `0` / negatives still enumerates the `(0, a, a)` solutions.
  - **Unbounded Pell -> parametric family.** `x^2 - D y^2 == 1 && x>0 && y>0`
    with no bound returns the fundamental-unit family as a
    `ConditionalExpression` on `C[1] >= 1`:
    `x -> ((x1+y1 Sqrt[D])^C[1] + (x1-y1 Sqrt[D])^C[1]) / 2` and the matching
    `y`, using the fundamental solution `(x1, y1)` from the continued fraction.
  - **Unbounded generalised Pell -> a family per class.** `x^2 - D y^2 == N`
    with `x>0 && y>0`, no bound, and **any `N != +1`** (including negative Pell
    `N = -1`) returns one `ConditionalExpression` family per solution class:
    `x, y -> ((a+b√D)(t+u√D)^C[1] ± (a-b√D)(t-u√D)^C[1]) / (2 or 2√D)`, `C[1] >= 0`,
    where `(t, u)` is the fundamental unit and `(a, b)` the class's minimal
    positive representative. The class representatives come from the **Nagell
    bound** `y ≤ u√(|N|/(2(t±1)))` (a finite search), advanced into the positive
    orthant and reduced by `ε⁻¹` to the minimal member so one class yields one
    family. Exhaustive, so an empty result is a proof:
    `x^2 - 2 y^2 == 7` -> two families with fundamentals `(3,1)`, `(5,3)`;
    `x^2 - 2 y^2 == 5` -> `{}` (a mod-8 obstruction); `x^2 - 3 y^2 == -1` -> `{}`
    (`√3` has even CF period). Without the positivity constraints the family is
    declined (unevaluated).
  - **Homogeneous linear system -> parametric ray.** `n-1` homogeneous linear
    equations in `n` positive unknowns have a one-dimensional integer kernel (the
    generalised cross product, via a fraction-free Bareiss determinant); if the
    primitive kernel vector is entirely positive the solutions are
    `{v_i C[1] : C[1] >= 1}`, otherwise the positive orthant meets the kernel only
    at the origin and there is no positive solution.
  - **General linear system -> HNF integer family.** An unconstrained system of
    `m >= 2` linear equations `A x == b` in `n` unknowns is solved completely
    over `Z` via the Hermite normal form (`HermiteDecomposition`, see the
    linear-algebra reference). With `P A^T == R` (row HNF), the substitution
    `x = P^T y` triangularises the system; forward substitution over the pivots
    with an exact-division test yields a particular solution (a divisibility
    failure is a **proof of no integer solution**, e.g.
    `2 x + 2 y == 3 && x - y == 0 -> {}`), and the free columns of `P^T` (the
    integer kernel lattice) become the parameters `C[k]`:
    `Solve[{x + 2 y + 3 z == 10, x - y + z == 2}, {x, y, z}, Integers]` ->
    `{{x -> 18 + 5 C[1], y -> 8 + 2 C[1], z -> -8 - 3 C[1]}}`. This replaced a
    silent wrong `{}` (the Complexes-oriented linear-system dispatch expressed
    the pivots as a *rational* family in the free variable and then discarded it
    as non-integer). A determined system reads off its unique solution or proves
    `{}`; a *bounded* system (any inequality present) still uses the finite leaf
    search, not this path.
- **Exponential Diophantine (variable exponents).** Equations such as
  `x^a - y^b == 1`, where the exponent is a solve variable, are handled before
  the polynomial stage (which cannot represent `x^a`).  A fully bounded box
  (`2^a - 3^b == -23 && 0 < a < 10 && 0 < b < 10` -> `{{a -> 2, b -> 3}}`) is
  enumerated exactly; the **Catalan** shape `x^a - y^b == +/-1` with bases and
  exponents `>= 2` is settled by **Mihailescu's theorem** -- the unique solution
  is `3^2 - 2^3 = 1`, so
  `Solve[x^a - y^b == 1 && 1 < x < 100 && 1 < y < 100 && a > 1 && b > 1,
  {x, y, a, b}, Integers]` -> `{{x -> 3, y -> 2, a -> 2, b -> 3}}` (and `{}` when
  the box excludes it).  The **fixed-base** Pillai form `P^m - Q^n == +/-1`
  (constant bases `P, Q`, variable exponents) is likewise settled by Mihailescu
  plus the exponent-1 cases, so `3^m - 2^n == 1` -> `{(1,1),(2,3)}` and
  `2^n - 3^m == 1` -> `{(1,2)}` even though `m, n` are unbounded.
- **Elliptic / hyperelliptic curves over a box.** `y^m == f(x)` with a bounded
  `x` (Mordell `y^2 = x^3 + k`, hyperelliptic `y^2 = quartic`) is solved by the
  ordinary bounded search -- enumerate `x`, test that `f(x)` is a perfect
  `m`-th power -- so `y^2 == x^3 - 10000 && 0 < x < 10^5 && y > 0` finds
  `{{25, 75}}` and `y^2 == x^3 - 2` gives Fermat's `{{3, 5}}`.  The *unbounded*
  Mordell curve is solved for every imaginary `k = 2,3 (mod 4)` with `|k|`
  squarefree and `3` not dividing the class number (see the `Z[sqrt k]`
  factorisation above); the half-integer ring, `3 | h`, the real-quadratic case
  `k > 0`, and higher-genus hyperelliptic curves need Mordell-Weil / Baker
  methods and are left unevaluated.
- **Thue equations** `F(x, y) == m` (`F` irreducible homogeneous of degree
  `>= 3`, `m` constant) have finitely many solutions, returned as a plain list
  by the **Tzanakis-de Weger** engine (`src/solvethue.c`): build `K = Q(theta)`
  for a root of `F(t, 1)`, reduce to a unit equation, bound the unit exponents
  by **Baker's linear forms in logarithms** (Waldschmidt) + **de Weger LLL**
  reduction, then enumerate and verify each `(x, y)` exactly. Scope today is a
  **monic** form (`|a0| = 1`) over a real field; out-of-scope inputs
  (`|a0| != 1`, precision out of reach, and the cases below) DECLINE rather than
  guess. **Non-monogenic** fields (`Z[theta] != O_K`) are handled by computing
  `O_K` with **Round 2 (Pohst-Zassenhaus)** and searching for units over the
  `O_K` lattice — so `x^3 - 17 y^3 == 1 -> {(1,0),(18,7)}`,
  `x^3 - 20 y^3 == 1 -> {(1,0),(-19,-7)}`, and the non-monogenic quartic
  `x^4 - 12 y^4 == 1` now solve. **Reducible** forms (`F(x,1)` factors into
  `>= 2` coprime irreducibles) are not Thue equations but still finite: they are
  factored and solved by enumerating the divisor assignments across the factors
  (any `m`) -- so `x^3 - x^2 y - 3 x y^2 - y^3 == 1 -> {(-1,2),(0,-1),(1,0)}` and
  `x^4 - y^4 == 15` returns its four points; a pure power of one factor
  (`(x-y)^3 == 1`, infinitely many) DECLINEs. Fundamental units come from an exact
  coefficient-box search
  certified by p-saturation; for **large-regulator complex cubics** whose unit
  exceeds any box (`Q(cbrt 15)` has a coordinate `30`, `Q(cbrt 41)` a 24-digit
  unit, regulator `56.3`), the box falls back to **Voronoi's algorithm** — a
  walk along the chain of relative minima of `O_K`, polynomial in the regulator
  — which proposes the unit for the *same* p-saturation certifier. So
  `x^3 - 15 y^3 == 1`, `x^3 - 41 y^3 == +-1`, `x^3 - 42 y^3 == 1`,
  `x^3 - 97 y^3 == 1` now return their complete sets (each `{(+-1, 0)}`) instead
  of declining. For **rank-2** fields the box likewise misses an
  intrinsically-large fundamental unit: the monogenic quintic `Q(5^{1/5})`
  (`x^5-5y^5`) is reached by a wider search box, and the signature-(2,1) quartic
  `Q(10^{1/4})` (`x^4-10y^4 == +-1`) by a **rank-2 Voronoi minima walk** in the
  relative-unit direction (`nfvoronoi2.c`) paired with the box's subfield unit —
  again certified by p-saturation (its regulator matches PARI's `bnfinit`).
  - **General `m` (`|m| != 1`).** For a monic form `N(x - theta*y) = F(x,y) =
    m`, so `beta = x - theta*y` is a norm-`m` integer `mu * unit`, with `mu`
    over a finite set of **bounded-norm representatives**.  For a rank-1 complex
    cubic these are enumerated (canonical-orbit box from the fundamental domain
    of the unit + the norm constraint), the Baker/de-Weger bound is made
    μ-aware (the linear form's constant gains the `log(mu^(k)/mu^(j))` term),
    and `beta = mu * prod eps^b` is enumerated per μ.  So `x^3 - 2 y^3 == 2 ->
    {(0,-1)}`, `== 3 -> {(1,-1),(-5,-4)}`, `== 10 -> {(2,-1),(4,3)}`, and
    `== 4/5/9/73/100 -> {}` (proven).  Rank-2 totally-real fields with
    `|m| != 1` still DECLINE.
  - **Totally complex fields (`r1 = 0`, any `m`).** When the field has no real
    embedding the Baker/unit machinery has no real type-index, but no factor can
    be small either: every root `theta_i` is non-real, so for real `x, y`,
    `|x - theta_i y| >= |Im(theta_i)| * |y|`, and
    `|m| = prod_i |x - theta_i y| >= |y|^n * prod_i |Im theta_i|` bounds `|y|`
    **elementarily and rigorously** -- no units, torsion, or Baker bound. Each
    `y` is closed by exact univariate root-finding. So the cyclotomic quartic
    `x^4 + x^3 y + x^2 y^2 + x y^3 + y^4 == 1` (over `Q(zeta_5)`) returns its 6
    points, `x^4 + y^4 == {1, 2, 17, 82}` their `{4, 4, 8, 8}`, `== 3 -> {}`, and
    higher cyclotomics (`Phi_7`, `Phi_10`) likewise.
- **Homogeneous ternary quadratic / Legendre** (`si_solve_ternary_quadratic`,
  `src/solve/solveint_ternary.c`). A single homogeneous diagonal degree-2
  equation in exactly 3 variables over an unbounded domain,
  `a x^2 + b y^2 + c z^2 == 0`, is decided by **Legendre's theorem** rather than
  searched: after clearing the gcd and normalising, solvability is the condition
  that `-1` is a quadratic residue modulo every odd prime factor of the
  opposite-sign coefficient (tested per prime with `mpz_legendre`). An
  unsolvable form returns the **trivial solution** `{{x->0,y->0,z->0}}` — a
  proof of no nontrivial solution, *not* `{}` (matching the reference) — so
  `Solve[x^2 + y^2 == 3 z^2, {x,y,z}, Integers] -> {{0,0,0}}`. A solvable form
  returns the **complete** integer family: `Solve[x^2 + y^2 == z^2, …]` is the
  Pythagorean parametrisation and `Solve[x^2 + y^2 == 2 z^2, …]` the full family
  including the tangent point `(1,1,1)`. The family is the sign/swap orbit of a
  chord/tangent parametrisation from a sum-of-two-squares witness `P0`, unioned
  with the tangent line `C·P0` (whose odd multiples the chord map alone misses);
  it is validated complete + sound against a brute-force oracle for every
  single-representation solvable case. Scope: the symmetric pattern
  `x^2 + y^2 == k z^2` with `k` squarefree and at most one prime factor `== 1
  (mod 4)`; this integer-exact solver keeps its stronger completeness guarantee
  for those cases. Everything it declines — cross terms, non-symmetric `a != b`
  diagonals, and multi-representation `k` (e.g. `65 = 5*13`) — is picked up by
  the **general** ternary solver below.
- **General homogeneous ternary quadratic** (`si_solve_ternary_general`,
  `src/solve/solveint_ternary_general.c`). Any single homogeneous degree-2
  equation in exactly 3 variables with cross terms and/or general coefficients,
  `a x^2 + b y^2 + c z^2 + d x y + e y z + f z x == 0`, over an unbounded domain.
  A non-degenerate ternary quadratic with one rational point is a **genus-0
  curve**, hence rational — the complete solution is a two-parameter family from
  the **chord construction**. The integer symmetric matrix `M` (2× convention,
  `G(v)=v^T M v`) is congruently **diagonalised over Q** (mpq) only to decide
  Legendre solvability and find one witness: the diagonal form is reduced to a
  squarefree, pairwise-coprime, integer `a X^2+b Y^2+c Z^2` and decided by the
  general three-coefficient **Legendre** conditions (`-bc` a QR mod `a`, etc.).
  Anisotropic (definite, or Legendre fails) → the trivial-only
  `{{x->0,y->0,z->0}}` (a proof). Otherwise a witness is found within **Holzer's
  bound** and mapped back to a primitive integer point `P0` (only that *one*
  point is transformed back — the family is built directly in the original
  coordinates, so it never inherits the diagonalisation's denominators). The
  family, `G(V)·P0 − 2(P0^T M V)V` over `V = C[1] e_i + C[2] e_j` with scale
  `C[3]`, plus the tangent line `C[1]·P0`, is the **complete projective**
  solution — every branch is a solution and every integer solution is a rational
  multiple of a family point, exactly the representation the reference / sympy
  return. So `Solve[4 x^2 - 5 y^2 + z^2 == 0, {x,y,z}, Integers]`,
  `Solve[x^2 + 3 x y + 2 y^2 - z^2 == 0, …]` and the multi-representation
  `Solve[x^2 + y^2 == 65 z^2, …]` now solve. Degenerate (rank-deficient) forms,
  a witness beyond the Holzer box, and any linear/constant term decline.
- **Extended ("general") Pythagorean** (`si_solve_general_pythagorean`,
  `src/solve/solveint_pythag.c`). A homogeneous sum of `k >= 3` squares equal to
  a square, `x_1^2 + ... + x_k^2 == y^2` (so `n >= 4` variables; the `k <= 2`
  cases are the binary / ternary solvers). The cone has the rational point
  `(1,0,...,0,1)`, giving the standard stereographic parametric family
  (parameters `C[1..k]`): `x_i -> 2 C[i] C[k]` (`i < k`),
  `x_k -> Σ_{i<k} C[i]^2 - C[k]^2`, `y -> Σ_{i<k} C[i]^2 + C[k]^2`. One family is
  emitted, matching the reference / sympy. So `Solve[x^2 + y^2 + z^2 == w^2,
  {x,y,z,w}, Integers]` and `Solve[x^2 + y^2 + z^2 + w^2 == v^2, …]` solve.
  Weighted summand coefficients decline (a documented follow-up).
- **General binary quadratic — parabolic and hyperbolic families**
  (`si_solve_bqf_parametric`, `src/solve/solveint_bqf_parametric.c`). The two
  unbounded conic types the diagonal Pell paths miss because of a cross term
  `B x y`, for `A x^2 + B x y + C y^2 + D x + E y + F == 0` with
  `delta = B^2 - 4 A C`:
  - **Parabolic** (`delta == 0`): the quadratic part is a perfect square, so the
    curve is a parabola with integer points given by a finite union of
    one-parameter families `{x -> quad(t), y -> quad(t)}`, found by the classical
    congruence method (a residue `u mod |_c|` per family, `_c = sb·sqc·D −
    sqa·E`). So `Solve[x^2 - 4 x y + 4 y^2 - 3 x == 0, {x,y}, Integers]` returns
    two families, and the degenerate parabola `Solve[y == x^2, {x,y}, Integers]`
    the single family `x = t, y = t^2`. Exhaustive over residues, so an empty
    result is a proof.
  - **Hyperbolic** (`delta > 0`, not a perfect square, `D == E == 0`,
    `x>0 && y>0`): a Pell conic whose automorphism group is generated by the
    fundamental unit `(t,u)` of `X^2 - delta Y^2 = 1` acting as the integer,
    determinant-1 matrix `M = [[t - B u, -2 C u],[2 A u, t + B u]]`. Reducing
    `A x^2 + B x y + C y^2 + F == 0` to `X^2 - delta Y^2 == N` (`X = 2A x + B y`,
    `Y = y`, `N = -4 A F`), the finitely many orbit-**base** solutions are found
    by scanning `Y` over the **Nagell bound** `Y <= u*sqrt(|N|/(2(t±1)))` — which
    is INDEPENDENT of the (possibly enormous) fundamental-unit size — mapping each
    `(X,Y)` representative back to `(x,y)` and advancing it into the positive
    quadrant. Each base yields one closed-form `ConditionalExpression` family in
    the fundamental unit (`C[1] >= 0`), exactly as the diagonal Pell path does. So
    `Solve[x^2 - 3 x y + y^2 == 1 && x>0 && y>0, {x,y}, Integers]` returns the
    complete set (six families reproducing `(1,3),(3,1),(3,8),(8,3),…`), and the
    large-discriminant `x^2 - 9 x y + 5 y^2 == 1` (`delta = 61`, fundamental unit
    ≈ 3.5×10⁹) and `x^2 - 1001 x y + 500 y^2 == 1` (`delta = 10⁶`) — which a direct
    `(x,y)` search cannot bound — are solved in sub-millisecond. Perfect-square
    `delta > 0` (rational asymptotes, finite) and `delta < 0` (ellipse, finite)
    are handled by the bounded conic / elliptic paths; general linear `D, E` terms
    in the hyperbolic case decline.
- **Ramanujan–Nagell-type exponential** `x^2 + D == 2^n`
  (`si_solve_ramanujan_nagell`, `src/solve/solveint_rn.c`), handled before the
  MPoly stage (variable exponent). For the class-number-1 imaginary-quadratic
  case — `D` squarefree, `D == 7 (mod 8)` (so 2 splits in the half-integer ring
  `O_K = Z[(1+sqrt(-D))/2]`), and `h(Q(sqrt(-D))) == 1`; for base 2 exactly
  `D = 7` — the factorisation `(x+sqrt(-D))/2 = +- alpha^(n-2)` forces
  `U_{n-2} = +-1` for the Lucas sequence `U_m = U_{m-1} - Q U_{m-2}`,
  `Q = (1+D)/4`. The **Bilu–Hanrot–Voutier primitive-divisor theorem** bounds
  `n <= 32`, so an exact perfect-square scan of that finite window returns the
  complete set: `Solve[2^n - 7 == x^2 && n > 0 && x > 0, {n, x}, Integers] ->
  {(3,1),(4,3),(5,5),(7,11),(15,181)}`. A Lucas cross-check guards the answer;
  an empty result within the gate is a proof, and out-of-scope inputs (base `!=
  2`, `D` not `== 7 mod 8`, `h != 1`) DECLINE (the general linear-forms-in-logs
  route B is a documented future extension, never a guess).
- **Linear Diophantine.** A single **linear** equation is solved through its
  solution lattice (gcd staircase, particular solution + `(n-1)`-vector
  homogeneous basis):
  - Unconstrained -> the full **parametric family**
    `{{x_i -> x0_i + sum_j basis[j][i] C[j+1]}}` with `C[k]` integer
    parameters (`Solve[x + y == 10, {x, y}, Integers]` ->
    `{{x -> C[1], y -> 10 - C[1]}}`); an unsolvable equation
    (`gcd(a)` does not divide `b`) gives `{}`.
  - Over a finite box, an unsolvable equation is reported as `{}` from the gcd
    test (so a large no-solution box is instant).  A solvable box is enumerated
    through the **LLL-reduced solution lattice** (`LatticeReduce`): the search
    is over the coefficient box obtained by projecting the value box through
    the lattice pseudoinverse, so it is small exactly when the coefficients are
    large (few solutions) — e.g. `1000003 x + 999983 y == 7 && Abs[x] < 10^9 &&
    Abs[y] < 10^9` returns its 2000-point arithmetic progression.  A box whose
    dense lattice would yield an intractable number of points is left
    unevaluated rather than truncated.

**Options**:
- `Cubics -> False`: Emit cubic roots as held `Root[]` objects (default).
  `Cubics -> True` switches to closed-form Cardano radicals.
- `Quartics -> False`: Emit quartic roots as held `Root[]` objects (default).
  `Quartics -> True` switches to closed-form Ferrari radicals (Complexes only).
- `InverseFunctions -> Automatic`: Enables the inverse-function specialist
  (default).  Set to `False` to disable the specialist; equations that can
  only be solved through inversion then return unevaluated.
- `GeneratedParameters -> C`: Head used by the inverse-function specialist
  when minting fresh integer-parameter symbols `C[1], C[2], ...`.  Only the
  bare-symbol form is honoured; the `Function` form is reserved.
- `VerifySolutions -> Automatic`: With `VerifySolutions -> True`, every
  returned solution is back-substituted into the equation(s) and dropped when
  `PossibleZeroQ` proves the residual non-zero; solutions that verify or are
  undecidable (`Root[]`, free parameters, `ConditionalExpression`) are kept.
  The default `Automatic` keeps per-specialist verification (e.g. radicals).
- `Modulus -> 0`: With `Modulus -> p` (`2 <= p <= 100000`), solve a
  single-variable polynomial over `Z/pZ` (see **Modular solving** above).

**Domains** (third positional argument): `Complexes` (default), `Reals`
(discriminant / sign filtering), `Integers` (keep provably-concrete integer
roots), and `Rationals` (keep provably-concrete `Integer`/`Rational` roots --
`Solve[x^2 == 4, x, Rationals]` -> `{{x -> -2}, {x -> 2}}`,
`Solve[x^2 == 2, x, Rationals]` -> `{}`).  `Algebraics`, `Booleans`, and
`Primes` are not yet wired and leave `Solve` unevaluated.

```mathematica
In[1]:= Solve[2 x + 3 == 0, x]
Out[1]= {{x -> -3/2}}

In[2]:= Solve[x^2 - 5 x + 6 == 0, x]
Out[2]= {{x -> 2}, {x -> 3}}

In[3]:= Solve[x^2 + 1 == 0, x]
Out[3]= {{x -> -I}, {x -> I}}

In[4]:= Solve[x^2 + 1 == 0, x, Reals]
Out[4]= {}

In[5]:= Solve[(x-1)^2 == 0, x]
Out[5]= {{x -> 1}, {x -> 1}}

In[6]:= Solve[x^4 - 5 x^2 + 4 == 0, x]
Out[6]= {{x -> 1}, {x -> -1}, {x -> 2}, {x -> -2}}

In[7]:= Solve[x^3 + x + 1 == 0, x]
Out[7]= {{x -> Root[Function[1 + #1 + #1^3], 1]}, ...}

In[8]:= Solve[Sin[x] == 0, x]
Out[8]= Solve[Sin[x] == 0, x]

In[9]:= Solve[a/x + b == 0, x]
Out[9]= {{x -> -a/b}}

In[10]:= Solve[1/(x-1) == 2, x]
Out[10]= {{x -> 3/2}}

In[11]:= Solve[x/(x-1) == 2/(x-1), x]
Out[11]= {{x -> 2}}             (* x = 1 dropped as extraneous *)

In[12]:= Solve[x^2 - 5 x + 6 == 0, x, Integers]
Out[12]= {{x -> 2}, {x -> 3}}

In[13]:= Solve[x^2 - 2 == 0, x, Integers]
Out[13]= {}                     (* Sqrt[2] is not an Integer *)

In[14]:= Solve[1.5 x + 3 == 0, x]
Out[14]= {{x -> -2.0}}          (* approximate-in / approximate-out *)

In[15]:= Solve[{1.5 x + y == 4.5, x - y == 0.5}, {x, y}]
Out[15]= {{x -> 2.0, y -> 1.5}}

In[16]:= Solve[N[Pi, 50] x == 1, x]
Out[16]= {{x -> 0.31830988618379067...}}   (* 50-digit MPFR result *)

In[14]:= Solve[x^3 + 1 == 0, x, Reals]
Out[14]= {{x -> -1}}            (* real cube root, not (-1)^(1/3) *)

In[15]:= Solve[x^3 - 6 x^2 + 11 x - 6 == 0, x, Integers]
Out[15]= {{x -> 1}, {x -> 2}, {x -> 3}}

In[16]:= Solve[3 x + 2 y == 11 && x + y == 12, {x, y}]
Out[16]= {{x -> -13, y -> 25}}

In[17]:= Solve[a x + c == 1 && b x - d y == 2, {x, y}]
Out[17]= {{x -> (1 - c)/a, y -> (-2 a + b - b c)/(a d)}}

In[18]:= Solve[3 x + 2 y == 11, {x, y}]
Solve::svars: Equations may not give solutions for all "solve" variables.
Out[18]= {{y -> 11/2 - 3 x/2}}     (* x is free; only y has a rule *)

In[19]:= Solve[3 x + 2 y == 11 && x + y == 12 && 3 x + y == 32, {x, y}]
Out[19]= {}                        (* over-determined, inconsistent *)
```

**v0.6036.** In one variable, `Solve[{eqn}, x]` is `Solve[eqn, x]` (`Solve[{Log[y] == 3}, y]` is `{{y -> E^3}}`). The exponential-kernel stage (`u = E^(c x)`) hands a u-equation that is algebraic but not polynomial to the radical solver.

- **Lambert W** (v0.6490). An equation with one var-containing term
  `k (a x + b) Π Bᵢ^{Mᵢ(x)} + c == 0` (Bᵢ free of x, Σ Mᵢ Log[Bᵢ] = p x + q linear), or
  the sum form `L(x) + k Π Bᵢ^{Mᵢ(x)} + c == 0` with L linear, is solved as
  `x = ProductLog[n, Z]/p - b/a`, Z = -c p e^{p b/a - q}/(k a). Over `Complexes`
  every branch: `ConditionalExpression[ProductLog[C[1], Z] …, C[1] ∈ Integers]`;
  over `Reals` with real Z: W₀ for Z ≥ 0, W₀ and W₋₁ on [-1/e, 0), `{}` below -1/e;
  otherwise W₀ with `Solve::ifun`. `Solve[x Exp[x] == 1, x]` is `{{x -> ProductLog[1]}}`,
  `Solve[x == Exp[-x], x]` likewise, `Solve[x 2^x == 3, x, Reals]` is
  `{{x -> ProductLog[3 Log[2]]/Log[2]}}`.
- A one-element equation list in one variable (`Solve[{eqn}, {x}]`) no longer
  mutates its input: a declined call keeps its equation (it printed `Solve[{Null}, {x}]`).

**Domain from `Element` constraints (v0.6492).** When every variable is
constrained by `Element[v, Integers]` among the equations (and no other domain
is given), Solve treats the system as Diophantine:
`Solve[{x^2 - 61 y^2 == 1, Element[x, Integers] && x > 0 && Element[y, Integers] && y > 0}, {x, y}]`
gives the Pell family, indexed by `Element[C[1], Integers] && C[1] >= 1`.

**Wave 5 (2026-11).** `Solve::ifun` is reported once per top-level `Solve` call.

## Reduce

**Element conditions as the domain (`solve_canon_element_domain`).**
`Element[v, D]` conjuncts that name every variable act as the domain argument.
For the Reals this holds when every value of the statement is real at real
arguments:
- `Reduce[3 + 2 x > 5 && Element[x, Reals], x]` is `x > 1`;
- `Reduce[Element[x, Integers] && x^2 < 5, x]` is
  `x == -2 || x == -1 || x == 0 || x == 1 || x == 2`.

Otherwise:
- **A pure-inequality statement** without `Abs`/`Re`/`Im`/`Arg`/`Conjugate` is
  reduced over the Reals, since an inequality compares real quantities:
  `Reduce[Log[x] < 1 && Element[x, Reals], x]` is `0 < x < E`.
- **A Complexes answer that is a disjunction of points** keeps the points with
  a provably real value: `Reduce[Sqrt[x + 5] == x - 1 && Element[x, Reals], x]`
  is `x == 4`.

**The real root `Surd` (`src/solve/solve_surd.c`).** A statement with
`Surd[g, n]` of a variable-dependent `g` is reduced as
`Exists[u, stmt' && u^|n| == g (&& u >= 0 for even n, && u != 0 for n < 0)]`
over the Reals. With no domain, or over the Complexes, this applies when every
variable and parameter occurs inside a Surd argument, so all of them are real.
- `Reduce[Surd[x, 3] == -1, x]` is `x == -1`.
- `Reduce[Surd[x, 3] < -1, x, Reals]` is `x < -1`.
- `Reduce[Surd[x, 2] < 2, x, Reals]` is `0 <= x < 4`.
- `Reduce[Surd[x^2, 3] == -4, x]` is `False`.
- `Reduce[x^(1/3) == -1, x, Reals]` stays `False` (the principal power).

**Principal-branch inverses over the Complexes.** A single equation in one
variable whose heads are holomorphic (`Log`, radicals `u^(p/q)`, the inverse
trigonometric and hyperbolic functions, `ProductLog`; no `Abs`, `Floor`/`Mod`,
piecewise selector or `Re`/`Im`/`Arg`/`Conjugate`) stays on the Complexes
path with no domain given. Before, the real sign diagram took it, and that
cannot see a non-real solution: `Reduce[Log[x] == I Pi, x]` was `False`. Solve
inverts it now, keeping a root only when the right side lies in the range of
the principal branch:
- `Log`: `-Pi < Im[c] <= Pi`. `Reduce[Log[x] == I Pi, x]` is `x == -1`,
  `Log[x] == -I Pi` is `False`, `Log[x] == 2 + I Pi/2` is `x == I E^2`, and
  `Log[x^2] == I Pi` is `x == -I || x == I`.
- `ArcSin`/`ArcCos`/`ArcTan`: a vertical strip with half of each edge. The
  `ArcTan` edges are `Re == -Pi/2` with `Im < 0` and `Re == Pi/2` with `Im > 0`
  (they were swapped in Solve's condition too).
- `Sqrt`, `x^(1/n)`: the sector `-Pi/n < Arg <= Pi/n`. `Sqrt[x] == I` is
  `x == -1` and `Sqrt[x] == -I` is `False`.
- `ProductLog[k, _]`, the other inverse hyperbolics and `ArcCot`/`ArcSec`/
  `ArcCsc`: a numeric `c` is in the range iff `F^-1[F[c]] == c`, formed exactly
  and decided at 30 digits. So `ProductLog[x] == -2` is `False` in Solve and in
  Reduce, `ArcCosh[x] == -1` is `False`, and `ProductLog[x] == I Pi/2` is
  `x == -Pi/2`.
- A root with a free parameter that Solve cannot verify carries its residual
  check: `Reduce[Sqrt[x] == a, x]` is `0 == -a + Sqrt[a^2] && x == a^2`, as in
  the reference. A Solve "every value" answer (`{{}}`) is passed on only when
  the residual is identically zero, so `Reduce[Sqrt[z^2] == z, z]` is left
  unevaluated rather than `True`.

**Audit wave 4.** When the engines decline: `lhs != rhs` in one variable over the complexes is the complement of the points of `lhs == rhs`; a product equal to 0 is the union of its factors' zero sets; over the reals a linear inequality with a parametric coefficient and a quadratic equation with parametric coefficients are split on the sign of the coefficient / discriminant; over the integers a bounded statement (bounds from the real projection, or from its inequality conjuncts) is enumerated (`Reduce[Mod[x, 3] == 1 && 0 < x < 10, x, Integers]`). Quantifiers inside And/Or/Not are eliminated first (`Reduce[ForAll[x, x^2 >= 0] && a > 0, a, Reals]` is `a > 0`). Cell samples are exact, so bounds past the machine integers and narrow cells (`0 < x < 10^-10`) are handled.

**Equations with inequations, parameters kept (issue #319; `src/solve/reduce_ineq.c`).**
Reduce returns the exact set, so an inequation cannot be dropped as Solve drops
it. When the zero-dimensional engine declines (parameters, a positive-dimensional
or periodic solution set, inequations alone), every conjunction of the statement's
DNF is reduced like this. Its equations are reduced alone by a nested Reduce, which
gives the complete answer with its parameter cases. In each branch of that answer,
the equalities `s == v` are substituted into each inequation `p != 0`. Because the
branch's values are defined there, `V != 0` is equivalent to
`Numerator[Together[V]] != 0`. An identically zero numerator empties the branch,
and a non-zero constant satisfies it. Any other numerator is a condition on the
branch: the product of its distinct irreducible factors (`b^e` with `e > 0` counts
as `b`), leaving out a factor the branch already states non-zero, grouped with
the conditions it shares a symbol with. A group in one symbol takes the form a
nested Reduce gives it. A condition on a family's integer parameter is decided over
the Integers where possible. An inequation `p/q != 0` contributes `p != 0` and
`q != 0`.

- `Reduce[{a x == b, x != 0}, x]` is
  `(a != 0 && x == b/a && b != 0) || (a == 0 && b == 0 && x != 0)`;
  `Reduce[a x == 0 && x != 1, x]` is `(a != 0 && x == 0) || (a == 0 && -1 + x != 0)`
  (it was `x == 0`, which lost the `a == 0` case: the zero-dimensional engine
  solves the equations with Solve's generic answer, so it now declines an equation
  with a parameter); `Reduce[{x^2 == a, x != 0}, x]` is
  `(x == -Sqrt[a] && a != 0) || (x == Sqrt[a] && a != 0)`;
  `Reduce[x^2 == 1 && x != a, x]` is `(x == -1 && 1 + a != 0) || (x == 1 && -1 + a != 0)`.
- `Reduce[x != y, {x, y}]` is `x - y != 0`, and `Reduce[x != y != z, {x, y, z}]` is
  `(x - y) (x - z) (y - z) != 0`. `Unequal` with three or more arguments means
  pairwise distinct and is spelled that way before any engine runs.
- `Reduce[Implies[x == 1, y == 2], {x, y}]` is `-1 + x != 0 || y == 2`;
  `Reduce[x y == 1 && x != 1, {x, y}]` is `x != 0 && y == 1/x && -1 + x != 0`;
  `Reduce[Sin[x] == 0 && x != 0, x]` keeps `x == Pi + 2 Pi C[1]` and adds
  `C[1] != 0` to `x == 2 Pi C[1]`.
- Over the Reals, the same engine runs after the sign diagrams and the CAD, with
  nested Reduce calls over the Reals. An ordering inequality beside the
  equations is imposed the same way: on each branch it is substituted
  (`x > 0` on `x == b/a` is `b/a > 0`) and reduced, with the branch's other
  conditions, by a nested Reduce over the Reals in their symbols, parameters
  first: `Reduce[{a x == b, x > 0}, x, Reals]` is
  `(a < 0 && b < 0 || a > 0 && b > 0) && x == b/a || b == 0 && a == 0 && x > 0`.
  Every value must be real there, so an inequation whose substituted value holds
  a radical or a Log of a symbol is decided the same way rather than by its
  numerator (`Reduce[{x^2 == a, Sqrt[x] != 0}, x, Reals]` is
  `a > 0 && x == Sqrt[a]`; it kept the branch `x == -Sqrt[a]`, where `Sqrt[x]` is
  not real).

**One polynomial equation with real parameters (`src/solve/reduce_realparam.c`).**
`Reduce[p == 0, x, Reals]` with `p` a polynomial in `x` whose coefficients are
polynomials in symbolic parameters stayed unevaluated (`Reduce[a x == b, x,
Reals]`), and so did every statement built on it (`{a x == b, x != 0}`). Over the
Reals every symbol is real, and the answer is a case split on the parameters:

- Degree at most two, any number of parameters: the leading-coefficient case
  tree (`c_n == ... == c_{k+1} == 0 && c_k != 0`, stopping at a coefficient that
  is a non-zero number), with the discriminant split at degree two (two roots
  `(-c1 ± Sqrt[D])/(2 c2)` where `D > 0`, one where `D == 0`). The conditions of
  each branch are reduced over the parameters by a nested Reduce over the Reals
  (kept as they are when it declines), and a parameter the condition pins is
  substituted into the roots. `Reduce[a x == b, x, Reals]` is
  `a != 0 && x == b/a || b == 0 && a == 0`;
  `Reduce[a x^2 + x + 1 == 0, x, Reals]` is
  `(a < 0 || 0 < a < 1/4) && (x == (-1 - Sqrt[1 - 4 a])/(2 a) || x == (-1 + Sqrt[1 - 4 a])/(2 a)) || a == 1/4 && x == -2 || a == 0 && x == -1`.
- Degree three and more, one parameter: a cylindrical decomposition of the
  `(a, x)` plane. The number of real roots is constant between consecutive real
  roots of `c_n(a) Discriminant[p, x](a)`; on each such interval it is counted
  (`CountRoots`) at an exact rational sample, and the roots are
  `Root[p, 1], ..., Root[p, m]` (real roots come first in `Root`'s order); at each
  critical value the equation is specialised and reduced.
  `Reduce[a x^3 + x + 1 == 0, x, Reals]` is
  `a < -4/27 && x == Root[1 + #1 + a #1^3 &, 1] || a == -4/27 && (x == -3/2 || x == 3) || -4/27 < a < 0 && (x == Root[..., 1] || x == Root[..., 2] || x == Root[..., 3]) || a == 0 && x == -1 || a > 0 && x == Root[..., 1]`,
  as in the reference.
- A product is the union of its factors' solutions, a parameter factor
  contributing its vanishing (`Reduce[a (x - 1) (x - 2) == 0, x, Reals]` is
  `a == 0 || x == 2 || x == 1`); a denominator free of `x` adds its
  non-vanishing (`Reduce[x/a == 1, x, Reals]` is `a != 0 && x == a`).
- Degree three and more with several parameters, a coefficient that is not a
  polynomial in the parameters, or several equations decline.

Every answer was checked at every point of a parameter grid against the
parameter-free Reduce of the specialised statement.

**Radical, Log and inverse-trig inequations.** Over the default domain an
equation or inequation is a statement about complex values; only what appears
algebraically in an ordering inequality is real. `Reduce[Sqrt[a] != 0, a]` gave
`a > 0`: a statement holding `Sqrt`, `Log`, a fractional power or a bounded
inverse trig function of the variable was routed to the real sign diagrams,
which impose real values (`Sqrt[-1] = I != 0`, so `a = -1` belongs to the set).
An And / Or of equations and inequations with no ordering inequality now takes
the Complexes path, as with an explicit `Complexes` domain, in one variable or
several (`Reduce[Sqrt[x] != y, {x, y}]` is `Sqrt[x] - y != 0`); in one variable
each such atom is replaced by its exact solved form over the Complexes
(the complement of `Reduce[lhs == rhs, x, Complexes]` for an inequation, when that
is finitely many points), also beside an ordering inequality:

- `Reduce[Sqrt[a] != 0, a]` is `a != 0`, `Reduce[Sqrt[a] != 1, a]` is
  `-1 + a != 0`, `Reduce[Sqrt[a] != -1, a]` is `True` (principal `Sqrt`),
  `Reduce[Log[a] != 0, a]` is `-1 + a != 0`, `Reduce[Log[x] != 1, x]` is
  `-E + x != 0`, `Reduce[Sqrt[a] == I && a != 2, a]` is `a == -1` (it was `False`);
- `Reduce[Sqrt[a] != 0 && a < 5, a]` is `a < 0 || 0 < a < 5` (it was
  `0 < a < 5`), `Reduce[Log[a] != 0 && a < 5, a]` is `a < 1 || 1 < a < 5`;
- over the Reals the values must be real: `Reduce[Sqrt[a] != 0, a, Reals]` is
  `a > 0`, and a principal power with a non-integer exponent is not real at a
  negative base, odd roots included (`(-8)^(1/3)` is `1 + I Sqrt[3]`; the real
  root is `Surd`): `Reduce[a^(1/3) != 0, a, Reals]` is `a > 0` (it was `a != 0`),
  `Reduce[a^(2/3) != 1, a, Reals]` is `0 <= a < 1 || a > 1`, and
  `Reduce[a^(1/3) > 0, a, Reals]` is `a > 0` (it was unevaluated).

Each answer was checked at a grid of complex and real points.

**Boolean combinations over the Complexes (2026-11-28; `src/solve/reduce_cxbool.c`).** A statement built with `And`, `Or`, `Not`, `Implies`, `Xor`, `Xnor`, `Equivalent`, `Nand`, `Nor` from univariate polynomial equations and inequations with exact numeric coefficients is decided by one algorithm. The squarefree parts of the atoms `p_i = lhs - rhs` are refined into a gcd-free basis `b_1, ..., b_m` (pairwise coprime, the gcd taken over the coefficient field, `Extension -> Automatic`; the power of the variable splits off as in a squarefree factorization). All roots of one `b_j` give every atom the same truth value (`p_i(r) == 0` iff `b_j` divides `p_i`). The formula is evaluated on each `b_j` and at a generic point. A generically false formula is the disjunction of `x == r` over the roots of the `b_j` where it holds, in canonical order. A generically true one is the generic set minus the roots where it fails, spelled `b_j1 b_j2 ... != 0` (monic, cleared of integer denominators). When a coefficient is not algebraic (`E`, `Pi`, `Log[2]`), the gcd treats it as an indeterminate, so each coprimality verdict is certified by a nonzero resultant; an undecided one declines.
- `Reduce[x != 0 && x != 1, x]` is `(-1 + x) x != 0`; `Reduce[x != 0 || x == 0, x]` is `True`; `Reduce[x^2 == 1 && x != 1, x]` is `x == -1`; `Reduce[x^2 - 1 != 0 && x^3 - 1 != 0, x]` is `(-1 + x) (1 + x) (1 + x + x^2) != 0`; `Reduce[x^2 + 1 != 0 && x != I, x]` is `(-I + x) (I + x) != 0`; `Reduce[Xor[x == 1, x^2 == 1], x]` is `x == -1`; `Reduce[x == 2 || x == I || x == -1 || x == 1/2, x]` is `x == -1 || x == I || x == 1/2 || x == 2`.
- A single inequation takes the same form: `Reduce[x^2 != 1, x]` is `-1 + x^2 != 0` (it was `x != -1 && x != 1`), `Reduce[x != 1/2, x]` is `-1 + 2 x != 0`, and `Reduce[x != 0, x]` is `x != 0`. A single equation is left to the polynomial-equation engine.
- Conjuncts of a top-level `And` (or disjuncts of an `Or`) free of the variable are a parameter condition, reduced over their own symbols: `Reduce[x != 0 && x != 1 && y == 2, x]` is `y == 2 && (-1 + x) x != 0`, `Reduce[x != 0 || y == 2, x]` is `y == 2 || x != 0`. (`Reduce[x != 0 && y == 2, x]` and `Reduce[x^2 == 1 && y == 2, x]` were `False`.)
- The answer is fully reduced: `Reduce[Implies[x == 0, x == 1], x]` is `x != 0` and `Reduce[x != 2 || x != 3, x]` is `True`.
- `Reduce[{}]` is `True` (the empty conjunction).


Reduces a statement of equations and inequalities to a complete, quantifier-free
logical description of its solution set.

- `Reduce[expr, vars]`: reduce `expr` over the complex numbers (default). An
  ordering inequality (`<`, `<=`, `>`, `>=`) holds only where its sides are
  real, so with no domain the quantities that appear **algebraically** in an
  inequality are taken real and everything else stays complex (as in the
  reference). A variable that occurs through `Plus`, `Times` or a numeric power
  in some inequality is real: `Reduce[-5 < 3 x + 7 <= 22, x]` solves as over
  `Reals`. A variable that occurs in the inequalities only inside a
  non-algebraic subterm (`3^x`, `E^x`, `Sin[x]`, `Abs[x]`, `Log[x]`, `Floor[x]`)
  stays complex, and the subterm is the real quantity: each such subterm is
  replaced by a real stand-in, the statement is reduced over the Reals, and the
  subterms are put back (`src/solve/reduce.c`, `reduce_cx_ineq`). A real
  quantity the answer does not constrain is stated real. Equations (`==`) and
  `Unequal` (`!=`) keep the `Complexes` default; an `And` whose inequality and
  equation conjuncts share no variable is reduced group by group. Examples
  (reference values): `Reduce[x^2 > -1]` is `Element[x, Reals]`;
  `Reduce[3^(x + 2) > 3^x]` is `3^x < 3^(2 + x)` (the reference writes
  `Element[3^x, Reals] && 3^(2 + x) > 3^x`), not `True` -- it fails at
  `x = I Pi/Log[3]`; `Reduce[E^x + 1 > E^x]` is `Element[E^x, Reals]`;
  `Reduce[Exp[x] > 0]`, `Reduce[Abs[x] > 1]`, `Reduce[Sin[x] > 2]` stay as they
  are; `Reduce[x^2 == -1 && y > 0]` is `(x == -I || x == I) && y > 0`.
  `Resolve`/`Reduce` of a quantified statement over the default domain declines
  when a bound variable is complex in this sense
  (`Resolve[ForAll[x, 3^(x + 2) > 3^x]]` stays unevaluated, as in the
  reference). With an explicit variable the complex inversion is not done:
  `Reduce[3^(x + 2) > 3^x, x]` gives the same `3^x < 3^(2 + x)` where the
  reference solves `Im[x] == 2 Pi C[1]/Log[3]`.
- `Reduce[expr, vars, dom]`: reduce over `dom` (`Complexes`, `Reals`, `Integers`,
  or `Rationals`).
- **Variables pinned real over `Complexes`** (v0.6139). An ordering inequality asserts that its value is real. So an atom linear in one variable alone (`x > 0`, `2 x + 1 <= 3`) makes that variable real. When every variable is pinned that way, the statement is reduced over the reals: `Reduce[x > 0 && y < 0 && x == y, {x, y}, Complexes]` is `False`, as in the reference. `x^2 < 1` and `x + y > 0` pin nothing (`x = I` satisfies the first) and stay on the complex path.
- `Reduce[expr]`: the variables are **inferred** from `expr` (every free symbol,
  excluding named constants such as `Pi`/`E`/`Degree`, domain symbols, and
  reserved literals; listed alphabetically), so `Reduce[x^2 < 1]` is
  `Reduce[x^2 < 1, {x}]`.
- `Reduce[expr, dom]`: a domain symbol (`Reals`, `Complexes`, `Integers`,
  `Rationals`) in the second slot is read as the **domain**, with the variables
  inferred — so `Reduce[x^2 < 1, Reals]` is `Reduce[x^2 < 1, {x}, Reals]`. (A
  non-domain symbol in the second slot is a variable, as before.)

`expr` is a logical combination (`&&`, `||`, `!`, `Implies`, `Xor`, chained
`Inequality`) of equations (`==`, `!=`) and inequalities (`<`, `<=`, `>`, `>=`).
A **list** `{e1, e2, …}` in the `expr` slot is taken as the conjunction
`e1 && e2 && …`, so `Reduce[{x + y == 3, x - y == 1}, {x, y}]` is the same as
`Reduce[x + y == 3 && x - y == 1, {x, y}]` (matching `Solve`'s list form).
Unlike `Solve` — which returns the generic solution of equations as a list of
rules and drops the degenerate cases — `Reduce` returns an `And`/`Or` tree of
relations describing the **whole** solution set, including every parametric and
degenerate branch, and it handles inequalities over the reals.

**Attributes**: `Protected`. Arguments are evaluated (not held).

**Messages**: `Reduce` internally re-enters `Solve` for inverse-function
equations (trig/hyperbolic/exponential/log). Because `Reduce` *is* the
complete-solution path, it suppresses the `Solve::ifun` advisory ("use Reduce
for complete solution information") that a bare `Solve` would emit — the advice
is moot from inside `Reduce`. Genuine `Solve` diagnostics (`Solve::svars`,
`Solve::nsdim`, …) are not suppressed.

**Status**: implemented incrementally per `docs/notes/REDUCE_PLAN.md`. Landed so far:

- **Front-end + normal-form layer**: argument parsing, a `Reduce::ivar`
  diagnostic for an invalid variable specification, and a `True`/`False`
  short-circuit for statements that decide (constant relations and their logical
  combinations, e.g. `Reduce[x == x, x] -> True`, `Reduce[3 < 2, x] -> False`).
- **Univariate polynomial equations over Complexes** (the complete solution
  set): every leading-coefficient-vanishing branch is kept, so the answer is the
  full parametric case tree rather than Solve's generic solution. Examples:
  `Reduce[a x == b, x] -> (a != 0 && x == b/a) || (a == 0 && b == 0)`;
  `Reduce[a x == 0, x] -> (a != 0 && x == 0) || a == 0` (the `a == 0` branch's
  residual vanishes identically, true for all x);
  `Reduce[x^2 == 4, x] -> x == -2 || x == 2`;
  `Reduce[x^2 == -1, x] -> x == -I || x == I`;
  `Reduce[a x^2 + b x + c == 0, x]` yields the full three-level split.
- **Univariate transcendental Log/Exp equations** (`reduce_eq_transcendental`):
  a single invertible logarithmic/exponential equation is routed back through
  `Solve` (which combines the logs and inverts the `Exp` kernel) and its
  rule-list rendered as an `Or` of `cond && var == value` conjuncts, where
  `cond` is the periodic `Element[C[1], Integers]` family or the principal-`Log`
  strip `-Pi < Im[C[1]] <= Pi`. Examples:
  `Reduce[Exp[2 t] - 3 Exp[t] + 2 == 0, t] -> (C[1] ∈ Integers && t == 2 I C[1] Pi) || (C[1] ∈ Integers && t == Log[2] + 2 I C[1] Pi)`.
- **A sum of logarithms with parameters** (`src/solve/reduce_logsum.c`), over
  the Complexes, is not routed through Solve: the fused root
  (`Log[a] - Log[b] -> Log[a/b]`) holds only where the principal branches add
  up, and misses the solutions where its denominator vanishes.
  `Reduce[Log[2 t] - Log[x + t] == C[1], t]` gave
  `-Pi < Im[C[1]] <= Pi && t == -E^C[1] x/(-2 + E^C[1])` (and then no condition
  at all, the user's `C[1]` being taken for a generated parameter); both are
  wrong: at `C[1] = 3 I`, `x = I (2 - E^(3 I))/2` the root leaves a residual
  `-2 Pi I`, and `x == 0, C[1] == Log[2]` (every `t != 0`) was lost. For
  `sum k_i Log[u_i] + R` (integer `k_i`, `u_i` rational in `t`, at least two
  logs), exponentiating is a necessary condition, `prod u_i^k_i == E^-R`; its
  numerator is reduced by Reduce over the Complexes (every parameter case), and
  on each branch the equation itself is imposed: at a root, the residual there
  vanishes (left unsolved, as the reference leaves it) and every `u_i` is
  finite and non-zero; where `t` is free, the residual with the branch's values
  must simplify to an expression free of `t`, which must vanish. A factor that
  never vanishes (`E^C[1]`) is dropped from every condition. Now
  `(t != 0 && x == 0 && C[1] == Log[2]) || (x != 0 && -2 + E^C[1] != 0 && 0 == -C[1] - Log[-2 x/(-2 + E^C[1])] + Log[-2 E^C[1] x/(-2 + E^C[1])] && t == -E^C[1] x/(-2 + E^C[1]))`,
  the reference's answer. Checked against the equation at 48 `(x, C[1])`
  points, at the root and off it.
  The route also runs as a fallback in the reals branch after the sign-diagram
  engines decline, so real-domain log identities such as
  `Reduce[Log[x^2] == 2 Log[-x], x, Reals] -> x < 0` are unaffected, and
  ordinary polynomials keep their leading-coefficient split.
- **Univariate transcendental trigonometric / hyperbolic equations** (same
  `reduce_eq_transcendental` renderer), on both the Complexes and Reals branches,
  rendered as an `Or` of `Element[C[k], Integers] && y == …` conjuncts (or
  `True`/`False` for a parity identity / contradiction). Two residual shapes are
  routed back through `Solve`:
  - a **single** forward circular-trig equation `f[A(x)] == c`, `f ∈
    {Sin, Cos, Tan, Cot, Sec, Csc}` (`reduce_is_circular_trig_resid`), or a
    single hyperbolic / pure-exponential one (`reduce_is_hyp_resid`,
    `reduce_is_pure_exp_resid`). Previously the Complexes engine echoed the
    polynomial residual and the Reals sign diagram was unsound
    (`Reduce[Sin[x]==1/2, x, Reals]` wrongly `False`, `Reduce[Sin[x]==0, x,
    Reals]` wrongly `True`). Now `Reduce[Sin[x] == 1/2, x] -> (C[1] ∈ Integers
    && x == 2 C[1] Pi + 5/6 Pi) || (C[1] ∈ Integers && x == 2 C[1] Pi + 1/6
    Pi)`;
  - a **two-argument** trig/hyperbolic residual (`reduce_has_trig_pair`), which
    `Solve` reduces as `f[A(y)] ± g[B(y)] == c` (see `Solve` above):
    `Reduce[Tan[x+y]-Tan[x-2y]==0, y] -> (C[1] ∈ Integers && y == Pi/3 + 2 C[1]
    Pi/3) || (C[1] ∈ Integers && y == 2 C[1] Pi/3)`;
    `Reduce[Sec[x+y]-Tan[x+y]==0, y] -> False`;
    `Reduce[Tan[x+y]+Tan[-x-y]==0, y] -> True`.
- **Reals-domain periodic-family collapse.** Over `Reals`,
  `reduce_eq_transcendental` keeps only the real members of each periodic
  family `a + b·C[k]`: a **real** period `b` keeps the whole family **iff the
  offset `a` is also real** (a real period cannot cancel a complex offset, so a
  real period with a non-real offset is dropped entirely); an **imaginary**
  period keeps its single real member at `C[k] = 0`. This corrects three prior
  bugs: `Reduce[Exp[y] == 3, y, Reals] -> y == Log[3]` (was `False`),
  `Reduce[Sinh[y] == 0, y, Reals] -> y == 0` (was `True`), and
  `Reduce[Sin[x] == 2, x, Reals] -> False` (was the complex `ArcSin[2]` family),
  while `Reduce[Sin[y] == 1/2, y, Reals]` keeps its full `2 Pi C[1]` family.
- **Periodic equation with a bounding region** (`src/solve/reduce_trigregion.c`):
  a conjunction `And[<one circular-trig/hyperbolic equation over the variable>,
  <inequalities>…]` over the Reals selects the finitely many family members
  inside the region.  The equation is solved into its families `a + p C[k]`;
  each family (real period) is substituted into the constraints and reduced over
  the *real* parameter to a bounded interval, and the integers in it are
  enumerated and kept only when the FULL statement re-evaluates to `True` (a
  non-real period contributes only its `C[k]=0` member).  Previously the sign
  diagram returned a wrong `False`.  Examples:
  `Reduce[Sin[x] == 1/2 && 0 < x < 2 Pi, x] -> x == Pi/6 || x == 5 Pi/6`;
  `Reduce[Sin[x] == 0 && 0 <= x <= 2 Pi, x] -> x == 0 || x == Pi || x == 2 Pi`
  (boundary members kept on a closed interval);
  `Reduce[Sinh[x] == 2 && 0 < x < 10, x] -> x == ArcSinh[2]`;
  `Reduce[Sin[x] == 2 && 0 < x < 2 Pi, x] -> False`.  On this shape the sign
  diagram is not run, so an **unbounded** region (`Sin[x] == 1/2 && x > 0`) is
  left unevaluated rather than answered wrongly.
  The roots are listed in canonical (`Sort`) order, as the reference lists
  them (`x == 0 || x == -Pi || x == Pi`), and a shifted family member is put
  over a common denominator (`Sin[2 x + 1] == 0` gives `x == (-1 + Pi)/2`).
  A `!=` exclusion over the variable may join the bounds.
- **Composite argument** (`tr_periodic_region_composite`): when every periodic
  head has the same argument `A(x)` and `A` is non-linear in `x`
  (`Sin[x^2]`, `Cos[x^2 + 1]`, `Sin[Sqrt[x]]`, `Tan[x^2]`, `Sin[1/x]`), Solve's
  `x`-families are non-linear in the parameter and cannot be enumerated
  directly (this returned a wrong `False`).  The equation is solved in
  `u = A(x)` into its linear families, interval arithmetic encloses `A`'s image
  of the region (which may itself be unbounded: `1/x` on `x >= 1/7`), the
  members inside the enclosure are enumerated, and
  `Reduce[A == u_k && region, x, Reals]` returns each member's roots, one per
  monotone branch of `A`.  Roots are shown in canonical radical form
  (`Sqrt[8 Pi]/2 -> Sqrt[2 Pi]`).  Examples:
  `Reduce[Sin[x^2] == 0 && 0 <= x <= 5, x, Reals] -> x == 0 || x == Sqrt[Pi] ||
  x == 2 Sqrt[Pi] || x == Sqrt[2 Pi] || ... || x == Sqrt[7 Pi]`;
  `Reduce[Cos[x^2 + 1] == 0 && 0 <= x <= 3, x, Reals] -> x == Sqrt[(-2 + Pi)/2]
  || x == Sqrt[(-2 + 3 Pi)/2] || x == Sqrt[(-2 + 5 Pi)/2]`;
  `Reduce[Sin[x^2] == 0 && -3 <= x <= -1, x, Reals] -> x == -Sqrt[Pi] ||
  x == -Sqrt[2 Pi]`; `Reduce[Sin[x^2] == 0 && 11/10 <= x <= 17/10, x, Reals] ->
  False`.  An unbounded image (`Sin[x^2] == 0 && x >= 0`, `Sin[1/x] == 0` on
  `[-1, 1]`: infinitely many roots) is left unevaluated.
  `Solve` answers the same conjunctions through `Reduce`:
  `Solve[Sin[x^2] == 0 && 0 <= x <= 5, x, Reals]` gives the 8 rules.
- **Trig/hyperbolic inequality with a bounding region** (same file,
  `reduce_trig_ineq_region`): a conjunction `And[<trig/hyperbolic inequality
  over the variable>, <inequalities>…]` over the Reals is sign-decomposed over
  the bounded window.  The zeros of the trig atoms (found by Solve + family
  enumeration) cut the interval into sign-constant cells; the FULL statement is
  evaluated at a sample point of each cell (numerically in the interior,
  exactly at each boundary) and the true cells are merged into a union of
  intervals / points, with open/closed endpoints chosen by the exact boundary
  re-check.  Only pole-free heads (`Sin`, `Cos`, `Sinh`, `Cosh`, `Tanh`,
  `Sech`) are handled; a pole-bearing head or an unbounded region declines
  (left unevaluated).  Previously the sign diagram returned a wrong `False`.
  Examples:
  `Reduce[Sin[x] > 1/2 && 0 < x < 2 Pi, x] -> Pi/6 < x < 5 Pi/6`;
  `Reduce[Cos[x] > 0 && 0 < x < 2 Pi, x] -> 0 < x < Pi/2 || 3 Pi/2 < x < 2 Pi`;
  `Reduce[Sin[x] != 1/2 && 0 < x < 2 Pi, x]` gives the three intervals excluding
  `Pi/6` and `5 Pi/6`.
- **Multivariate linear equation systems over Complexes**, with complete case
  analysis on the parameters (symbolic Gaussian elimination): a nonzero-constant
  pivot is used directly, a symbolic pivot `p` splits into `p != 0` and `p == 0`
  (solved and substituted), and back-substitution gives each variable as a
  function of the parameters. Single-parameter-linear conditions are printed in
  minimal solved form (`a != 1`, not `1 - a != 0`). Examples:
  `Reduce[a x + y == 1 && x + y == 0, {x, y}] -> a != 1 && x == 1/(a-1) && y == 1/(1-a)`;
  `Reduce[a x == 1 && x == 2, {x}] -> a == 1/2 && x == 2`;
  `Reduce[x + y == 1, {x, y}] -> x == 1 - y` (an underdetermined system leaves a
  variable free). A **zero-dimensional** nonlinear system over Complexes (enough
  equations to pin the variety to finitely many points) is solved by the
  zero-dimensional engine below; a genuinely positive-dimensional one still
  declines.
- **Univariate polynomial equations and inequalities over Reals** (sign diagram):
  any logical combination of `==`/`!=`/`<`/`<=`/`>`/`>=` in one real variable is
  solved as a union of intervals and points. Examples:
  `Reduce[x^2 > 1, x, Reals] -> x < -1 || x > 1`;
  `Reduce[x^2 < 1, x, Reals] -> -1 < x < 1`;
  `Reduce[(x-1)(x-2)(x-3) > 0, x, Reals] -> 1 < x < 2 || x > 3`;
  `Reduce[x^2 != 1, x, Reals] -> x != -1 && x != 1`;
  `Reduce[x^2 < 2, x, Reals] -> -Sqrt[2] < x < Sqrt[2]` (algebraic breakpoints are
  ordered and signed via an exact real-algebraic oracle).
- **Univariate rational-function inequalities over Reals**: a relation `p/q REL 0`
  is solved on the same sign diagram, extended so the roots of the denominator
  (the **poles**) are breakpoints and the sign of `p/q` on each cell is
  `sign(p)*sign(q)`. Poles are excluded from the solution set (`p/q` is undefined
  there), so clearing the denominator never flips the sense. Examples:
  `Reduce[1/x < 1, x, Reals] -> x < 0 || x > 1`;
  `Reduce[1/x >= 0, x, Reals] -> x > 0` (the pole is excluded, so not `x >= 0`);
  `Reduce[1/x != 0, x, Reals] -> x != 0`;
  `Reduce[(x-1)/(x-2) > 0, x, Reals] -> x < 1 || x > 2`;
  `Reduce[-5 < 3 x + 7/x <= 22, x] -> 1/3 <= x <= 7` (the ordering inequality
  defaults the domain to the Reals). Multivariate rational inequalities are not
  yet covered and still decline.
- **Multivariate linear systems over Reals** (Fourier-Motzkin elimination): a
  system of linear equations and inequalities is projected variable by variable
  into a triangular description (bounds on the first variable, then each later
  variable bounded by the earlier ones), and an inconsistent system reduces to
  `False`. Examples:
  `Reduce[x + y < 1 && x > 0 && y > 0, {x, y}, Reals] -> 0 < x < 1 && 0 < y < 1 - x`;
  `Reduce[x + y == 1 && x > 0, {x, y}, Reals] -> x > 0 && y == 1 - x`;
  `Reduce[x > 1 && x < 0 && y > 0, {x, y}, Reals] -> False`. A fully-determined
  equation system back-substitutes its pinned variables
  (`Reduce[x + y == 1 && x - y == 3, {x, y}, Reals] -> x == 2 && y == -1`).
- **Multivariate nonlinear over Reals** (two-variable **Cylindrical Algebraic
  Decomposition**): anything the linear engine declines -- conics, products of
  curves, parametric coefficients -- is decomposed by a McCallum-projection CAD.
  The atom polynomials are factored into a squarefree irreducible basis; the
  discriminant, leading coefficient and pairwise resultants (factored) project
  out the second variable; the base sign diagram in the first variable is lifted
  fibre by fibre, and each satisfying cell is emitted with its fibre bounds as
  symbolic functions of the outer variable. Examples:
  `Reduce[x y > 0, {x, y}, Reals] -> (x < 0 && y < 0) || (x > 0 && y > 0)`;
  `Reduce[x^2 - y^2 > 1, {x, y}, Reals] -> (x < -1 && -Sqrt[x^2-1] < y < Sqrt[x^2-1])
  || (x > 1 && ...)`; `Reduce[y^2 < x, {x, y}, Reals] -> x > 0 && -Sqrt[x] < y < Sqrt[x]`;
  `Reduce[x^2 + y^2 < 0, {x, y}, Reals] -> False`;
  `Reduce[x^2 + y^2 >= 0, {x, y}, Reals] -> True`;
  `Reduce[a x + y < 1, {x, y}, Reals] -> y < 1 - a x`. A **boundary-merge** pass
  fuses a closed region's limit sections into the adjacent sector, so
  `Reduce[x^2 + y^2 <= 1, {x, y}, Reals] -> -1 <= x <= 1 && -Sqrt[1-x^2] <= y <=
  Sqrt[1-x^2]` (the x-range closes) while a strict region stays open
  (`x^2 + y^2 < 1 -> -1 < x < 1 && ...`) and a genuine hole is preserved
  (`x^2 + y^2 <= 1 && x != 0` splits at `x == 0`). The merge is a purely cosmetic
  post-pass: any undecidable comparison leaves the (already-correct) unmerged form.
  **Soundness over completeness**: an undecidable sign/ordering (the
  real-algebraic oracle returning "unknown", or FLINT absent), a transcendental
  (non-algebraic) breakpoint, or an un-emittable fibre all make `Reduce` decline
  (stay unevaluated) rather than risk a wrong formula. An **irrational algebraic**
  base breakpoint is now handled (Phase 6b, below), so `Reduce[x^2 == 2 && y < x,
  {x, y}, Reals] -> x == -Sqrt[2] && y < -Sqrt[2] || x == Sqrt[2] && y < Sqrt[2]`.
- **Multivariate nonlinear over Reals, three or more variables** (recursive
  CAD, Phase 6d): the projection/lift core is generalized to any number of
  effective variables. An iterated McCallum projection builds the projection
  stack (eliminating the variables from last to first), and the base sign diagram
  is lifted by a recursive descent -- substitute each cell's sample, isolate the
  next variable's roots, recurse -- with partial-CAD pruning at every level and
  the innermost dimension merged into a symbolic region. Examples:
  `Reduce[x^2 + y^2 + z^2 < 1, {x, y, z}, Reals]` -> one clean nested conjunction
  (`-1 < x < 1 && -Sqrt[1-x^2] < y < Sqrt[1-x^2] && -Sqrt[1-x^2-y^2] < z <
  Sqrt[1-x^2-y^2]`, radicals in Solve's surface form);
  `Reduce[x^2 + y^2 + z^2 <= 1, {x, y, z}, Reals]` -> the same with each range
  closed (`-1 <= x <= 1 && ... && ...`);
  `Reduce[x y z > 0, {x, y, z}, Reals]` -> the positive octants (factored by the
  sign of `x`); `Reduce[x^2 < 1 && y^2 < 1 && z^2 < 1, {x, y, z}, Reals]` ->
  `-1 < x < 1 && -1 < y < 1 && -1 < z < 1`; `Reduce[x^2 + y^2 + z^2 >= 0, ...] ->
  True`; `Reduce[x^2 + y^2 + z^2 < 0, ...] -> False`. An **n-D boundary merge**
  (Stage B, the recursive generalization of the two-variable merge) closes a
  non-strict region's outer ranges by absorbing the boundary sections into the
  adjacent interval; it is a cosmetic post-pass decided by sampling, so any
  undecidable comparison leaves the already-correct unmerged form, and strict
  regions stay open.
- **McCallum well-orientedness augmentation** (Phase 6e): when a fibre polynomial
  *nullifies* (vanishes identically in the fibre variable) at the interior sample of
  a positive-dimensional cell, the McCallum projection was not well-oriented — a
  non-leading coefficient whose vanishing is not a breakpoint lets the cell straddle
  the nullification locus. The engine now **adds that factor's coefficients** (w.r.t.
  its fibre variable) to the projection level below and rebuilds, so the locus
  becomes a cell boundary; bounded to a few augmentation rounds, and a nullification
  that persists still declines (never guessed — resampling to a generic point would
  unsoundly drop a solution slice). So `Reduce[x^2 - y^2 z == 0, {x, y, z}, Reals] ->
  (y != 0 && z == x^2/y^2) || (x == 0 && y == 0)` (previously declined). The common
  case never nullifies, so it is untouched.
- **Real-algebraic-coefficient fibre isolation** (Phase 6b): a breakpoint at a
  non-innermost CAD level may be an **irrational algebraic** number. Such a
  section pins an outer variable to an algebraic value, so the deeper fibre is a
  univariate polynomial with real-algebraic-number coefficients — which
  `Solve[...,Reals]` (factoring over ℚ) cannot isolate. Phase 6b closes this by
  **iterated-resultant tower projection**: the outer assignment forms a tower
  ℚ ⊆ ℚ(α₀) ⊆ ℚ(α₀,α₁) ⊆ … in which each irrational αᵢ is a root of a known
  factor over ℚ; substituting the rational levels and eliminating each algebraic
  level by resultant leaves a univariate over ℚ whose real roots **contain** the
  fibre's, and an exact `qqbar` zero-test (`factor(vals…, β) == 0`) keeps exactly
  the true roots (discarding the conjugate-spurious ones the resultant
  introduces). This lifts the earlier rational-fibre restriction, so a
  positive-dimensional real system with irrational algebraic fibres now solves —
  the radius-`Sqrt[2]` ball `Reduce[x^2 + y^2 + z^2 <= 2, {x, y, z}, Reals]` (base
  `+/-Sqrt[2]`), the sphere positive octant
  `Reduce[x^2 + y^2 + z^2 == 1 && x > 0 && y > 0 && z > 0, {x, y, z}, Reals] ->
  0 < x < 1 && 0 < y < Sqrt[1-x^2] && z == Sqrt[1-x^2-y^2]`, the cubic curve
  `Reduce[x^3 + y^3 == 1 && x > 0 && y > 0, {x, y}, Reals] ->
  0 < x < 1 && y == (1-x^3)^(1/3)`, and hyperbola branches. The all-rational
  assignment keeps its unchanged fast path. Everything else in the soundness
  contract is preserved: a **transcendental** (non-algebraic) breakpoint — e.g.
  `x^2 + y^2 + z^2 == Pi && x > 0 && ...` (boundary `Sqrt[Pi]`) — an undecidable
  `qqbar` test, or the algebraic-fibre resource budget being exceeded all make
  `Reduce` decline rather than emit a wrong formula.
- **Zero-dimensional nonlinear systems** (`reduce_zerodim`, over Complexes *and*
  Reals): when the polynomial **equations** of a conjunction pin the variety to a
  finite set of points, the system is solved exactly rather than decomposed —
  this is the case the CAD engine declines whenever a fibre is irrational (its
  rational-sample regime). The equations are solved over the complexes with the
  existing polynomial-system solver; each solution branch is then kept only if
  every inequality / disequation side relation holds there and — over the Reals —
  every coordinate is real, each decided **exactly** by the FLINT `qqbar`
  algebraic-number oracle (sign, equality, realness). The surviving branches are
  emitted as an `Or` of `And(var == value)`. An atom free of every variable is
  a parameter condition, not an equation to solve: Reduce carries it at the
  head of each branch (`Reduce[x^2 == 1 && z^2 == 4 && y == 2, {x, z}]` is the
  four points, each with `y == 2`; it was `False`, because Solve found the
  augmented system inconsistent), and Solve's generic answer takes a parameter
  equation as false and a parameter disequation as true
  (`Solve[x^2 == 1 && y != 2, x]` is `{{x -> -1}, {x -> 1}}`). This is complete for
  zero-dimensional systems (the finite solution set is enumerated and filtered
  exactly) and sound (a positive-dimensional / unsolvable system, or any
  undecidable test, declines). Examples:
  `Reduce[x^2 == 1 && y^2 == 4, {x, y}] -> ` the four points;
  `Reduce[x y == 1 && x + y == 3, {x, y}] -> ` the two roots `(3 ± Sqrt[5])/2`;
  `Reduce[x^2 == 1 && y^2 == 4 && x > 0 && y > 0, {x, y}] -> x == 1 && y == 2`;
  and the three-circle system
  `Reduce[u^2 + v^2 == 9 && u^2 + (a + v)^2 == 36 && (a + u)^2 + v^2 == 25 &&
  u > 0 && v > 0 && a > 0, {u, v, a}]` -> the single all-positive branch
  (`u ≈ 1.038, v ≈ 2.815, a ≈ 3.095` as nested radicals). A complex-only branch
  over the Reals is dropped, so `Reduce[x^2 + y^2 == 1 && x == 2, {x, y}] ->
  False`. `Solve` reuses the same engine for `Solve[eqns && ineqs, vars]`,
  returning the surviving branches as solution rule-lists.
- **Sum-of-squares / Positivstellensatz emptiness certificate**
  (`reduce_sos`, over Reals): when all the structural engines decline a
  high-degree polynomial region, this proves it **empty** (`-> False`) by
  certifying that one strict inequality `q < 0` contradicts the rest: it exhibits
  a Putinar representation `q == σ₀ + Σ σ_i g_i` (modulo the equality ideal) with
  each `σ` a sum of squares, so `q >= 0` on `{g_i >= 0, h_j == 0}`. The SOS Gram
  matrices are found numerically (an SDP by alternating projection, with an
  eigenvalue floor for a strictly-interior point and **facial reduction** through
  a verified rational zero for the hard interior-zero case), then **rounded to
  rationals and the identity + positive-semidefiniteness re-verified in exact
  `mpq` arithmetic** — so only a certificate that checks out exactly returns
  `False`; everything else declines (sound, never a wrong answer, never a solution
  set). It runs ahead of the CAD because the high-degree cases it targets are the
  ones the CAD grinds on. Examples (previously undecided, now `-> False`):
  `Reduce[x+y+z==1 && x>=0 && y>=0 && z>=0 && x^6+y^6+z^6-x y z < -8/243, Reals]`
  and `Reduce[x+y+z==1 && x>0 && y>0 && z>0 && x y+x z+y z < 9 x y z, Reals]`,
  both with equality at the simplex centroid. Needs LAPACK (declines without it).
- **Integers / Rationals domain**: reuses the `Solve[..., dom]` Diophantine engine
  and reformats its solution list into logical form -- an `Or` of `And`s of
  `var == value` atoms, with `Element[C[k], dom]` for a generated parameter.
  Examples: `Reduce[x^2 == 4, x, Integers] -> x == -2 || x == 2`;
  `Reduce[x + y == 5 && x > 0 && y > 0, {x, y}, Integers]` -> the four solutions;
  `Reduce[2 x + 3 y == 1, {x, y}, Integers] -> C[1] ∈ Integers && x == -1 + 3 C[1]
  && y == 1 - 2 C[1]`. A bounded univariate inequality that Solve declines is
  enumerated over the sign diagram (`Reduce[x^2 < 10 && x > 0, x, Integers] ->
  x == 1 || x == 2 || x == 3`).
- **Elementary real functions over Reals** (general univariate sign diagram,
  Phase 9): a statement in one variable built from `Abs`, real radicals
  `u^(p/q)`, rational poles, `Log`, bounded-domain inverse-trig, and the isolated
  integer-part forms (`Floor`/`Ceiling`/`Round`, `Mod`), `Max`/`Min`, and the
  **piecewise functions** (`Piecewise`, `Sign`, `UnitStep`, `Ramp`, `Clip`,
  `HeavisideTheta`, `Boole`, `UnitBox`, `IntegerPart`, `FractionalPart`) is solved
  as a union of
  intervals and points. A statement containing such a function defaults its domain
  to the Reals (these are real-valued constructs). `Abs` is eliminated by
  case-splitting on each argument's sign; `Max`/`Min` is eliminated the same way,
  by branching on which argument is the extremum (`Max[a,b]>c` becomes
  `(a>=b && a>c) || (a<b && b>c)`, extended to `n` arguments); every piecewise
  head is decomposed into its first-match `(guard, value)` clauses and split the
  same way (a head with no default, `HeavisideTheta`, leaves its undefined point
  `u==0` out of every branch, so it is excluded from the solution set);
  `Mod[u,m]` becomes `u - m*Floor[u/m]`; a `Floor`/`Ceiling`/`Round` relation
  *linear* in one integer-part node is expanded to its defining inequalities, and
  a relation *polynomial* in a single such node is settled by substituting a fresh
  integer variable and solving over the Integers, then expanding each satisfying
  value back to its defining intervals — including one-sided rays for an unbounded
  set (`Floor[x]^2 > 5 -> x < -2 || x >= 3`). These rewrites are iterated to a
  fixpoint so a split that exposes a fresh integer-part or `Max`/`Min` leaf is
  handled in turn. The remaining
  radical/`Log`/inverse-trig atoms are placed on a
  sign diagram whose breakpoints include the domain boundaries (radicand `==0`,
  `Log` arg `==0`, `ArcSin` arg `==±1`), and each cell is tested under a
  **per-conjunct real-domain gate** so a point where the identity holds only in ℂ
  is excluded. The gate is scoped to the conjunct that produced each domain
  condition, not applied globally: after `Abs` splitting, `Sqrt[x]` (needing
  `x>=0`) and `Sqrt[-x]` (needing `x<=0`) live in mutually-exclusive branches, so a
  global `And` of their domains would collapse `Sqrt[Abs[x]]<1` to the single point
  `x==0` and `Log[Abs[x]]<0` to `False`; per-conjunct gating instead gives
  `-1<x<1` and `-1<x<0 || 0<x<1`.
  Transcendental breakpoints (multiples of `Pi`) are ordered by a numeric-sign
  fallback. Examples:
  `Reduce[Sqrt[x+3-4Sqrt[x-1]]+Sqrt[x+8-6Sqrt[x-1]]==1, x] -> 5 <= x <= 10`;
  `Reduce[Abs[Abs[x]-2]+Abs[Abs[x]-5]==3, x, Reals] -> -5<=x<=-2 || 2<=x<=5`;
  `Reduce[(Abs[x+3]+Abs[x-3])/x==2, x, Reals] -> x >= 3`;
  `Reduce[Sqrt[x^2-4]==Sqrt[x-2]Sqrt[x+2], x, Reals] -> x >= 2`;
  `Reduce[Floor[2x-1]==3, x, Reals] -> 2 <= x < 5/2`;
  `Reduce[Floor[x]^2-3Floor[x]+2<=0, x, Reals] -> 1 <= x < 3` (quadratic in
  `Floor[x]`, via the integer sub-solve `Floor[x] == 1 || Floor[x] == 2`);
  `Reduce[Max[x^2-1,1-x^2]>1/2, x, Reals] -> x < -Sqrt[3/2] || -1/Sqrt[2] < x <
  1/Sqrt[2] || x > Sqrt[3/2]`;
  `Reduce[Min[x,1-x]>1/4, x, Reals] -> 1/4 < x < 3/4`;
  `Reduce[Sign[x-1]<0, x, Reals] -> x < 1`;
  `Reduce[UnitStep[x-3]==1, x, Reals] -> x >= 3`;
  `Reduce[Ramp[x]>2, x, Reals] -> x > 2`;
  `Reduce[Clip[x,{-2,2}]<1, x, Reals] -> x < 1`;
  `Reduce[Piecewise[{{x^2,x>0}},-x]>2, x, Reals] -> x < -2 || x > Sqrt[2]`;
  `Reduce[HeavisideTheta[x-2]==1, x, Reals] -> x > 2`;
  `Reduce[IntegerPart[x]==2, x, Reals] -> 2 <= x < 3`;
  `Reduce[Mod[x,2Pi]==x-2Pi, x, Reals] -> 2Pi <= x < 4Pi`;
  `Reduce[ArcSin[x]+ArcCos[x]==Pi/2, x, Reals] -> -1 <= x <= 1`;
  `Reduce[Log[x^2]==2Log[-x], x, Reals] -> x < 0`;
  `Reduce[Abs[x]<1, x, Reals] -> -1 < x < 1`;
  `Reduce[Sqrt[x-1]==2, x, Reals] -> x == 5`. A free parameter, an undecidable
  sign, or an unsupported domain node declines. At a removable `0/0` singularity
  the sound open boundary is reported (`x/Sqrt[x^2]+Sqrt[x^2]/x==2 -> x > 0`).
  A **piecewise-head soundness gate** guards the last step: if an atom still
  carries a `Floor`/`Ceiling`/`Round`/`IntegerPart`/`Mod`/`Max`/`Min`/`Abs` term
  in the variable after the rewrites above declined (e.g. a `Floor` whose inner
  value also appears outside it, `FractionalPart[x]<1/2`, whose exact answer is a
  periodic union no finite interval list can express), the sign diagram cannot
  locate its transition points, so `Reduce` declines rather than emit a
  single-cell verdict from an arbitrary sample.
- **Multivariate piecewise and radicals over Reals**: the selector case-splits
  (`Abs`, `Max`/`Min`, and the piecewise heads above — but not the univariate
  integer-part machinery) and **square-root radical rationalization** run for any
  number of variables, so a multivariate piecewise/radical statement is turned into
  a polynomial `And`/`Or` combination and handed to the Fourier-Motzkin / CAD
  engines. A relation carrying `Sqrt[u]` (internally `u^(1/2)`) is rewritten to an
  exact radical-free equivalent by isolating one radical and squaring under sign
  guards — `Sqrt[u]<c -> u>=0 && c>0 && u<c^2`, `Sqrt[u]>c -> u>=0 && (c<0 || u>c^2)`,
  `Sqrt[u]==c -> u>=0 && c>=0 && u==c^2`, and correspondingly for `<=`, `>=`, `!=`
  (the `!=` case derived directly, not as `Not[==]`, since both are false where
  `u<0`). Isolation succeeds only when the radical's coefficient is a nonzero
  numeric constant; multiple radicals are cleared by iterating (each squaring
  removes one), and a radical the pass cannot isolate exactly (a non-constant
  coefficient, or a radicand that is not a polynomial) is left in place so the
  engine declines soundly rather than guess. The rewrite runs after `Abs`
  splitting, so a radicand that is itself an `Abs` is polynomial by the time it is
  squared. Examples:
  `Reduce[Max[x,y]>2, {x,y}, Reals] -> x > 2 && y <= x || y >= x && y > 2`;
  `Reduce[Min[x,y]<1, {x,y}, Reals] -> x < 1 && y >= x || y <= x && y < 1`;
  `Reduce[Abs[x]+Abs[y]<1, {x,y}, Reals]` -> the four sectors of the L¹ ball;
  `Reduce[Sqrt[x]+y<1, {x,y}, Reals] -> x >= 0 && y < 1 - Sqrt[x]`;
  `Reduce[Sqrt[x^2+y^2]<1, {x,y}, Reals]` -> the open unit disk;
  `Reduce[Sqrt[Abs[x]]+Abs[y]<1, {x,y}, Reals]` -> the region
  `|y| < 1 - Sqrt[|x|]`. A residual integer-part atom (e.g. `Floor[x]+y>2`) is left
  for the CAD engine to decline soundly.

**Options** (`Options[Reduce]` → `{Backsubstitution -> False, Cubics -> False,
GeneratedParameters -> C, Method -> Automatic, Modulus -> 0, Quartics -> False,
WorkingPrecision -> Infinity}`). Each is honored, reusing `Solve`'s existing
machinery where the two overlap:
- `Cubics -> True` / `Quartics -> True` — emit radical (Cardano / Ferrari)
  solutions for irreducible cubic / quartic equations instead of the default
  `Root[]` objects. Forwarded onto the internal `Solve[...]` calls, so
  `Reduce[x^3 + x + 1 == 0, x] -> x == Root[...] || ...` while
  `Reduce[x^3 + x + 1 == 0, x, Cubics -> True]` gives the three radical roots
  (likewise `Quartics` at degree 4). The multivariate-real (CAD) fibre isolation
  keeps `Root[]` regardless — radical fibres there are a scoped future refinement.
- `Modulus -> p` (a nonzero integer) — solve the equations over `Z/pZ` by residue
  enumeration (via `Solve`'s modular engine), overriding the domain:
  `Reduce[x^2 == 2, x, Modulus -> 7] -> x == 3 || x == 4`,
  `Reduce[x^2 == 2, x, Modulus -> 5] -> False`,
  `Reduce[3 x == 1, x, Modulus -> 7] -> x == 5`. `Modulus -> 0` (the default) is
  ordinary characteristic 0; a symbolic or out-of-range modulus, or a non-modular
  statement, declines (stays unevaluated).
- `GeneratedParameters -> h` — use `h[k]` as the head of the free parameters
  introduced for parametric Integers / Rationals solutions (default `C`):
  `Reduce[x + y == 3, {x, y}, Integers, GeneratedParameters -> k]
  -> k[1] ∈ Integers && x == k[1] && y == 3 - k[1]`.
- `Backsubstitution -> False` (default) — the linear-system output is the
  fully-solved (grafted) form, each variable expressed in the parameters/free
  variables. `-> True` requests the same grafted form; the option is accepted,
  validated, and echoed, and there is no case in the current linear engine where
  the two forms differ.
- `WorkingPrecision -> Infinity` (default) — the exact-first sign engine (qqbar
  oracle) with its machine-tolerance numeric fallback. A finite value tightens the
  numeric-fallback tolerance used for transcendental sign decisions (multiples of
  `Pi`); it never changes an exact symbolic answer.
- `Method -> Automatic` — reserved; `Automatic` is the only method.

An unrecognised trailing option warns (`Reduce::optx`) and leaves the call
unevaluated. Options may follow the variables with or without an explicit domain.

Rational-function relations with a variable denominator (e.g. `1/x < 1`) are
handled by **clearing the denominator** rather than dropping it (which would be
unsound). Over a single variable the sign diagram keeps the denominator's roots as
excluded poles. Over several variables the Reals preprocessing rewrites each atom
`p/q REL 0` (q non-constant) to its sign-exact polynomial equivalent before the
FM/CAD engines — `p/q < 0 ⟺ p q < 0`, `p/q <= 0 ⟺ p q <= 0 && q != 0`, and
similarly for `== / !=` (the `q != 0` guards drop the poles, which are never
solutions) — so `Reduce[x/y <= 0, {x, y}, Reals]` and
`Reduce[(x-1)/(x+1) > 0, {x, y}, Reals]` decide. An atom whose denominator the
pass cannot clear still declines soundly (left unevaluated). Statements that
require an engine not yet wired (nonlinear multivariate equations over Complexes)
also remain unevaluated; those engines land in the later phases of the plan.
Quantifiers (`Exists`, `ForAll`) embedded in a `Reduce` statement, and the
`Resolve` head, are eliminated by the quantifier-elimination engine documented
below.

```mathematica
In[1]:= Reduce[a x == b, x]
Out[1]= a != 0 && x == b/a || a == 0 && b == 0

In[2]:= Reduce[x^2 < 1]
Out[2]= -1 < x < 1

In[3]:= Reduce[1/x < 1, x, Reals]
Out[3]= x < 0 || x > 1

In[4]:= Reduce[Sin[x] == 1/2 && 0 < x < 2 Pi, x]
Out[4]= x == 1/6 Pi || x == 5/6 Pi

In[5]:= Reduce[x y z > 0, {x, y, z}, Reals]
Out[5]= x < 0 && (y < 0 && z > 0 || y > 0 && z < 0) || x > 0 && (y < 0 && z < 0 || y > 0 && z > 0)

In[6]:= Reduce[x + y + z == 1 && x > 0 && y > 0 && z > 0 && x y + x z + y z < 9 x y z]
Out[6]= False

In[7]:= Reduce[2 x + 3 y == 1, {x, y}, Integers]
Out[7]= Element[C[1], Integers] && x == -1 + 3 C[1] && y == 1 - 2 C[1]

In[8]:= Reduce[x^2 == 2, x, Modulus -> 7]
Out[8]= x == 3 || x == 4

In[9]:= Reduce[Exp[x] == a, x, Reals]
Out[9]= a > 0 && x == Log[a]

In[10]:= Reduce[Cos[x] == a && 0 < x < Pi, x, Reals]
Out[10]= -1 < a < 1 && x == ArcCos[a]

In[11]:= Reduce[Sin[x] > x/2, x, Reals]
Out[11]= x < Root[{#1 - 2 Sin[#1] &, -1.89549}] || 0 < x < Root[{#1 - 2 Sin[#1] &, 1.89549}]

In[12]:= Reduce[x Sin[x] < 1 && -5 < x < 5, x, Reals]
Out[12]= -5 < x < Root[{-1 + #1 Sin[#1] &, -2.7726}] || Root[{-1 + #1 Sin[#1] &, -1.11416}] < x < Root[{-1 + #1 Sin[#1] &, 1.11416}] || Root[{-1 + #1 Sin[#1] &, 2.7726}] < x < 5

In[13]:= Reduce[Sin[x] > 0, x, Reals]
Out[13]= Reduce[Sin[x] > 0, x, Reals]
```

Over Reals every parameter is real, so a solution family whose offset is real
only for some parameter values (`ArcSin[a]`, `Log[a]`, `ArcCosh[a]`) is kept
under its exact reality condition (`-1 <= a <= 1`, `a > 0`, `a >= 1`); a bounded
region selects the finitely many members by the offset's range and conditions
each on the parameters.

**Transcendental breakpoints.** When Solve cannot find the real roots of a
univariate residual (`Sin[x] - x/2`), the sign diagram isolates them with
certified arb interval arithmetic (`src/root_trans.c`) on a *provably bounded*
region and emits each as an exact rational (`x == 0`) or as a transcendental
`Root[{f, x0}]` object, as the reference does:

- the region is `[-R, R]` when `R` can be proved to bound the roots: the
  expansion is a polynomial whose lower coefficients are bounded (`Sin`, `Cos`,
  `Tanh`, `Erf`, `Sech`, `ArcTan` of real polynomials, and on each side an
  exponential that decays there, which also absorbs powers of `x`) below a
  constant top coefficient (Cauchy-type bound), or a tail is certified monotone
  through its derivative (`Exp[x] - 3 x` on the right);
- otherwise the region is the span of the other breakpoints (`-5 < x < 5`), and
  each unbounded end cell must be decided *without* the residual (Kleene
  evaluation: `x < 5` is false there) or the call declines;
- on the region, arb ball arithmetic with a nested mean-value (Taylor-like)
  form excludes root-free subintervals, a derivative that excludes zero
  certifies one simple root by the endpoint signs, and an exact rational root
  is recognised by exact evaluation, including a multiple one (`Sin[x] == x`:
  multiplicity certified by the first nonvanishing derivative, which by Rolle
  also excludes any other root nearby). Anything uncertifiable — an irrational
  multiple root, roots closer than 2^-40 relative, a point outside the
  evaluator's language — declines.

A residual with infinitely many real roots (`Sin[x] > 0`, `x Sin[x] < 1`) or no
provable bound (`Sqrt[x] > Cos[x]`) is still left unevaluated rather than
decided from one sample cell.

**Complex variables seen through real quantities (2026-12-29).** With no
domain, Reduce reads as real only the quantities that appear algebraically in
an ordering inequality. A variable that occurs inside `Re`, `Im`, `Abs`, `Arg`
or `Conjugate`, or inside a non-algebraic term of an inequality
(`Exp[x/2] > 0` asserts `Exp[x/2]` real, not `x`), stays complex.
`src/solve/reduce_cxmixed.c` decides such statements, for the default domain
and for `Complexes`, before any engine that would read the variable as real.
It uses three strategies:

1. **Equations first.** The holomorphic equations are reduced alone over the
   Complexes. The other conditions are then translated into real conditions
   at each case: `l > r` becomes `Im[l - r] == 0 && Re[l] > Re[r]`, with the
   family parameters `C[k]` and the real variables read as real.
   - A family's conditions are a statement about integers. Periodic terms in
     `C[k]` (`Cos[Pi C[k]]`, which comes from `Exp[I Pi C[k]]`) are removed by
     splitting `C[k]` into residue classes modulo their period.
   - What is left is reduced over the Integers. When real variables are
     present, it is reduced over the Reals in `(C[k], reals)` and the `C[k]`
     part is then intersected with the integers.
   - A finite integer set is substituted back member by member. Anything else
     stays as the condition on `C[k]`.
   - A variable the equations leave free is handled by a recursive Reduce at
     each case.
2. **Realification.** `x = a + I b` with real `a`, `b`. The statement is
   reduced over the Reals and read back with `a -> Re[x]` and `b -> Im[x]`. A
   point `a == p && b == q` becomes `x == p + I q`. This decides dependent
   quantities.
3. **A single quantity.** A variable seen only through one `Re`, `Im`, `Abs`
   or `Arg` of a polynomial is that real quantity, within its range
   (`Abs >= 0`, `-Pi < Arg <= Pi`). A lone `Abs[x] > 1` or `Abs[x] == 1`
   stays as written.

A top-level Or is reduced disjunct by disjunct. A statement that no strategy
decides stays unevaluated, never read as real.

```
Reduce[Exp[x] == 1 && -10 < Im[x] < 10, x]   (* x == -2 I Pi || x == 0 || x == 2 I Pi *)
Reduce[Exp[x] == 1 && Im[x] > 0, x]         (* C[1] ∈ Integers && C[1] >= 1 && x == 2 I Pi C[1] *)
Reduce[Exp[x] == 1 && Exp[x/2] > 0, x]      (* C[1] ∈ Integers && x == 4 I Pi C[1] *)
Reduce[Exp[x] == 1 && Im[x] < y && y < 7, {x, y}]
                                            (* C[1] ∈ Integers && C[1] <= 1 && 2 Pi C[1] < y < 7 && x == 2 I Pi C[1] *)
Reduce[x == y + 1 && Im[x] > 0, {x, y}]     (* x == 1 + y && Im[y] > 0 *)
Reduce[Abs[x] == 1 && Re[x] == 0, x]        (* x == -I || x == I *)
Reduce[Abs[x] < 1 && Re[x] > 2, x]          (* False *)
Reduce[Arg[x] > 4, x]                       (* False *)
```

The strategies needed four general extensions of Reduce, which apply to any
statement:

- **Fourier-Motzkin over exact real constants.** Coefficients may be `Pi`,
  `E`, radicals and combinations of them, with signs decided by `Sign`:
  `Reduce[Pi k < y && y < 7, {k, y}, Reals]` is `k < 7/Pi && Pi k < y < 7`.
- **Free variables over the Complexes.** When more variables than equations
  are given, the trailing variables are solved for and the leading ones are
  parameters: `Reduce[x^2 + y^2 == 1, {x, y}]` is
  `y == -Sqrt[1 - x^2] || y == Sqrt[1 - x^2]`.
- **Disjoint blocks.** A conjunction whose conjuncts share no variable is
  reduced block by block. The `C[k]` of later blocks are renumbered:
  `Reduce[Exp[x] == 1 && Exp[y] == 1, {x, y}]` has `C[1]` and `C[2]`.
- **Integer enumeration.** The bounding box at every level of a multivariate
  integer statement comes from that variable's own inequalities when the
  real projection fails. Irrational bounds work.

**Integers from a real interval (2026-12-29).** A univariate statement over
the Integers that the other engines decline is reduced over the Reals. Each
interval's endpoints are then rounded with Floor/Ceiling, so any exact real
works: `Reduce[Pi k > 1, k, Integers]` is `k >= 1`, and
`Reduce[k < Sqrt[2] || k > 2 Pi, k, Integers]` is `k <= 1 || k >= 7`. A
bounded interval lists its points.

## Exists

**Audit wave 4.** `Resolve` eliminates quantifiers nested in a logical combination (`Resolve[!ForAll[x, x^2 > 0], Reals]` is True).


`Exists[x, expr]` / `Exists[{x1, x2, ...}, expr]` / `Exists[x, cond, expr]` — the
quantified statement that there is a value of the bound variable(s) for which
`expr` (restricted to `cond`, when given) is `True`. `Exists` is **inert**
(`HoldAll`): it does not evaluate on its own — it keeps the bound variables
symbolic and carries a binding for `Reduce` or `Resolve` to eliminate over the
reals.

## ForAll

`ForAll[x, expr]` / `ForAll[{x1, ...}, expr]` / `ForAll[x, cond, expr]` — the
quantified statement that `expr` holds for **all** values of the bound
variable(s) (among those satisfying `cond`, when given). Like `Exists`, `ForAll`
is inert (`HoldAll`) and is eliminated by `Reduce`/`Resolve`. The three-argument
form is `ForAll[x, cond, expr]` ≡ `ForAll[x, !cond || expr]`.

## Resolve

`Resolve[expr]` / `Resolve[expr, dom]` eliminates the quantifiers (`Exists`,
`ForAll`) from `expr` over the domain `dom` (**Reals** — the default and only
supported domain in this version), returning an equivalent quantifier-free
statement. Equivalently, a top-level `Exists`/`ForAll` inside a `Reduce[...]` call
is routed through the same engine (`Reduce[Exists[y, φ], {x}, Reals]`).

The engine is a Cylindrical Algebraic Decomposition with the **quantified
variables projected out first** (McCallum projection), then a per-cell fold over
the free variables' decomposition:

- **Inexact coefficients** — an approximate polynomial at its own machine root is
  an approximate zero (within rounding of the size of its terms), so
  `Resolve[Exists[x, x^2 == 2.0], Reals]` is `True` and
  `Reduce[x^2 == 2.0, x, Reals]` is `x == -1.41421 || x == 1.41421`.
- **Fully quantified (no free variables)** — a real-closed-field **decision
  procedure**. `Exists[{v}, φ]` is `True` unless the real solution set of `φ` is
  empty; `ForAll[{v}, φ]` is `True` only when it is all of `R^n`. Examples:
  `Resolve[Exists[x, x^2 == 4], Reals] -> True`;
  `Resolve[Exists[x, x^2 == -1], Reals] -> False`;
  `Resolve[ForAll[x, x^2 >= 0], Reals] -> True`;
  `Resolve[ForAll[x, x^2 > 0], Reals] -> False`;
  `Resolve[Exists[{x, y}, x^2 + y^2 < 1], Reals] -> True`.

- **Parametric (one or more free variables)** — the free variables occupy the
  outermost CAD levels (in canonical order); the innermost free level's cells are
  each labelled by the `Exists`/`ForAll` verdict over the bound-variable fibre and
  the free-variable subspace is emitted as a merged quantifier-free formula.
  Eliminating a variable from a single polynomial projects to its **discriminant**,
  so the existence of a real root is the classic discriminant condition. Examples:
  `Reduce[Exists[y, x^2 + y^2 < 1], {x}, Reals] -> -1 < x < 1`;
  `Reduce[ForAll[y, x^2 + y^2 >= 1], {x}, Reals] -> x <= -1 || x >= 1`;
  `Resolve[Exists[x, x^2 == a], Reals] -> a >= 0`;
  `Resolve[Exists[x, x^2 + b x + c == 0], Reals] -> c <= b^2/4` (i.e. `b^2 - 4 c >= 0`);
  `Reduce[ForAll[y, x^2 + y^2 >= z], {x, z}, Reals] -> z <= x^2`;
  `Reduce[ForAll[y, x^2 (1 + y^2) > 0], {x}, Reals] -> x != 0`.
  A bound variable absent from `φ` (`Exists[y, x != 0] -> x != 0`), a free
  variable absent from `φ` (`Exists[y, y^2 == 2] -> True`), and an empty bound
  list (`Exists[{}, x > 0] -> x > 0`) are all handled. A listed variable that does
  not appear in the body is left unconstrained rather than making the call
  decline.

  A parametric body carrying a **real-function selector** (`Abs`, `Min`, `Max`,
  `Piecewise`, `Sign`, `UnitStep`, …), a square-root radical, or a **rational atom
  with a variable denominator** is rewritten into polynomial branches by the *same*
  real-domain preprocessing the base `Reduce` engine applies to a multivariate Reals
  problem, before the CAD sees it — so the parametric path and the fully-quantified
  decision path agree on such bodies rather than the parametric one declining. The
  denominator clearing is what lets a chained elimination whose witness is
  non-polynomial in the parameters (`del = 1/m`, `N = 1/eps`) carry the intermediate
  rational atom it produces (`m <= 1/del`) into the next level. Examples:
  `Reduce[ForAll[x, Abs[x] < d, x^2 < 9], {d}, Reals] -> d <= 3`;
  `Reduce[ForAll[x, x^2 < 1, Abs[x] < e], {e}, Reals] -> e >= 1`;
  `Reduce[ForAll[x, Abs[x-2] < d, Abs[3 x - 6] < e], {d, e}, Reals] ->
  d < 0 || d == 0 || d > 0 && e >= 3 d` (the ε–δ inner-`∀x` shape).

- **Alternating quantifiers** — a different-kind inner block is eliminated
  **inner-block-first** by recursive composition (the inner quantifier reduces to a
  quantifier-free body, then the outer block is eliminated over it), to arbitrary
  alternation depth. A **restricted (three-argument) quantifier** may sit at any
  level of the alternation: each block's restriction is carried as a side-condition
  on its own variables and combined with that block's matrix (`ForAll[x, c, M]`
  ≡ `!c || M`, `Exists[x, c, M]` ≡ `c && M`) — it is *not* folded into the body,
  which would hide an inner quantifier. Examples:
  `Resolve[ForAll[x, Exists[y, x + y == 0]], Reals] -> True`;
  `Resolve[Exists[y, ForAll[x, x^2 + y >= 0]], Reals] -> True`;
  `Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, del < eps]], Reals] -> True`.

  Composed with the parametric real-function elimination above, this decides
  **ε–δ limit statements** for semialgebraic `f`. `lim_{x->2} (3x-1) = 5`:
  `Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, ForAll[x,
  0 < Abs[x-2] < del, Abs[(3 x - 1) - 5] < eps]]], Reals] -> True`,
  while the wrong target `6` returns `False`; likewise `lim_{x->3} x^2 = 9 -> True`.
  With denominator clearing this extends to the families whose ε–δ transcription is
  intrinsically rational: **limits at infinity** (`lim_{x->oo} 1/x = 0`,
  `Resolve[ForAll[eps, eps>0, Exists[nn, nn>0, ForAll[x, x>nn, Abs[1/x] < eps]]],
  Reals] -> True`) and **infinite limits at a finite point**
  (`lim_{x->0} 1/x^2 = oo -> True`); a wrong target again refutes.
  A transcendental limit (`Sin[x]/x`) has no polynomial CAD and correctly
  **declines** (stays unevaluated). The `0 < |x-a| < del` guard may be written as a
  chained `Inequality` (as here) or as an explicit `&&` of two bounds -- both are
  handled: on the decision path the negation makes the chained `Inequality` appear
  positively, and on the parametric path the `Abs` is case-split before the CAD,
  leaving a polynomial chained `Inequality` the sign-diagram engine already
  handles, even under `Not`.

Same-kind nested quantifiers flatten (`Exists[{y1}, Exists[{y2}, φ]]` ≡
`Exists[{y1, y2}, φ]`). Preserving the soundness invariant, the engine **declines
(stays unevaluated)** for: an explicit non-`Reals` domain, a free *leading*
coefficient (`Exists[x, a x^2 + b x + c == 0]`, mixing a degree drop with an
irrational boundary), a transcendental body (`Exists[x, Sin[x] == a]`), a
non-rational free-variable breakpoint the 1-D emitter cannot spell, or any
undecidable sign — left unevaluated rather than guessed.

```mathematica
In[1]:= Resolve[ForAll[x, x^2 + a x + 1 > 0], Reals]
Out[1]= -2 < a < 2

In[2]:= Resolve[Exists[x, x^2 + b x + c == 0], Reals]
Out[2]= c <= 1/4 b^2

In[3]:= Resolve[ForAll[x, Abs[x] < d, x^2 < 9], Reals]
Out[3]= d <= 3

In[4]:= Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, ForAll[x, 0 < Abs[x - 2] < del, Abs[(3 x - 1) - 5] < eps]]], Reals]
Out[4]= True

In[5]:= Resolve[ForAll[eps, eps > 0, Exists[nn, nn > 0, ForAll[x, x > nn, Abs[1/x] < eps]]], Reals]
Out[5]= True

In[6]:= Resolve[Exists[{x, y, z}, x + y + z == 1 && x >= 0 && y >= 0 && z >= 0 && x^2 + y^2 + z^2 > 4], Reals]
Out[6]= False
```

**Wave 5 (2026-11).** A statement with no quantifier is returned as it is (`Resolve[True]` is `True`).

## LogicalExpand

**Audit wave 4.** `Nand`, `Nor` and `Xnor` are expanded.


`LogicalExpand[expr]` expands a logical combination of equations, inequalities and
Boolean atoms into **disjunctive normal form** — an `Or` of `And`s — applying the
distributive, De Morgan, idempotence, complementation and absorption laws, and
expanding `Implies` and `Xor`. It returns `True` for a tautology and `False` for a
contradiction.

Unlike `Reduce`, `LogicalExpand` does **no domain reasoning**: every non-connective
subexpression is treated as an **opaque Boolean atom** (a symbol `p`, a relation
`x == a`, a membership `Element[...]`), exactly as in the reference. Two relational
atoms are complementary iff one is the head-flipped logical negation of the other
(`x == a` / `x != a`, `x < 1` / `x >= 1`, `Element` / `NotElement`, `a` / `!a`), so
a negation folds into the complementary relation head rather than leaving a stray
`Not` — `LogicalExpand[!(x == a)] -> x != a`, `LogicalExpand[!(x < 1)] -> x >= 1`.

Examples:

- `LogicalExpand[p && !(q || r)] -> p && !q && !r` (De Morgan).
- `LogicalExpand[(a || b) && !(c || d || e)] -> (a && !c && !d && !e) || (b && !c && !d && !e)`.
- `LogicalExpand[a || !a] -> True`; `LogicalExpand[a && !a] -> False`.
- `LogicalExpand[Xor[p, q, r]] -> (p && q && r) || (p && !q && !r) || (!p && q && !r) || (!p && !q && r)`.
- `LogicalExpand[x == a && y == b || x == a || y == b] -> x == a || y == b` (absorption over relational atoms).
- `LogicalExpand[!Element[x | y | z, Reals]] -> x ∉ Reals || y ∉ Reals || z ∉ Reals` (`Element` over `Alternatives` distributes; its negation uses `NotElement`).
- `LogicalExpand[Implies[(p || !r) && s, Implies[r && s, p && q || p]]] -> True` (a tautology).

The `True`/`False` collapse is **sound and complete** (no truth-table enumeration):
over independent opaque atoms a DNF is unsatisfiable iff every clause holds a
complementary pair — i.e. it distributes to zero surviving clauses — so `expr`
collapses to `False` when its DNF is empty and to `True` when the DNF of `!expr` is
empty (its negation is unsatisfiable). The result is a **sound, equivalent** DNF but,
like the rest of the `Reduce` family, not guaranteed minimal — where the reference's
consensus contractions produce a shorter but logically identical cover, the output
here may differ cosmetically (`Table[in == out, ...]` over the atoms is still all
`True`).

**Wave 5 (2026-11).** An equation (inequation) between lists of the same length is the conjunction (disjunction) of the componentwise ones: `{a, b} == {c, d}` is `a == c && b == d`.

**Equations between power series (issue #215).** An equation with a `SeriesData`
side is the conjunction of one equation per power, up to the lower of the two
orders; equations that are `True` are dropped, and one that is `False` makes the
whole conjunction `False`. This is the "equate coefficients" step of a power-series
solution. The other side may be a series, a polynomial, a constant or any
expression the series arithmetic can expand (`Sin[x]`, `q[x]`); fractional powers
and negative powers are covered, a multivariate (nested) series gives one equation
per monomial, and an n-ary `Equal` is the chain of its adjacent pairs. Each
equation is `c == 0`, where `c` is the coefficient of the difference of the two
sides, taken in canonical order (the later side minus the earlier), as the
reference implementation writes it.

- `LogicalExpand[(a[1] - 1) + (a[2] - 2) x + O[x]^2 == 0] -> -1 + a[1] == 0 && -2 + a[2] == 0`.
- `LogicalExpand[1 + a x + O[x]^2 == 1 + 2 x + O[x]^3] -> -2 + a == 0` (the lower order; the `True` constant equation is dropped).
- `LogicalExpand[a/x + b + O[x] == 3/x + 5 + O[x]] -> -3 + a == 0 && -5 + b == 0`.
- `LogicalExpand[a + b x + O[x]^3 == c + d x + O[x]^3] -> -a + c == 0 && -b + d == 0`.
- `LogicalExpand[a + b y + O[y]^2 == c + d x + O[x]^2] -> b == 0 && a - c == 0 && -d == 0` (series in different variables).
- `LogicalExpand[1 + O[x] == 1 + O[x]] -> True`; `LogicalExpand[x + O[x]^2 == 0] -> False`.

The expansion applies where the equation occurs positively (inside `And`, `Or`,
`Implies`'s conclusion, a `Not` of an inequation). A negated equation stays one
literal: `LogicalExpand[a + O[x]^2 != 0]` and the negative branch of an `Xor` keep
`SeriesData[...] != 0`. Series that cannot be combined (different expansion points)
leave the equation as it is. `Solve` reads a series equation the same way (see
`Solve`), so `Solve[LogicalExpand[D[ser, x] == ser]]` with
`ser = Sum[a[k] x^k, {k, 0, 4}] + O[x]^5 /. a[0] -> 1` is
`{{a[1] -> 1, a[2] -> 1/2, a[3] -> 1/6, a[4] -> 1/24}}`.

**Output order.** The conjuncts of each clause, and the clauses, are listed in
canonical order, as the reference implementation does:
`LogicalExpand[z || y && x || w] -> w || z || x && y`,
`LogicalExpand[c == 0 && z == 0 && a == 0] -> a == 0 && c == 0 && z == 0`.

## NotElement

**Audit wave 4.** `NotElement[x1 | x2, dom]` is the conjunction of the `NotElement[xi, dom]` (no xi is in dom).


`NotElement[x, dom]` is the statement that `x` is **not** an element of the domain
`dom` — the negation of `Element[x, dom]`. It decides to `True` or `False` whenever
`Element[x, dom]` decides (`NotElement[3, Reals] -> False`,
`NotElement[I, Reals] -> True`) and stays symbolic otherwise
(`NotElement[x, Reals]`). It is the head `LogicalExpand` emits for a negated
membership.

**Wave 5 (2026-11).** Under assumptions `Refine`/`Simplify` decide it as the negation of `Element`.

## FindInstance

**Audit wave 4.** A list of constraints is their conjunction. The bounded integer search visits small points of every coordinate first, so `FindInstance[x^2 - 61 y^2 == 1, {x, y}, Integers]` finds `{x -> 1, y -> 0}`.


`FindInstance[expr, vars]` finds a single instance of `vars` making the statement
`expr` — any logical combination of equations and inequalities in the same form as
`Reduce` — `True`, returned in `Solve`'s form: `{{x -> v1, ...}}` if an instance
exists, `{}` if the set is **provably empty**, and unevaluated when it can neither
exhibit an instance nor prove emptiness.

- `FindInstance[expr, vars]` — default domain `Complexes`, or `Reals` when `expr`
  carries an ordering inequality (as in `Reduce`).
- `FindInstance[expr, vars, dom]` — over `dom`: `Complexes`, `Reals`, `Integers`,
  `Rationals`, or `Booleans` (Boolean satisfiability).
- `FindInstance[expr, vars, dom, n]` — up to `n` instances (fewer if fewer exist).
- `Modulus -> p` — equations hold in Z/pZ and every instance is integral:
  `FindInstance[x^2 == 2, x, Modulus -> 7]` is `{{x -> 3}}`.

**How it works.** Every returned instance is **verified** against `expr`
(`expr /. instance` must evaluate to `True`) *and* checked to be **defined** there:
a point where any relation operand evaluates to an infinity or indeterminate
sentinel (`Log[0] = -Infinity`, `1/0 = ComplexInfinity`, `Indeterminate`) is
rejected, so a spurious fold such as `-Infinity == -Infinity` cannot admit a point
where the statement is undefined (this is why `Log[z²] == 2 Log[z] + 2 π I` yields
`z -> -I`, never `z -> 0`). A reported point is always a true, defined solution.
Witnesses are read off the public, already-cylindrical output of
`Reduce` (the satisfiability oracle: `False` → `{}`, a formula → walk its clauses,
sampling free-variable intervals with the same exact real-algebraic machinery the
`Reduce` engines use) and, as a fallback, off `Solve`'s rule-lists. The `Booleans`
domain solves satisfiability through the shared `LogicalExpand` DNF engine.
Soundness is absolute: `{}` is returned **only** when the set is proven empty;
anything unwitnessed and unrefuted is left unevaluated, never guessed.

Several extensions reach witnesses the raw `Reduce`/`Solve` outputs do not
surface, each still gated by the same verification:

- **Generated-parameter instantiation.** A parametric family
  `x -> ConditionalExpression[value(C[1]), C[1] >= 1]` is materialised by trying
  the parameter over a small integer grid — reaching the fundamental Pell solution
  of `x^2 - 61 y^2 == 1` at `C[1] == 1`.
- **Solving the parameter against the window.** When the grid misses and a single
  generated parameter remains, the remaining constraints are solved for it over the
  `Reals` and rounded to an integer — reaching the periodic instance of
  `Sin[1/x] == 0 && 0 < x < 10^-5` (which needs `C[1] == 15916`).
- **Indexed variables.** `c[1], …, c[n]` are matched structurally, so systems in
  indexed unknowns (0/1 knapsacks, indexed families) are accepted.
- **Bounded integer search.** Over the `Integers`, when `Reduce` and `Solve` decline,
  an integer box derived from the constraints is enumerated within a budget: a
  finite box is decidable (a Diophantine witness, or `{}` on exhaustion — with a
  linear reach-range check giving an instant `{}` when a linear target is out of
  range); an unbounded domain is best-effort (a witness if small enough, otherwise a
  sound decline — never `{}`). Bounds also come from a **sum-of-even-powers equality**
  `Σ cᵢ vᵢ^(2k) == C` (`cᵢ > 0`), which pins every one of its variables to
  `|vᵢ| ≤ (C/cᵢ)^{1/2k}` — so `a b + b c + c d + d e == 0 && a² + b² + c² + d² + e² == 5`
  is solved by enumerating the `[-2, 2]^5` box the second equation forces.
- **Solve one equation for one variable, sample the rest.** A system `Reduce`/`Solve`
  decline as a whole is often univariate once the other variables are pinned. For an
  equality `E` and a variable `xₖ` in it, `Solve[E, xₖ]` is combined with a
  **constraint-aware candidate grid** over the remaining variables (each variable's
  values pre-filtered by the univariate sign/interval constraints on it, and the grid
  extended with small and large magnitudes so tight coupled bounds are reachable);
  `xₖ` is computed from the solved form and the full point verified. This reaches
  `c1 e^{-L1 t} + c2 e^{-L2 t} == 0 && c1 > 0 && c2 < 0 && L1 > L2 > 0 && t > 0`
  (solve `c1`; `{c2 -> -1, L1 -> 2, L2 -> 1, t -> 1, c1 -> E}`) and the tiny-region
  `(x²-y²)/(x²+y²) == 1/2 && x²+y² < 10⁻¹⁰ && x > 0 && y > 0` (solve `x`; `y -> 10⁻⁶`).
- **Ideal saturation for declined polynomial systems.** When `Solve` declines a
  polynomial system as positive-dimensional (`Solve::nsdim`) because an excluded
  component (`x = 0` / `y = 0`) makes it so, a Rabinowitsch slack `w·∏dᵢ == 1` for the
  disequations `dᵢ ≠ 0` saturates the ideal; the remaining variety is
  zero-dimensional, so `Solve` of the augmented system returns finitely many roots,
  from which `w` is dropped and each root verified. This reaches
  `x⁴y³ - 3x²y + y⁴ == 0 && 4x³y³ - 6xy == 0 && x ≠ 0 && y ≠ 0`.
- **1-variable real transcendental root scan.** A single real variable with one
  equation `lhs == rhs` (plus any bounds) that `Reduce`/`Solve` decline is solved by
  bracketing a **pole-free refactoring** of `lhs - rhs` — its numerator once the
  denominators of any `Tan`/`Sec`/`Cot`/`Csc`/`Tanh`/… are cleared, so the whole
  oscillating-but-smooth function is bracketable where the raw residual's poles are
  not — then refining the bracket by high-precision bisection and verifying. This
  reaches `Tan[x] == x && x > 10^6` (a root just below `(n+½)π`, `n ≈ 318310`).
- **Numerical witness for transcendental / inexact Real systems.** `Reduce` is not a
  sound decision procedure over transcendental functions or machine-precision reals
  (it wrongly reports `False` for `0 < x < 0.001 && Sin[1/x] > 0.999`). When the
  statement contains an inexact real or a transcendental head (including `Exp`,
  `PolyGamma`, …), its `False` is **not** trusted as `{}`. As the last resort (after
  the exact methods and the grid sampler, so an exact witness is always preferred), a
  **least-infeasibility** search minimises a penalty built from *every* constraint —
  squared residuals for equalities and one-sided hinges `max(0, ·)²` for inequalities
  (disequations skipped, satisfied almost everywhere) — over several seeds, and
  verifies the point to a **numeric tolerance**. Because the whole constraint set
  shapes the objective (not equalities alone), the optimiser stays inside the feasible
  box and halts on an open feasible region rather than at an excluded minimiser:
  `E^(−a x) Cos[b x] == 0.1 && … && x ≠ y && a > 0`, the Rastrigin sub-level set
  `x² − 10 Cos[2π x] + y² − 10 Cos[2π y] + 20 < 0.1 && x ≠ 0 && y ≠ 0`, and — after
  **folding auxiliary definitions** (an equality `s == c` on a symbol `s` that is not a
  listed variable pins `s -> c` and drops out) — the pinned-constant system
  `d1 == v²/(2 g (μ − Sin t)) && … && d1 == 3.2 && g == 9.8 && 0 < t < 0.1`.
- **Structured candidate sampling (Complexes / Reals).** As a last resort, the
  statement is evaluated at a small ordered grid of interesting values
  (`-1, 1, ±2, 0, ±½, I, ±I, 1 ± I, …`) and any point that verifies is kept — a
  branch-cut disequation such as `Sqrt[z²] != z` (at `z = -1`) or
  `Log[x y] != Log[x] + Log[y]` (at `x = y = -1`) is witnessed this way. Purely
  additive: it never claims `{}`.
- **Gröbner emptiness certificate.** When a polynomial system is declined as
  positive-dimensional (`Solve::nsdim`), the equalities together with the Rabinowitsch
  polynomial `t·(∏ dᵢ) − 1` for the disequations `dᵢ ≠ 0` are handed to `GroebnerBasis`;
  a basis of `{1}` proves the system inconsistent over ℂ (hence ℝ and ℤ) → `{}`. This
  is how the 2×2 nilpotent system below is proven empty (nilpotent ⟹ `det = 0`).

**Options**:
- `Modulus -> p` — a nonzero `p` solves over `Z/pZ`.
- `Method`, `WorkingPrecision`, `RandomSeeding` — accepted and ignored (the engine
  is exact and deterministic).

**Diagnostics**:
- `FindInstance::optx` — an unrecognised trailing option (leaves the call
  unevaluated).

**Examples**:

```
In[1]:= FindInstance[x^2 == 2, x]
Out[1]= {{x -> -Sqrt[2]}}

In[2]:= FindInstance[x^2 + y^2 <= 1, {x, y}, Reals]
Out[2]= {{x -> 0, y -> 0}}

In[3]:= FindInstance[x^2 - 3 y^2 == 1 && 10 < x < 100, {x, y}, Integers]
Out[3]= {{x -> 26, y -> -15}}

In[4]:= FindInstance[x^2 < 10 && x > 0, x, Integers, 3]
Out[4]= {{x -> 1}, {x -> 2}, {x -> 3}}

In[5]:= FindInstance[Xor[a, b, c, d] && (a || b) && ! (c || d), {a, b, c, d}, Booleans]
Out[5]= {{a -> True, b -> False, c -> False, d -> False}}

In[6]:= FindInstance[x^2 + y^3 == 3 && x + 2 y >= 4 && x y == 5, {x, y}, Reals]
Out[6]= {}

In[7]:= FindInstance[x^2 - 61 y^2 == 1 && x > 0 && y > 0, {x, y}, Integers]
Out[7]= {{x -> 1766319049, y -> 226153980}}

In[8]:= FindInstance[Sin[1/x] == 0 && 0 < x < 10^-5, x, Reals]
Out[8]= {{x -> 1/(31831 Pi)}}

In[9]:= FindInstance[a^3 + b^3 + c^3 == d^3 && a > 0 && b > 0 && c > 0 && d > 0,
          {a, b, c, d}, Integers]
Out[9]= {{a -> 5, b -> 4, c -> 3, d -> 6}}

In[10]:= FindInstance[Total[Array[c, 15]*Prime[Range[15]]] == 500 &&
           And @@ Thread[0 <= Array[c, 15] <= 1], Array[c, 15], Integers]
Out[10]= {}   (* sum of the first 15 primes is 328 < 500 -> provably empty *)

In[11]:= FindInstance[0 < x < 0.001 && Sin[1/x] > 0.999, x, Reals]
Out[11]= {{x -> 0.000903027}}          (* numerical witness; Reduce wrongly says False *)

In[12]:= FindInstance[a^2 + b c == 0 && a b + b d == 0 && a c + c d == 0 &&
           b c + d^2 == 0 && a d - b c != 0, {a, b, c, d}, Reals]
Out[12]= {}                            (* M^2==0 forces det==0; Gröbner {1} certificate *)

In[13]:= FindInstance[Xor[p, q] && Implies[q, r] && Not[Equivalent[p, r]], {p, q, r}, Booleans]
Out[13]= {{p -> True, q -> False, r -> False}}
```

**Not covered (sound declines — left unevaluated)**: exact-symbolic transcendental
instances with no periodic closed form and no inexact/transcendental trigger for the
numerical search; positive-dimensional nonlinear real systems with irrational fibres
that are *non-empty* (which `Reduce` also declines, e.g.
`x^2 + y z == 1 && x + 2 y <= 3 z + 1 && x y z > 7` — the Gröbner check only certifies
emptiness); region (`x ∈ reg`) constraints; bare-disequation statements `Reduce` itself
declines (`x != 0`); and integer systems whose only witnesses lie beyond the bounded
search budget (e.g. `a^4 + b^4 + c^4 == d^4`, whose smallest positive solution is near
`4·10^5`).

**Wave 5 (2026-11).** A count beyond any instance set (a bigint) asks for all of them.

## CylindricalDecomposition

`CylindricalDecomposition[expr, vars]` gives a **cylindrical algebraic decomposition of the
real solution set** of `expr` — a quantifier-free `And`/`Or` formula in which each variable
is bounded cylindrically in terms of the earlier ones. `expr` is a logical combination of
polynomial equations and inequalities; a `List` in the statement slot is read as the
conjunction of its elements (`CylindricalDecomposition[{e1, e2}, vars]`), and `vars` is a
symbol or a `List` of symbols.

```
CylindricalDecomposition[x^2 > 1, {x}]           x < -1 || x > 1
CylindricalDecomposition[x^2 == 4, {x}]          x == -2 || x == 2
CylindricalDecomposition[x y > 1, {x, y}]        (x < 0 && y < 1/x) || (x > 0 && y > 1/x)
CylindricalDecomposition[x^2 + y^2 <= 1, {x, y}] -1 <= x <= 1 && -Sqrt[1-x^2] <= y <= Sqrt[1-x^2]
```

**Domain.** The decomposition is always over the **Reals** — that is the sole semantic
difference from `Reduce`, which defaults to the Complexes for equations. So an equation with
no real solution reduces to `False` (`CylindricalDecomposition[x^2 == -1, {x}]` → `False`),
and an inequality is a real sign statement even without an explicit domain. An explicit
`Reals` third argument is accepted (redundant); any other third positional (another domain,
an operation-direction argument) is not supported and stays unevaluated.

**How it works.** `CylindricalDecomposition` is a thin front-end that forces the Reals domain
and delegates to `Reduce`, whose Reals engine already emits the merged cylindrical formula:
Fourier–Motzkin for the linear case, the sign diagram for one variable, and the McCallum
projection + partial-CAD lifting engine (`reduce_cad`) for the multivariate nonlinear case.
The closed unit-disk example above shows the boundary merge closing the outer range
(`-1 <= x <= 1`) for a closed region, while a strict region stays open. `Reduce`'s options
(`Modulus`, `Cubics`, `Quartics`, `WorkingPrecision`, …) may be given and are forwarded.

**Speed (v0.6079).**
- The Positivstellensatz/SOS emptiness stage before the CAD gives up as soon as it
  finds a point inside the region, since no emptiness certificate can exist then. The
  sample is the origin plus a fixed cloud in [-3, 3]ⁿ. Every nonempty region used to
  run its full numeric descent first: the unit disc went from 8.4 to 0.7 ms.
- A fibre bound is the branch exactly as `Solve` gives it. The bounds are no longer
  `Simplify`'d: that returned every one unchanged and was most of a two-variable
  decomposition's time.
- Every exact sign or order test (`flint_qqbar_compare`) first tries certified ball
  arithmetic over the expression tree (rational leaves, sums, products, powers and
  roots of positive balls, `Root` leaves). Only when the two balls overlap, or
  realness cannot be shown, does it form the exact minimal polynomials.

**Diagnostics / declines (sound — stays unevaluated).** As with `Reduce`, an undecidable sign
or ordering (the real-algebraic oracle returning "unknown", or FLINT absent) makes
`CylindricalDecomposition` return unevaluated rather than a wrong formula. It therefore
declines on the cases the CAD engine declines — in particular a **positive-dimensional
nonlinear system with irrational fibres**, e.g.
`CylindricalDecomposition[x^2 + y^2 + z^2 == 1 && x > 0 && y > 0 && z > 0, {x, y, z}]` (the
rational-fibre limitation of the multivariate CAD). An invalid variable specification or an
unsupported third positional also leaves the expression unevaluated.

## SolveAlways

**Audit wave 4.** When the parameter equations have a family of solutions, the largest subset of parameters they determine is solved for, preferring a solution without symbolic denominators (`SolveAlways[x^2 + a x + b == (x + c)^2, x]` is `{{a -> 2 c, b -> c^2}}`).


Finds values of parameters (the symbols appearing in `eqns` but **not** in
`vars`) that make every equation in `eqns` hold for every value of `vars`.
The reduction is: each `lhs == rhs` is rewritten as the polynomial
`lhs - rhs`; `CoefficientList[lhs - rhs, vars]` exposes every coefficient
as a polynomial in the remaining symbols; every such coefficient must
vanish; the resulting system is fed to `Solve` with the parameters as
unknowns.
- `SolveAlways[eqns, vars]`

**Scope**:
- `eqns` may be `Equal[lhs, rhs]`, a `List[Equal[...], ...]`, or an
  `And[Equal[...], ...]`.  `True`/`False` sentinels arising from the
  evaluator's pre-pass on `==` are folded into the trivial answers.
- `vars` is a symbol or a `List` of symbols.
- Transcendental functions of `vars`: each `lhs - rhs` is rewritten with
  `TrigToExp` and expanded; the kernels `E^(c v)` and `Log[v]` become
  independent generators (the functions `v^j E^(c v) Log[v]^l` are linearly
  independent), and their coefficients must vanish:
  `SolveAlways[a Sin[x] + b == 0, x]` is `{{a -> 0, b -> 0}}`,
  `SolveAlways[a Cos[x]^2 + b Sin[x]^2 == 1, x]` is `{{a -> 1, b -> 1}}`.  Any
  other function of `vars` (`Sqrt[x]`, `Log[x + 1]`) leaves the call
  unevaluated.
- The empty-parameter case (every symbol in `eqns` already appears in
  `vars`) returns `{}` — the reference's convention that there are no
  parameter values to report regardless of whether the polynomial is
  identically zero.
- `Unequal` (`!=`), `Or`-combinations of equations, radicals
  (`Sqrt[a x] == ...`), and `Series`-with-`O[x]^n` stripping are **not**
  handled in this version; those inputs will produce a `Solve`-level
  result on whatever coefficient system `CoefficientList` produces, which
  may not be the SolveAlways-correct answer.

**Diagnostics**:
- `SolveAlways::argt` — wrong number of arguments.
- `SolveAlways::eqf` — `eqns` contained a non-`Equal` element.
- `SolveAlways::ivar` — `vars` was not a symbol or non-empty list of
  symbols.

**Examples**:

```
In[1]:= SolveAlways[a x + b == 0, x]
Out[1]= {{b -> 0, a -> 0}}

In[2]:= SolveAlways[(a + b) x + (a - b) y == 0, {x, y}]
Out[2]= {{a -> 0, b -> 0}}

In[3]:= SolveAlways[{a x + b == 0, c x + d == 0}, x]
Out[3]= {{b -> 0, a -> 0, d -> 0, c -> 0}}

In[4]:= SolveAlways[(a - b) x == 0, x]
Out[4]= {{b -> a}}
```

## Root

**Audit wave 4.** A linear or quadratic polynomial with rational coefficients gives the root in radicals (`Root[#^2 - 2 &, 1]` is `-Sqrt[2]`, `Root[#^2 + 1 &, 1]` is `-I`), and a rational root of an integer polynomial is that rational (`Root[#^3 - 8 &, 1]` is 2); other roots stay Root objects. The machine value only selects the candidate rational q; q is accepted only when it is an exact root and exactly the k-th one: #(real roots < q) < k <= #(real roots <= q), with multiplicity. The count is exact: the polynomial is factored over Z, and the real roots of each other factor are isolated with arb and compared with q, raising the precision until every comparison is decided (declined at 16384 bits). Before this check, rounding could land on a different, nearby rational root (`Root[#^4 - 3 #^2 + 2 &, 1]`, which is `-Sqrt[2]`, was returned as `-1`).



Held symbolic representation of an indexed root of a univariate polynomial.

- `Root[Function[t, p[t]], k]` — the `k`-th root of `p` (1-indexed), the
  roots counted with multiplicity (`k` runs over `1..deg p`):
  `N[Root[#^2 (# - 1) &, 2]]` is `0.` and `N[Root[#^2 (# - 1) &, 3]]` is `1.`.
- The polynomial is kept with a positive leading coefficient, as in the
  reference: `Root[-#^3 - 2 # + 1 &, 1]` is `Root[-1 + 2 #1 + #1^3 &, 1]`; the
  roots and their index are unchanged (v0.591).
- A named pure function is rewritten to the slot form:
  `Root[Function[{v}, v^3 - v - 1], 1]` is `Root[#1^3 - #1 - 1 &, 1]`. Until
  pzqroot it was kept named, and no reader of Root saw a polynomial, so it never
  numericalised.
- A Root that is not a polynomial in `#1` stays unevaluated, as does its `N`.
  Such a Root is a constant function (`Root[-1 - s + s^3 &, 1]`, which has no
  slot), or has the slot under a non-polynomial head (`Root[f[#^3 - # - 1] &, 1]`).
  `PossibleZeroQ` treats it as an opaque quantity, never as zero.

**Canonical index `k`** (matches the reference):

1. **Real roots first**, ordered ascending by value.
2. **Complex roots** afterwards, ordered by `Re` ascending; ties broken by
   `|Im|` ascending; within a conjugate pair the negative-`Im` member comes
   first.

This is the convention used by both `Solve`'s emission and `N[Root[..]]`'s
numericalization, so `Root[f, 1]` always refers to the same root regardless
of how it was produced.

**Non-real coefficients** (v0.6512). For a polynomial with non-real
coefficients there are no conjugate pairs, and the reference numbers the roots
differently:

1. by real part, ascending;
2. among roots with equal real parts, the non-real ones first, by imaginary
   part ascending, and then the real one.

For example, `(# - 1 - I)(# - 1 + 2 I)(# - 1) &` has roots `1 - 2 I, 1 + I, 1`,
and `(# - I)(# + 2)(# - 3 I) &` has roots `-2, I, 3 I`.

`N[Root[f, k]]` solves such a polynomial over the complex numbers with the
`NRoots` engines (`nroots_root_complex`: Aberth, falling back to the companion
matrix), Newton-polishes each root at working precision, and numbers the roots
in this order. Two details:

- A component that is only solver noise (below `2^-(target + 16)` of the
  other) is chopped, so `0. + 1. I` prints cleanly. A genuine small part such
  as `10^-10 + I` is kept.
- Roots count with multiplicity. A root of multiplicity 3 or more is accurate
  only to about `1/m` of the working precision, so a tiny imaginary or real
  residue can remain.

Before v0.6512 these `Root` objects stayed unevaluated under `N`. So a
`RootSum` over a Gaussian-coefficient denominator, which `Integrate` returns,
could not be checked numerically.

**Machine-real coefficients at a higher precision (v0.6574).** In
`N[Root[f, k], prec]`, a machine real inside `f` is taken at its exact dyadic value
before the coefficients are expanded. Previously `Expand` did the coefficient
arithmetic in doubles: `(1 - 2 a + a^2)/(64 a^2)` at `a = -1.72194` had 53 bits, and
every rung of a precision ladder saw the same root. The root is now accurate to
`prec`. A machine request is unchanged. This is what let PossibleZeroQ confirm a
`RootSum` antiderivative over Q(a) at a sampled point.

**RootSum with inexact coefficients (v0.6574).** `RootSum[f, form]` whose
polynomial has numeric, inexact coefficients evaluates to the numeric sum of `form`
over the roots of `f` (NRoots at the coefficients' precision), as in the reference:
`RootSum[#^2 - 2. &, #^2 &]` is `4.`. Exact or symbolic coefficients are untouched.

**A body holding an operator call (v0.7311).** `RootSum` and `Function` both hold
their arguments, so in `RootSum[#^2 - 2 &, (# D[Log[x - #], x]) &]` the `D` stayed a
call: `D` threaded through it as `Derivative[0, 1][D][...]`, `PossibleZeroQ` sampled
`D[Log[3 - #], 3]` and called the sum zero, and `Integrate` returned 0 for the
integrand 4/(x^2 - 2). A body holding `D`, `Dt`, `ReplaceAll` or `ReplaceRepeated` is
now evaluated once, in slot form, like `Evaluate` before it: the sum above is
`4/(-2 + x^2)`. A call that evaluation leaves in place (`D[f[x, #], x]`) stays as
given.

**A body rational in the root over any coefficients (v0.6924).** `RootSum[p, R &]`
with `R` a rational function of `#` is evaluated as the trace of `R` over the
coefficient field (`R = N/D`: `N D^-1 mod p`, then Newton's power sums), and the coefficients may now be any expressions free of `#`, not only
symbols and numbers: `RootSum[#^3 - 2 &, # Sqrt[x]/(1 + # Sqrt[x]) &] = 6 x^(3/2)/(1 +
2 x^(3/2))`. D of a RootSum log part over a radical of x gives exactly such a body, so
`D[F, x] - f` of those answers now reduces (benchmark 267). A body that is not
arithmetic in the root (`Log[g - #]`) is still left alone.

The trace is computed over independent symbols standing for the non-arithmetic
coefficient kernels (`E^x`, `Sqrt[1 + E^(2 x)]`), which are put back afterwards: it
is a rational identity in its coefficients, so this is sound exactly as a symbolic
coefficient was, and over the kernels themselves Together and the gcd ran past 20 s
on a degree-4 body. `D^-1 mod p` is the solution of the n x n linear system of
multiplication by `D` on `1, #, ..., #^(n-1)` modulo `p` (singular exactly when `D`
shares a factor with `p`). The extended gcd gives the same unique inverse, but its
remainder sequence swells over parametric coefficients: `(s - x - #) q(#)` against a
sextic `p` took over 30 s, the 6 x 6 solve 2 ms. The expanded body is also taken one
denominator at a time, since the trace is linear.

**N of a RootSum solves its polynomial once (v0.6922).** `N[RootSum[p, f]]`
sums `f[Root[p, k]]` for k = 1..d. The `Root` memo is keyed per k, so every k
used to re-run the d × d companion-matrix QR. The eigenvalue sets of the last
few companion matrices are now kept. The key is the exact coefficients, the
working precision and the machine flag, so every k shares one solve and only
selects and refines its own root. For klein-022's degree-32 `RootSum` at a
point: 7.2 s → 0.17 s at machine precision, 29 s → 0.67 s at 15 digits. The
values are unchanged.

**Closed form over a field of nested-radical constants (v0.6921).** The
Lagrange closed form `Sum c(r)/(x - r) = A(x)/d(x)` (what `D` of a Trager or
GeneralisedGoursat `RootSum` reaches) used to be assembled and passed to
`Together`. When the constants are nested radicals, that combine ran over the
free ring before any relation was applied. It is now taken in canonical form over
the constant field `K`, which is built exactly as a tower (`simp_constfield`):
- with a radical h of x, in the radical function field `K(x)[h]/(h^2 - R)`;
- otherwise, over `K(x)`.

The relations of the constants and of h are applied as the result is built.
For `G-s11-sqrt-klein-022` (degree 32, over Q(√7, √(−11 − 4√7))),
`D[RootSum[..], x]` takes 0.17 s instead of 14.7 s (about 30 s before v0.6920).
Every nested constant cancels: the result is one 106-leaf fraction in x and
`Sqrt[-2 + x - 3 x^2 + x^3 - x^4]`, where it was 267 leaves before. Constants that
are not nested keep the `Together` form as before. Since v0.6923 the field
path also covers algebraic constants that are not nested, provided a radical of
x is present (17^(1/3) and √3 beside (x³ − 2)^(1/3)). That brought the 116
benchmark-265 answers' `D[F, x]` from 733 s to 155 s.

**Attributes:** `NHoldAll`, `Protected`, as in the reference (it was
`HoldAll` before v0.6512). The index evaluates, so `Table[Root[f, k], {k, 3}]`
and `k = 2; Root[f, k]` work, while the `Function` holds its own body.

**Numericalization** — `N[Root[f, k]]` and `N[Root[f, k], prec]`:

The pipeline is companion-matrix QR → Sturm certificate → canonical sort →
Newton refinement → basin verification. Both real and complex roots are
returned as MPFR values (`Complex[MPFR, MPFR]` for complex). Failure modes:

- `Root::nonint` — polynomial has non-integer coefficients (deferred case).
- `Root::indx`   — `k` is outside `1..deg(p)`.
- `Root::conv`   — QR or Newton did not converge after one precision retry.

Examples:
```
In[1]:= N[Root[Function[#^3 - 2 # - 5], 1], 30]
Out[1]= 2.094551481542326591482386540580

In[2]:= N[Root[Function[#^3 + # + 1], 1], 20]    (* real root first *)
Out[2]= -0.68232780382801932737

In[3]:= N[Root[Function[#^3 + # + 1], 2], 20]    (* conj pair: -Im first *)
Out[3]= 0.34116390191400966368 - 1.1615413999972519361 I

In[4]:= N[Root[Function[#^3 + # + 1], 3], 20]
Out[4]= 0.34116390191400966368 + 1.1615413999972519361 I
```

**Transcendental roots** — `Root[{f, x0}]`:

The real root of a (generally transcendental) pure function `f` of `#1` lying
at the approximation `x0`, e.g. `Root[{#1 - 2 Sin[#1] &, 1.89549}]`. This is
what `Reduce` emits for an exp-trig-polynomial breakpoint (see Reduce).

- **Certified**: evaluation runs interval Newton in arb on the window
  `x0 (1 ± 2^-24)`; `N(X) = m - f(m)/f'(X)` landing inside `X` proves that `X`
  holds exactly one simple root. A machine `x0` is canonicalised to the
  nearest machine number of that root (`Root[{Cos[#1] - #1 &, 0.739085133}]`
  becomes `... 0.7390851332151607`); an `x0` that is not at a simple root is
  `Root::invrt` and stays unevaluated.
- `N[Root[{f, x0}], prec]` refines to any precision; `NumericQ` is `True`, so
  comparisons (`Root[{...}] > 1`) decide numerically.

```
In[5]:= N[Root[{-Sin[#1] + #1/2 &, 1.8954942670339809}], 30]
Out[5]= 1.895494267033980947144035738094

In[6]:= Root[{Cos[#1] - #1 &, 0.7}]
Root::invrt: 0.7 is not equal to a root of Cos[#1] - #1 &.
Out[6]= Root[{Cos[#1] - #1 &, 0.7}]
```

**Wave 5 (2026-11).** The index is checked once, where `Root` is formed: `Root[f, k]` with `k` not an integer in `1..deg f` is `Root::indx` ("Index k should be a machine-size integer between 1 and n.") and stays unevaluated.

## ToRadicals


Convert held `Root[Function[poly], k]` objects in an expression into
closed-form radical expressions.

- `ToRadicals[expr]`

**Features**:
- **Canonical order is decided on values, not roundoff (v0.6040).** The numeric path sorts its QR eigenvalue estimates before Newton refinement, and compares Re and |Im| within the estimates' accuracy (2^-30 relative from LAPACK, half the working precision from MPFR QR). Roots on the imaginary axis and conjugate pairs therefore take the same index on every LAPACK build: `Root[49 + 18 #^2 + #^4 &, 4]` is `3.83 I` everywhere.

- `Protected`.
- A polynomial with inexact coefficients gives the root's numerical value
  (`ToRadicals[Root[#^3 - 2.0 &, 1]]` is `1.25992`), not a Cardano form whose
  rounding would leave a spurious imaginary part.
- Closed-form radicals are always returned when the polynomial has degree
  at most four — linear (trivial), quadratic (`Sqrt`), cubic (Cardano), and
  quartic (Ferrari via the depressed quartic + resolvent cubic).
- Binomial Root objects `Root[Function[a #^n + b], k]` are reduced to
  radicals for any degree `n`, using the principal `n`-th root multiplied
  by `(-1)^(2 (k-1) / n)`.
- A reducible or non-squarefree polynomial of degree ≥ 5 is factored over
  the rationals and solved factor by factor, each root repeated by its
  multiplicity: `ToRadicals[Root[(# - 1)^2 (#^3 + 2) &, 1]]` is `-2^(1/3)`.
  The conversion succeeds only when every factor is solvable.
- Other Root objects of degree ≥ 5 are returned unchanged — the system
  makes no attempt at solvable-Galois detection (cf.
  The reference's note "ToRadicals cannot find them").
- **RootSum.** `ToRadicals[RootSum[p, f]]` expands to the explicit sum of `f`
  over the roots of `p`, counted with multiplicity as `RootSum` and
  `N[RootSum[...]]` count them. Each root is `Root[p, k]` (evaluated, so a
  rational root or a root of a lower-degree factor is reduced first), written in
  radicals as above. When any root has no radical form, the `RootSum` is left
  unchanged; it is never expanded partially. A body that is not a `Function`
  (`RootSum[p, f]` with a symbol `f`) is applied as `f[r]`. A `RootSum` inside a
  larger expression is reached by the same recursive walk as `Root`.
- The k-th radical root is selected to agree with `N[Root[poly, k]]`'s
  canonical ordering (real-first ascending, complex by `Re` / `|Im|` /
  negative-`Im` first) — each formula's natural emission order is
  numerically matched against `root_numericalize` at machine precision.
  When the polynomial carries parametric coefficients (no numericalisation
  possible), the natural per-formula index `k - 1` is used and the result
  is allowed to disagree with `expr` for some parameter values, matching
  the reference's `nongen` behaviour.
- Walks its argument recursively, so `Root[..]` nodes inside `List`,
  `Equal`, `Less`, `Greater`, `And`, `Or`, `Not`, `Implies`, ... thread
  automatically — every `Root` anywhere in the tree is processed
  independently and the surrounding structure is preserved.
- Idempotent: `ToRadicals[ToRadicals[expr]] === ToRadicals[expr]`, since a
  successful conversion produces an expression free of `Root[..]` nodes.

```mathematica
In[1]:= ToRadicals[Root[Function[#^2 + 3 # + 5], 1]]
Out[1]= 1/2 (-3 - I Sqrt[11])

In[2]:= ToRadicals[Root[Function[#^2 + 3 # + 5], 2]]
Out[2]= 1/2 (-3 + I Sqrt[11])

In[3]:= ToRadicals[Root[Function[#^5 - 2], 3]]
Out[3]= (-1)^(4/5) 2^(1/5)

In[4]:= With[{r = ToRadicals[Root[Function[#^4 + 3 #^3 - 5 #^2 - 7 # + 9], 1]]},
              Chop[N[r^4 + 3 r^3 - 5 r^2 - 7 r + 9, 30]]]
Out[4]= 0

In[5]:= ToRadicals[Root[Function[#^5 - # - 1], 1]]      (* non-binomial deg 5 *)
Out[5]= Root[#1^5 - #1 - 1 &, 1]

In[6]:= ToRadicals[Root[Function[#^2 - 2], 2] < 3]      (* threading *)
Out[6]= True

In[7]:= ToRadicals[RootSum[1/2 + #^3 &, 1/3 Log[(1 + 3 x^2)^(1/3)/(-1 + x) - #] #^2 &]]
Out[7]= 1/3 (-1/2)^(2/3) Log[-(-1/2)^(1/3) + (1 + 3 x^2)^(1/3)/(-1 + x)] + Log[1/2^(1/3) + (1 + 3 x^2)^(1/3)/(-1 + x)]/(3 2^(2/3)) - ((-1)^(1/3) Log[(-1)^(2/3)/2^(1/3) + (1 + 3 x^2)^(1/3)/(-1 + x)])/(3 2^(2/3))

In[8]:= ToRadicals[RootSum[#^5 - # - 1 &, Log[x - #] &]]   (* not solvable *)
Out[8]= RootSum[#1^5 - #1 - 1 &, Log[x - #1] &]
```

## CountRoots

`CountRoots[poly, x]` is the number of real roots of the univariate polynomial
`poly`, counted with multiplicity. `CountRoots[poly, {x, a, b}]` counts the
roots in the closed interval `[a, b]` (real `a`, `b`, either end may be
`-Infinity` / `Infinity`), or, when `a` or `b` is complex, in the closed
rectangle with opposite corners `a` and `b`.
The zero polynomial vanishes at every point, so `CountRoots[0, x]` and
`CountRoots[0, {x, 0, 1}]` are `Infinity` (audit CountRoots#1).

```
In[1]:= CountRoots[Product[x - k, {k, 1, 20}] - x^19/2^23, x]
Out[1]= 10
In[2]:= CountRoots[x^40 - 2 (10 x - 1)^2, {x, 0, 1/5}]   (* two roots 1.4*10^-21 apart *)
Out[2]= 2
In[3]:= CountRoots[(x - 1)^2 (x - 3), {x, 1, 3}]
Out[3]= 3
In[4]:= CountRoots[x^12 - 1, {x, 0, 1 + I}]                (* 1, I on corners; 2 inside *)
Out[4]= 4
```

- The count is exact. `poly` is split into its squarefree decomposition
  `c prod f_i^e_i`; each `f_i` contributes `e_i` times its number of distinct
  roots.
- Real intervals: Sturm's theorem on each `f_i` (primitive pseudo-remainder
  sequence, signs restored), plus one when `f_i(a) = 0`; infinite ends by the
  signs of the leading terms.
- Rectangles: the roots on the boundary are counted exactly (on the edge
  `Im z = c`, `f(t + I c) = U(t) + I V(t)` and the roots are the real roots of
  `gcd(U, V)`; corners counted once); the interior from certified isolating
  balls of all roots, raising the precision until every ball meeting the
  boundary is accounted for by an exact boundary root.
- Coefficients: rational numbers; an approximate coefficient or end stands for
  its exact binary value. Gaussian rational coefficients for a real count (the
  real roots of `gcd(Re p, Im p)`).
- Unevaluated: a second variable (`CountRoots::nuniv`), a non-polynomial or an
  irrational coefficient such as `Sqrt[2]` (`CountRoots::nmet`; not yet
  supported), a rectangle with non-real coefficients. Both messages go through
  the message funnel.
- Attributes: `Protected`. Symbolic (an Integer out), so no packed / NDArray /
  `Compile` surface.

## Reduce`SOSCertificate

The exact certificate behind `Reduce`'s sum-of-squares (Positivstellensatz)
stage, exposed for Lean certification (`Certify`, see
[formal verification](formal-verification.md)).
- `` Reduce`SOSCertificate[q, {g1, …}, {x1, …}] ``

**Features**:
- `Protected`. Lives in the `` Reduce` `` context, which is never on
  `$ContextPath`.
- Proves `q >= 0` on `{g_i >= 0}` by a Putinar representation
  `q == σ0 + Σ σ_i g_i` with every `σ` a sum of squares, found by the same
  engine as `Reduce` (numeric SDP guide by alternating projection, facial
  reduction at a rational zero, then exact rational verification).
- The result is a list of blocks `{m, b, Q}`: `m` is `1` (for `σ0`) or the
  multiplier `g_i`, `b` a list of basis polynomials (possibly shifted by the
  facial reduction) and `Q` an exact rational positive semidefinite Gram
  matrix, such that `q == Σ m b.Q.b` identically.
- `$Failed` when no certificate is found (e.g. a point with `q < 0` on the
  region, total degree above 8, a numeric guide that does not round to a
  verified certificate) or when Mathilda was built without LAPACK.

```mathematica
In[1]:= c = Reduce`SOSCertificate[x^4 + y^4 - x^2 y^2 + 1, {}, {x, y}];
In[2]:= Expand[Total[(#1 (#2 . #3 . #2)) & @@@ c] - (x^4 + y^4 - x^2 y^2 + 1)]
Out[2]= 0

In[3]:= Reduce`SOSCertificate[x^2 - 1, {}, {x}]
Out[3]= $Failed
```

## Solve`SolveLinearSystem

The linear-system specialist invoked by `Solve` for multi-variable inputs
(`And` / `List` of equations, or a single equation paired with a multi-symbol
variable list).  Reachable directly via its context-qualified name when the
caller has already classified its input.
- `Solve`SolveLinearSystem[eqns, vars]`
- `Solve`SolveLinearSystem[eqns, vars, dom]`

**Features**:
- `Protected`.
- `eqns` may be a single `Equal[lhs, rhs]`, `And[Equal[...], ...]`, or
  `List[Equal[...], ...]`.  `vars` must be a `List` of distinct symbols.
- Each equation is canonicalised to `lhs - rhs` and `Expand`-ed, then
  asserted affine in `vars`: coefficient of each `var` must be free of the
  variables, and the residual after subtracting `sum_j coeff_j * vars[j]`
  must also be free of the variables.  Non-affine systems return `NULL`
  (caller leaves `Solve` unevaluated).
- The m x (n+1) augmented matrix is built with variable columns in
  **reversed order** (M[i][0] is the coefficient of `vars[n-1]`).  This is
  what produces the reference's `Solve::svars` convention for under-determined
  systems: left-to-right Gauss--Jordan then naturally pivots on the
  right-most variable first, leaving left-most variables free.
- Gauss--Jordan elimination with symbolic-pivot selection: among non-zero
  candidates in the current column, prefer a concretely-non-zero entry
  (`Integer`, `Rational`, `Real`) over a symbolic one.  A column whose
  entries all simplify to zero (via `Cancel[Together[.]]`) becomes a free
  variable.  After reduction, any zero row whose augmented column is
  non-zero is detected as an inconsistency.
- Output shape:
  - Unique solution: `{{v1 -> e1, v2 -> e2, ...}}` (rules in input order).
  - Inconsistent system: `{}`.
  - Under-determined system: `{{pivot_vars -> exprs in free vars}}`; emits
    `Solve::svars`; free variables produce no rule.
  - Empty equation list (`Solve[True, vars]`): `{{}}` (tautology).
- Domain filtering (post-pass):
  - `Integers`: every emitted rule's RHS must be a concrete `EXPR_INTEGER`;
    otherwise the entire solution is dropped (`{}`).
  - `Reals`: any RHS that syntactically contains a `Complex[_, _]` head is
    treated as non-real and the whole solution is dropped.
  - `Complexes` (default): no filter.

```mathematica
In[1]:= Solve`SolveLinearSystem[{x + y == 3, x - y == 1}, {x, y}]
Out[1]= {{x -> 2, y -> 1}}

In[2]:= Solve`SolveLinearSystem[{x + y == 0}, {x, y}]
Solve::svars: Equations may not give solutions for all "solve" variables.
Out[2]= {{y -> -x}}                (* x free *)

In[3]:= Solve`SolveLinearSystem[
            {x + y + z == 6, 2 x - y + z == 3, x + 2 y - z == 2},
            {x, y, z}]
Out[3]= {{x -> 1, y -> 2, z -> 3}}
```

## Solve`SolveNonlinearSystem

The nonlinear polynomial-system specialist invoked by `Solve` when the
linear-system specialist declines a non-affine system.  Reachable directly via
its context-qualified name.
- `Solve`SolveNonlinearSystem[eqns, vars]`
- `Solve`SolveNonlinearSystem[eqns, vars, dom]`

**Features**:
- `Protected`.
- `eqns` may be a single `Equal[lhs, rhs]`, `And[Equal[...], ...]`, or
  `List[Equal[...], ...]`.  `vars` must be a `List` of distinct symbols.
- **Parametric systems** (any free symbol besides the variables) take the
  Gröbner basis over Q(params) (`CoefficientDomain -> RationalFunctions`),
  with no limit on the number of parameters (it was three until v0.6127, so
  a momentum-routing system in four momenta stayed unevaluated), and each
  back-substituted root is `Cancel`-ed.  The univariate solver factors a
  polynomial with symbolic coefficients before any radical formula, at
  every degree, so `(d^2 - q1^2)(d^2 - (2 l2 + q1)^2)` expanded gives
  `d -> +-q1, +-(2 l2 + q1)` rather than nested radicals.
- Each equation `lhs == rhs` is put over a common denominator (`Together`); the
  **`Numerator`** is taken as the polynomial equation and a non-constant
  **`Denominator`** is recorded so denominators clear for rational systems
  (`1/x + 1/y == 1`).  The numerator is then **`Expand`-ed**, so products and
  powers of sums (`(x - 1)^2 + y^2 == 1`, `(x + y)(x - y) == 0`) distribute to a
  sum of monomials before Gröbner conversion — the GBPoly single-term parser
  cannot ingest `Power[Plus, k]` / `Times[Plus, ...]` directly.  Every numerator
  must then be a polynomial over Q in `vars` (a transcendental head, a radical /
  non-integer power, or a foreign symbol makes the specialist decline -> `NULL`).
  The numeric analogue `NSolve` expands identically.  For a pure polynomial the
  denominator is `1` and this reduces to `Expand[lhs - rhs]`.
- **Spurious-root pruning:** a completed tuple that drives any recorded
  denominator provably to zero is dropped (a den-zero point is a spurious root
  introduced by clearing).  `{(x - y)/(x + y - 2) == 0, x y == 1}` returns only
  `{{x -> -1, y -> -1}}` — the `{1, 1}` candidate zeroes `x + y - 2`;
  `{1/(x - 1) == 1/(y - 1), x + y == 2}` returns `{}` (its only candidate is a
  pole).  `Together` cancels removable factors, so `(x^2 - 1)/(x - 1)` is treated
  as `x + 1`.
- **Parametric systems:** a free symbol that is neither a solve variable nor a
  known constant (`Pi`, `E`, …) is treated as a **parameter**.  When any are
  present, the lex Gröbner basis is computed over the field `Q(parameters)` by
  reusing `GroebnerBasis`'s `CoefficientDomain -> RationalFunctions` engine, and
  the same triangular back-substitution runs with the symbolic univariate solver.
  `{x + y == a, x y == b}` → `{{x -> (a - Sqrt[a^2 - 4 b])/2, …}, …}`;
  `{x^2 == a, x + y == 0}` → `x -> ±Sqrt[a]`.  A basis generator free of all solve
  variables is a coefficient-field constant: a nonzero number → `<1>` → (generic)
  inconsistency → `{}`; a parameter-dependent one is a consistency/nondegeneracy
  condition and is **declined** (unevaluated) rather than guessed — case-splitting
  is reserved for `Reduce`.  No `ConditionalExpression` nondegeneracy guards are
  emitted (matching `Solve`, not `Reduce`).  More than three distinct parameters
  declines.
- **Parametric quadratics are factored first.** A univariate quadratic whose
  coefficients carry a parameter goes through `Factor` over `Q(parameters)`
  before the quadratic formula, so content comes off and a discriminant that is a
  square in `Q(parameters)` splits: `Solve[a^2 b^3 (1 + 3 c + 2 c^2) == 0, c]` is
  `{{c -> -1}, {c -> -1/2}}`, not `(-3 a^2 b^3 -+ Sqrt[a^4 b^6])/(4 a^2 b^3)`, and
  `Solve[a + (2 a + b) c + 2 b c^2 == 0, c]` is `{{c -> -1/2}, {c -> -a/b}}`. The
  formula's two roots are -1 and -1/2 only as a set: which is which depends on the
  branch of `Sqrt[a^4 b^6]`. The triangular search substitutes one root at a time,
  saw a coefficient it could not prove zero, and lost solutions, so a consistent
  system came back `{}` (before v0.6109). An irreducible quadratic still goes
  through the formula.
- A lexicographic Gröbner basis is computed via the Gröbner walk
  (`gb_groebner_walk`).  For a zero-dimensional ideal this basis is
  triangular: the univariate generator in the last variable is solved with
  `Solve`SolvePolynomialEquality` (forwarding the domain and the
  `Cubics` / `Quartics` flags), each root is back-substituted, and the search
  recurses variable by variable.  Every completed tuple is verified against
  the original equations (via `zero_test_decide`) before being accepted;
  duplicate tuples are removed.
- Output shape:
  - Finite solutions: `{{v1 -> a1, ...}, {v1 -> b1, ...}, ...}`.
  - Provably inconsistent system (unit ideal, or no domain points): `{}`.
  - Empty equation list (`Solve[True, vars]`): `{{}}` (tautology).
- Correctness policy: an empty `{}` is returned **only** when the ideal is
  provably inconsistent or a fully-solved zero-dimensional ideal has no
  solutions in the requested domain.  A branch on which no triangular
  generator can be found, or on which the univariate solver cannot reduce the
  generator, marks the search incomplete and the specialist returns `NULL`
  (Solve stays unevaluated) rather than emit a false `{}`.
- **Positive-dimensional ideals** (not every variable owns a pure-power
  leading monomial -> infinitely many solutions) are detected and left
  unevaluated with the advisory `Solve::nsdim`.  Solving in terms of free
  variables is reserved for future work.
- Domain filtering: `dom = Complexes` (default), `Reals`, or `Integers`.
  The domain is forwarded to the univariate step at every level, and a final
  per-tuple pass drops any solution with a non-real `Complex[_, _]` RHS
  (`Reals`) or a non-integer RHS (`Integers`).
- Safety: a per-generator total-degree gate (60) declines systems that could
  make the Gröbner computation blow up.

```mathematica
In[1]:= Solve[x y == 1 && x + y == 3, {x, y}]
Out[1]= {{x -> (1/2) (3 - Sqrt[5]), y -> (1/2) (3 + Sqrt[5])},
         {x -> (1/2) (3 + Sqrt[5]), y -> (1/2) (3 - Sqrt[5])}}

In[2]:= Solve[x^2 + y^2 == 1 && x == y, {x, y}]
Out[2]= {{x -> -1/Sqrt[2], y -> -1/Sqrt[2]}, {x -> 1/Sqrt[2], y -> 1/Sqrt[2]}}

In[3]:= Solve[x y == 6 && x + y == 5, {x, y}, Integers]
Out[3]= {{x -> 3, y -> 2}, {x -> 2, y -> 3}}

In[4]:= Solve[x^2 - y^2 == 0, {x, y}]
Solve::nsdim: The solution set is not zero-dimensional (infinitely many
solutions); Solve returned unevaluated.
Out[4]= Solve[x^2 - y^2 == 0, {x, y}]
```

## Solve`SolvePolynomialEquality

The polynomial-equality specialist invoked by `Solve`.  Reachable directly via
its context-qualified name when the caller has already classified its input.
- `Solve`SolvePolynomialEquality[lhs == rhs, var]`
- `Solve`SolvePolynomialEquality[lhs == rhs, var, dom]`

**Features**:
- `Protected`.
- Same algorithm and output shape as `Solve` for single polynomial equalities
  in one variable.  Does not parse options; the caller supplies them through
  the C-level entry point.

## Solve`SolveInverseFunctions

The inverse-function specialist invoked by `Solve` when the outermost
dependence on `var` is an elementary invertible head.  Reachable directly
via its context-qualified name when the caller has already classified its
input.
- `Solve`SolveInverseFunctions[lhs == rhs, var]`
- `Solve`SolveInverseFunctions[lhs == rhs, var, dom]`

**Features**:
- `Protected`.
- Recognised heads: `Log`, `Exp`, `Sin`, `Cos`, `Tan`, `Cot`, `Sec`, `Csc`,
  the hyperbolic counterparts (`Sinh`, `Cosh`, `Tanh`, `Coth`, `Sech`,
  `Csch`), their inverses (`ArcSin`, `ArcCos`, ..., `ArcCsch`), and
  `Power[g, n]` for integer `n >= 2`.  Also recognises `Power[E, g(x)]`
  as the canonical form of `Exp[g(x)]`.
- Special functions with a named inverse, in the variable argument (issue
  #163): `Erf`/`InverseErf`, `Erfc`/`InverseErfc`,
  `GammaRegularized[a, z]`/`InverseGammaRegularized[a, c]`,
  `BetaRegularized[z, a, b]`/`InverseBetaRegularized[c, a, b]`,
  `JacobiAmplitude`/`EllipticF`, `JacobiSN`/`CN`/`DN` and their inverses, and
  `ProductLog[z] == c` -> `z == c E^c`, each with `Solve::ifun`; nested
  arguments are solved through (`Erf[2 z + 1] == c` -> `(-1 + InverseErf[c])/2`),
  `Erf[z] == Erf[3]` gives `3`, and over the Reals the solution carries the
  inverse's real range (`Erf[z] == c` -> `-1 < c < 1`, `Erfc`: `0 < c < 2`,
  `ProductLog`: `c >= -1`). A power of a transcendental base is split into its
  roots (`Erf[z]^2 == c` -> `InverseErf[+-Sqrt[c]]`).
- Exponentials of numeric bases are handled first, exactly and by domain, by
  the log-linear stage `solve_explog.c` (see Solve above). Constant bases
  that are symbolic parameters (`a^x == 3`) keep the generic `Exp` peel.
- Additive-shift isolation pre-pass: equations of the form
  `c * head[g(x)] + free_of_var == 0` are reduced to
  `head[g(x)] == new_rhs` before head dispatch.
- Affine layers are flattened first, at any depth (issue #258; the canonical
  form's flattening, `solve_canon_flatten`): every coefficient free of `var`
  is distributed over every sum it multiplies (`c p + c q`), exactly as the
  expanded form spells it, so
  `(1 + Erf[s])/2 == 1/4` and `1/2 + Erf[s]/2 == 1/4` both give
  `s -> -InverseErf[1/2]`, `2 (1 + 3 (4 + Sin[x])) == 7` reaches the `Sin`
  peel, and `(a + b Exp[x]) c == d` gets the expanded form's solution and
  conditions. A layer under an invertible head (`(1 + ArcTan[x])^3 == 8`,
  `Sqrt[1 + Erfc[s]/3] == 2`) is peeled when the inner equation re-enters.
  A sum with `var` in two summands is distributed too (`2 (x + Sin[x]) == 1`
  is `2 x + 2 Sin[x] == 1`, which no peel isolates).
- Multi-branch heads introduce a fresh integer parameter `C[k]` (head
  controlled by the parent `Solve`'s `GeneratedParameters` option) and
  wrap each branch in `ConditionalExpression[..., Element[C[k], Integers]]`.
- Inverse heads (`ArcSin`, `ArcCos`, `ArcTan`) use a vertical-strip
  predicate on `Re[a]`/`Im[a]` matching the reference's principal-branch
  domain.
- Inner equations are solved by hand-off to
  `Solve`SolvePolynomialEquality` -> `Solve`SolveInverseFunctions`
  (depth-capped at 8) -> `Solve`SolveRadicalsEquality`.  The recursion
  bypasses `Solve` itself, so the parent's inexact-rationalisation pre-
  pass runs only once.
- Emits `Solve::ifun` to stderr on first multi-branch peel per call and
  on the `InverseFunction[head][rhs]` fallback.
- Does not parse options; the caller supplies them through the C-level
  entry point `solveinv_solve_inverse_equality`.  When called via the
  qualified builtin, defaults `InverseFunctions -> True` and
  `GeneratedParameters -> C` are used.

```mathematica
In[1]:= Solve`SolveInverseFunctions[Sin[x] == a, x]
Out[1]= {{x -> ConditionalExpression[Pi - ArcSin[a] + 2 Pi C[1],
                                     Element[C[1], Integers]]},
         {x -> ConditionalExpression[ArcSin[a] + 2 Pi C[1],
                                     Element[C[1], Integers]]}}

In[2]:= Solve`SolveInverseFunctions[Log[x^2 + 1] + 1 == 0, x]
Out[2]= {{x -> -I Sqrt[1 - 1/E]}, {x -> I Sqrt[1 - 1/E]}}
```

## Solve`SolveRadicalsEquality

The radicals-equation specialist invoked by `Solve` when the polynomial
specialist declines (because the equation contains `Sqrt[...]`, fractional
powers `x^(p/q)`, or nested radicals).  Reachable directly via its
context-qualified name when the caller has already classified its input.
- `Solve`SolveRadicalsEquality[lhs == rhs, var]`
- `Solve`SolveRadicalsEquality[lhs == rhs, var, dom]`

**Features**:
- `Protected`.
- Algorithm:
  1. Canonicalise the equation: compute `e = Numerator[Together[lhs - rhs]]`.
     This combines rational-radical inputs (e.g.
     `(x + Sqrt[x])/Sqrt[x] + Sqrt[x]/(x + Sqrt[x]) == 4`) into a single
     polynomial-style residual in `var` and the radicals it contains.
  2. Iteratively locate radical atoms `Power[base, p/q]` (q > 1) anywhere in
     the working system (main equation + accumulated side equations).  For
     each distinct base `g_i`, introduce a fresh generator `u_i` so that
     `u_i = g_i^(1/L_i)`, where `L_i` is the LCM of denominators of *all*
     exponents of `g_i` (so `Sqrt[x]` and `x^(1/4)` share a single
     generator `u = x^(1/4)` with `L = 4`).  Replace every `g_i^(p/q)`
     by `u_i^(p*L_i/q)` in every equation, and append the side equation
     `u_i^L_i - g_i == 0`.  Nested radicals are picked up automatically
     -- a fresh atom inside a previously substituted base becomes its
     own generator on the next iteration.
  3. Eliminate `u_1, u_2, ...` from the main equation by chained
     `Resultant_{u_i}(main, side_eq_i, u_i)` in introduction order, so
     each side equation contributes exactly one fresh generator and the
     end-result is a polynomial in `var` alone.
  4. Hand the eliminated polynomial to `Solve`SolvePolynomialEquality`.
  5. Verify every candidate by back-substitution into the *original*
     equation.  The residual is first evaluated numerically with `N[]`
     and rejected when its magnitude exceeds `1e-9`; only when the
     numerical pass cannot decide -- free parameters, a radical residual
     `N[]` cannot read -- does the verifier fall back
     to a symbolic `Simplify` pass to catch structural zeros.  This
     ordering matters for candidates with algebraic coefficients
     (e.g. `Sqrt[2]` in the elimination): `Simplify` on the back-
     substituted residual can run for seconds per candidate, while
     `N[]` evaluates the same residual in microseconds.  Candidates
     whose residual still depends on free parameters are decided for
     **generic** parameter values (`src/zero_test_generic.c`): the
     parameters (free symbols, and calls of undefined heads such as
     `C[1]`) are replaced by 12 fixed pseudo-random Gaussian rationals
     (real rationals for `Reals`) and the residual is zero-tested at each
     point.  A candidate zero at every point is a generic solution; one
     zero at some points only is a solution on a region (`x -> a^2` for
     `Sqrt[x] == a`, valid for `Re a > 0`) and is kept; one zero at none
     is dropped only after 48 further confirmation points (wider
     magnitudes, half of them within a few percent of the real axis, so a
     thin region of validity around real parameters is still found).  A
     regional candidate is first re-chosen on its radicands' branches by
     pulling perfect powers out of each radical (`Sqrt[u^2 d] -> u
     Sqrt[d]`, not an identity), and the rewrite is adopted when it is
     valid wherever the candidate was and at more points; a regional
     candidate equal to a wider one at each point where it is valid is
     redundant and dropped.  Every surviving parametric candidate still
     triggers `Solve::nongen`.  **Isolation of the parameters:** an
     equation `a F(var) + b == 0` with `a`, `b` free of `var` and at
     least two parameters is solved as `F(var) == t` for a fresh `t`,
     then `t -> -b/a`, so the radicals' branches follow the one
     combination the solution depends on (`k p/Sqrt[1 + p^2] == w` gives
     `p -> w/(k Sqrt[1 - w^2/k^2])`, valid for every `k`, where solving
     with `k` and `w` apart gave `+-w/Sqrt[k^2 - w^2]`, each valid on a
     region only).  Isolation applies only when `-b/a` carries none of
     `F`'s own parameters: `t` is then sampled independently of them,
     which is valid only if `t -> -b/a` moves it independently.  With a
     shared parameter (`y == 1/(2 a u) + Sqrt[1 + 4 a b u^2]/(2 a u)`,
     cleared of `u`, has `t = -1/(2 a)`) the equation is solved directly,
     giving `u -> y/(a y^2 - b)` rather than the branch-mixed pair
     `(4 a y +- 4 Sqrt[a^2 y^2])/(8 a (a y^2 - b))`.  **A candidate at
     which the equation is singular is rejected:** when the back-
     substituted residual evaluates to `ComplexInfinity` or
     `Indeterminate`, the candidate is a zero of a cleared denominator,
     not a solution (`Solve[2 == (1 + Sqrt[1 + 3 t^2])/t, t]` is
     `{{t -> 4}}`, with no `t -> 0`; `Solve[(x - 1)/(Sqrt[x] - 1) == 2, x]`
     is `{}`).  The substitution runs under the arithmetic-warning mute,
     so the check prints no `Power::infy`.  **`Root[]` candidates are
     verified the same way, not exempted:** the elimination hands every
     branch of the substituted `u = base^(1/L)` to the polynomial solver,
     but only the branch matching the principal `Sqrt` / `x^(p/q)`
     satisfies the original equation, so `N[Sqrt[Root[..]] + ...]` is
     `~0` for the valid root and `O(1)` for the spurious complex ones.
     This is what makes `Solve[Sqrt[x] + 3 x^(1/3) == 5, x]` return the
     single valid root rather than all three roots of the resultant cubic.
     (When a `Root[]` cannot be numericalised — e.g. a `USE_MPFR=0` build —
     the numeric pass abstains and the candidate is kept.)
- Output shape matches `Solve`SolvePolynomialEquality`: a `List` of
  singleton-rule `List`s, plus the empty `List[]` when no candidate
  survives verification.  The `dom` argument flows through to the
  polynomial specialist (so `Reals` filters the candidate polynomial
  via the same per-degree discriminant tests as the polynomial path).
- The substitution introduces fresh generator symbols whose names follow
  the template `$radu<n>$`.  They are local to the call -- they never
  appear in the returned solution list (the resultant elimination
  removes every generator).
- The verifier accepts `Root[poly, k]` candidates without further
  checks: the polynomial elimination is exact, and `Root[]` objects
  describe the unique algebraic root of an irreducible factor that
  is not amenable to back-substitution.  Reflects the reference's
  policy of keeping `Root[]`-form solutions when they cannot be
  further simplified.
- The substitution-then-elimination strategy is "complete up to
  verification": every actual solution survives if it is closed-form,
  while extraneous roots from cross-multiplication (Together) or
  L-th-root branching are filtered out at the verifier.

```mathematica
In[1]:= Solve[Sqrt[x] + 3 x == 5, x]
Out[1]= {{x -> 1/18 (31 - Sqrt[61])}}

In[2]:= Solve[Sqrt[x] + 3 == 5, x]
Out[2]= {{x -> 4}}

In[3]:= Solve[x - 8 Sqrt[x] + 15 == 0, x]
Out[3]= {{x -> 9}, {x -> 25}}

In[4]:= Solve[Sqrt[x] + 3 x^(1/4) == 5, x]
Out[4]= {{x -> 1/2 (311 - 57 Sqrt[29])}}

In[5]:= Solve[(x + Sqrt[x])/Sqrt[x] + Sqrt[x]/(x + Sqrt[x]) == 4, x]
Out[5]= {{x -> 2 (2 + Sqrt[3])}}

In[6]:= Solve[Sqrt[x + 1] + Sqrt[x - 1] == 3, x]
Out[6]= {{x -> 85/36}}

In[7]:= Solve[Sqrt[x + 5] + Sqrt[x] == -1, x]
Out[7]= {}

In[8]:= Solve[x + Sqrt[x - 1] == 1, x]
Out[8]= {{x -> 1}}

In[9]:= Solve[Sqrt[a x + c] + 3 x == 5, x]
Solve::nongen: There may be values of the parameters for which some or
              all solutions are not valid.
Out[9]= {{x -> 1/18 (30 + a - Sqrt[60 a + a^2 + 36 c])},
         {x -> 1/18 (30 + a + Sqrt[60 a + a^2 + 36 c])}}

In[10]:= Solve[p/Sqrt[1 + p^2] == u, p]
Solve::nongen: There may be values of the parameters for which some or
              all solutions are not valid.
Out[10]= {{p -> u/Sqrt[1 - u^2]}}
```

`-u/Sqrt[1 - u^2]`, the other root of the squared equation, solves
`p/Sqrt[1 + p^2] == u` only on the real rays `|u| > 1` (a measure-zero set
of complex `u`) and is not returned.

## C

`C[i]` is the default form of the `i`-th constant or parameter a result
introduces: `DSolve`'s constants of integration, and the integer parameters of
`Solve` (inverse functions, periodic solutions) and `Reduce` (`Integers` /
`Rationals` solutions). `GeneratedParameters -> h` selects another head.

**Attributes**: `{NHoldAll, Protected}`. `NHoldAll` keeps `N` out of the index,
so `N[C[1] + C[2]]` is `C[1] + C[2]` (not `C[1.0] + C[2.0]`) and a later
`/. C[1] -> v` still finds the constant in a numericalised answer:
`N[Solve[E^y == 2, y]]` gives `ConditionalExpression[0.693147 + (0.0 + 6.28319*I) C[1], Element[C[1], Integers]]`
(issue #177). Unlike the reference, `C` is not `ReadProtected`; no builtin is.

## Cubics

Option for `Solve` that controls whether cubic equations are solved via
explicit radical formulas.
- `Cubics -> False` (default): emit held `Root[]` objects.
- `Cubics -> True`: emit closed-form Cardano radicals.

## Quartics

Option for `Solve` that controls whether quartic equations are solved via
explicit radical formulas.
- `Quartics -> False` (default): emit held `Root[]` objects.
- `Quartics -> True`: emit closed-form radicals via Ferrari's resolvent-cubic
  method (Complexes only; a `Reals` request still yields `Root[]`, since a
  faithful real/non-real split of quartic radicals is not attempted).

## Roots
- `Roots[lhs == rhs, var]` gives the roots of a polynomial equation as a disjunction
  `var == r1 || var == r2 || ...`, each root repeated by its multiplicity:
  `Roots[(x - 1)^2 (x + 2) == 0, x]` is `x == -2 || x == 1 || x == 1`.
- The roots are `Solve`'s (radicals through degree four, `Root` objects beyond, the generic
  quadratic formula for symbolic coefficients). An equation that already evaluated to `True`
  or `False` gives `True` / `False`; a non-polynomial equation draws `Roots::poly` and stays
  unevaluated. Options such as `Cubics -> False` are accepted and ignored. `Protected`.
