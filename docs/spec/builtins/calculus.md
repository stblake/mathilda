# Calculus

Symbolic differentiation is implemented natively in C (`src/calculus/deriv.c`).
Earlier versions of Mathilda bootstrapped `D`, `Dt` and `Derivative`
from a rule file (`src/internal/deriv.m`); that approach was fragile
and slow -- every call walked a linear list of ~60 DownValues, re-ran
pattern matching against each, and recursed through the full rule
engine. The native implementation dispatches on the head symbol in a
single strcmp, uses an allocation-free structural walk for the
`FreeQ[f, x]` test, and builds the derivative tree directly, letting
the ordinary evaluator simplify the arithmetic afterwards. Measured
speedups range from roughly 2x on simple chain-rule calls to ~8x on
mixed-partial and higher-order derivatives; see "Performance Notes"
below.

## D


**Audit wave 6.** A symbolic order keeps the x-free terms: `D[c, {x, n}]` is `c KroneckerDelta[n]`, so `D[x^2 + c, {x, n}] /. n -> 0` is `c + x^2`.

**Decimal coefficients.** A resonant forcing is detected up to rounding: `DSolve[y''[x] + 1.8 y'[x] - 0.88 y[x] == Exp[0.4 x], y[x], x]` carries the `x E^(0.4 x)` particular term (the undetermined-coefficient shift starts at the tolerance-aware multiplicity of the forcing exponent as a characteristic root), and a decimal repeated root (a double root computed as `r +- 1e-8`) is merged into one root with its cluster size as multiplicity. A decimal linear system is solved through its `Rationalize`d exact system (so a defective eigenvalue is a Jordan block, not cancelling noise) and numericised, with constants `C[1], C[2]`; a scalar first-order ODE with decimal coefficients (Riccati/Bernoulli) is solved exactly after `Rationalize` and numericised.

Partial derivative.
- `D[f, x]` -- derivative of `f` with respect to `x` (treating all
  other symbols as constants).
- `D[f, {x, n}]` -- the `n`-th partial derivative; `n` must be a
  non-negative integer.
- `D[f, {x}]` -- the first derivative, the same as `D[f, x]` (v0.6497).
- `D[f, x, y, ...]` -- mixed partial derivative, equivalent to
  `D[D[f, x], y, ...]`.
- A differentiation variable must not be a number or numeric constant:
  `D[x^2, 2]`, `D[Pi^x, Pi]`, `D[x^2, x, 0]` give `D::ivar` and stay
  unevaluated.
- **Sums and products**: `D[Sum[f, {k, a, b}, ...], x]` is
  `Sum[D[f, x], {k, a, b}, ...]` and `D[Product[f, ...], x]` is
  `Product[f, ...] Sum[D[f, x]/f, ...]` when every index is a symbol other than
  `x` and every limit is free of `x`; with an `x`-dependent limit the `D` stays
  unevaluated (the bound index is never leaked into the result).
- `D[f, {x, n}, {y, m}, ...]` -- mixed multiple partial derivative.
- **A RootSum whose polynomial depends on x** (v0.7397): `D[RootSum[P, g], x]` is
  `RootSum[P, D[g, x] - D[g, #] D[P, x]/D[P, #] &]`: the roots move with x
  (`t' = -P_x/P_t`). The bound variable is renamed to a private symbol free in both
  bodies before the body is differentiated, so a body that mentions x only through the
  root is right too. With `y = x^2`, `D[RootSum[#^2 + 1 &, Log[x - # y] &], x]` is
  `(2 + 4 x^2)/(x + x^3)`; it was `2/(x + x^3)`, the moving roots dropped. `Dt` is the
  same with `Dt` in place of `D`.
- **A Root object of x** (v0.7311): `D[Root[p(#, x) &, k], x]` is
  `-p_x/p_t` at `t = Root[p(#, x) &, k]` (implicit differentiation, valid
  wherever the root is simple), so `D[Root[#^3 - # - x &, 1], x]` is
  `1/(-1 + 3 Root[#1^3 - #1 - x &, 1]^2)`. `Dt` holds the root variable constant
  in the partials: `Dt[Root[#^3 - a # - x &, 1]]` is `(Dt[x] + r Dt[a])/(3 r^2 - a)`.
  Before, the chain rule wrote `Derivative[1][Function][p] Derivative[1, 0][Root][...]`.
- **A power with a constant base** is `a^b Log[a] D[b, x]`, never
  `a^(b - 1) (a Log[a] D[b, x])`: the factorisation `a a^(b - 1) = a^b` fails for
  `a = 0`, where `D[0^p, p]` was `Indeterminate` (it is `-(0^p Infinity)`), and
  leaves an unmerged `(-1)^(-1 + x)` for a negative or complex base
  (`D[(-1)^x, x]` is `I (-1)^x Pi`).
- **Products that are not `Times`** (v0.6134). `Dot`, `NonCommutativeMultiply` and `Cross`
  are differentiated by the product rule with the factor order kept, as in the reference:
  `D[a[x] . b[x], x]` is `a[x] . b'[x] + a'[x] . b[x]`, and a factor free of `x`
  contributes no term (`D[a . b[x], x]` is `a . b'[x]`). Other heads take the chain rule
  (`D[h[a[x], b[x]], x]` gives `Derivative[0, 1][h]` and `Derivative[1, 0][h]` terms).
- `D[f, {{x1, ..., xN}}]` -- gradient: the vector
  `{D[f, x1], ..., D[f, xN]}` for scalar `f`. For a list `f`, gives
  the Jacobian (one gradient row per component of `f`).
- `D[f, {{x1, ..., xN}, n}]` -- the `n`-th array derivative, equal to
  applying `D[f, {{x1, ..., xN}}]` `n` times. `n == 2` yields the
  Hessian (for scalar `f`).
- `D[f, {array1}, {array2}, ...]` -- chained array derivatives;
  semantically `First[Outer[D, {f}, array1, array2, ...]]`. Mixes
  freely with scalar specs.
- `D[f, x, NonConstants -> {y, ...}]` -- treat each listed symbol as
  an implicit function of `x`. Differentiating such a symbol produces
  the canonical unevaluated form `D[y, x, NonConstants -> {y, ...}]`
  rather than `0`, so chain-rule terms surface for implicit
  differentiation. The single-symbol shorthand
  `NonConstants -> y` canonicalises to a singleton List, and the
  option may be combined with multiple scalar/array specs (it applies
  to the same `D` call only; nested `D` expressions in the result
  preserve their own NonConstants list).

**Features**:
- `Protected`.
- Recognises the elementary heads `Plus`, `Times`, `Power`, `Sqrt`,
  `Exp`, `Log`, `Log[b, f]`, all six trig heads and their inverses,
  all six hyperbolic heads and their inverses, and threads
  element-wise over `List`.
- **A compound head is an unknown function of its arguments** (v0.6013), as
  in the reference: `D[g[a][x], x]` is `Derivative[1][g[a]][x]`, and
  `D[g[a][x, y], x]` is `Derivative[1, 0][g[a]][x, y]`. A head that depends on
  `x` adds the derivative through the head, applied to the arguments:
  `D[g[x][x], x]` is `Derivative[1][g[x]][x] + Derivative[1][g][x][x]`.
  An inactive integral over a non-list variable follows the Leibniz form
  `e D[v, x] + Inactive[Integrate][D[e, x], v]`, so
  `D[Inactive[Integrate][f[u], Sqrt[x]], x]` is `f[u]/(2 Sqrt[x])`. Any other
  inactive integral, and a held expression (`D[Hold[x], x]`), stays inert.
- For a single-argument unknown head, applies the standard chain
  rule `D[f[g], x] -> Derivative[1][f][g] * D[g, x]`.
- For multi-argument unknown heads, emits the multi-index
  Derivative form, e.g. `D[f[x, y], x] -> Derivative[1, 0][f][x, y]`.
- Recognises existing `Derivative[n1, ..., nm][f][g1, ..., gn]`
  expressions and advances the appropriate partial-index.
- Short-circuits via an allocation-free FreeQ walk so constants and
  sub-trees independent of the differentiation variable are dropped
  without further work. The short-circuit is suppressed for `Equal[...]`
  expressions and for sub-trees that mention a declared `NonConstants`
  symbol, so both implicit derivatives and relational arguments
  retain their structure.
- Distributes over `Equal`: `D[a == b, x]` becomes
  `Equal[D[a, x], D[b, x]]`. The evaluator folds `Equal[0, 0]` to
  `True`, matching Mathematica.
- **Fundamental theorem of calculus**: `D[Integrate[f, x], x] -> f` for
  the indefinite form whose integration variable matches the
  differentiation variable. This lets a differentiated antiderivative
  reduce even when the integral was returned partially unevaluated (see
  `Integrate`'s partial log part).
- **Leibniz rule** for a variable-limit definite integral:
  `D[Integrate[e, {u, a, b}], x] -> (e /. u->b) D[b,x] − (e /. u->a) D[a,x]
  + Integrate[D[e, x], {u, a, b}]` (the bound variable `u` a symbol
  distinct from `x`, or an **indexed dummy** `K[1]`, since v0.6949). So
  `D[Integrate[h[u], {u,0,t}], t] -> h[t]`; this is
  what lets an initial-value fit of a Green's-function convolution
  `Integrate[K(t,s) f(s), {s,0,t}]` resolve at the base point. The same rule
  holds for `Inactive[Integrate]`, whose inner term stays inert. An `x`-free
  integrand contributes no third term. Before v0.6949,
  `D[Integrate[g[K[1]], {K[1], 1, x + y}], x]` fell to the unknown-function
  chain rule and returned a malformed `List`; it is now `g[x + y]`.
- Differentiates `Piecewise` clause-wise:
  `D[Piecewise[{{v1, c1}, ...}, d], x]` becomes
  `Piecewise[{{D[v1, x], c1}, ...}, D[d, x]]` — the value expressions
  (and the default) are differentiated while the conditions ride
  through unchanged. Because `Piecewise` is `HoldAll`, each value
  derivative is reduced before being placed back. This makes higher
  derivatives of `UnitStep` stable: `UnitStep'[x]` is
  `Piecewise[{{Indeterminate, x == 0}}, 0]`, and every further
  derivative reproduces the same Piecewise (with
  `D[Indeterminate, x] = Indeterminate`) instead of degrading into a
  `Derivative[1, 0][Piecewise][...]` chain-rule form.
- **Integer-rounding functions** — `Floor`, `Ceiling`, `Round`,
  `IntegerPart`, `FractionalPart` are piecewise-constant, so their
  derivative is a `Piecewise` that is zero (one for `FractionalPart`) off
  the jump set and `Indeterminate` on it, multiplied by `D[g, x]` (the
  chain rule):
  - `D[Floor[x], x]   -> Piecewise[{{0, x > Floor[x]}}, Indeterminate]`
  - `D[Ceiling[x], x] -> Piecewise[{{0, x < Ceiling[x]}}, Indeterminate]`
  - `D[Round[x], x]   -> Piecewise[{{0, NotElement[-1/2 + Re[x], Integers] && NotElement[-1/2 + Im[x], Integers]}}, Indeterminate]`
  - `D[IntegerPart[x], x] -> Piecewise[{{0, (Re[x]==0 || NotElement[Re[x], Integers]) && (Im[x]==0 || NotElement[Im[x], Integers])}}, Indeterminate]`
  - `D[FractionalPart[x], x] -> Piecewise[{{1, (Re[x]==0 || NotElement[Re[x], Integers]) && (Im[x]==0 || NotElement[Im[x], Integers])}}, Indeterminate]`

  matching Mathematica. So `D[Floor[3 x], x]` is
  `3 Piecewise[{{0, 3 x > Floor[3 x]}}, Indeterminate]`.

**Examples**:
```mathematica
In[1]:= D[x^3, x]
Out[1]= 3 x^2

In[2]:= D[Sin[x^2], x]
Out[2]= 2 x Cos[x^2]

In[3]:= D[Sin[a x], {x, 3}]
Out[3]= -a^3 Cos[a x]

In[4]:= D[f[g[x]], x]
Out[4]= Derivative[1][f][g[x]] Derivative[1][g][x]

In[5]:= D[f[x, y], x]
Out[5]= Derivative[1, 0][f][x, y]

In[6]:= D[Derivative[2][f][x], x]
Out[6]= Derivative[3][f][x]

In[7]:= D[{x, x^2, Sin[x]}, x]
Out[7]= {1, 2 x, Cos[x]}

In[8]:= D[Log[b, x], x]
Out[8]= 1 / (x Log[b])

In[9]:= D[x^2 + 5 y^3, {{x, y}}]            (* gradient *)
Out[9]= {2 x, 15 y^2}

In[10]:= D[x^2 + 5 y^3, {{x, y}, 2}]        (* Hessian *)
Out[10]= {{2, 0}, {0, 30 y}}

In[11]:= D[{x^2 + y, x y}, {{x, y}}]        (* Jacobian *)
Out[11]= {{2 x, 1}, {y, x}}

In[12]:= D[x^2 + y^2 == 1, x]               (* Equal distribution *)
Out[12]= 2 x == 0

In[13]:= D[x^2 + y^2 == 1, x, NonConstants -> y]   (* implicit diff *)
Out[13]= 2 x + 2 y D[y, x, NonConstants -> {y}] == 0
```

**Wave 5 (2026-11).** `D[f]` (no variables) is `f`. A positive bigint order differentiates until the tree vanishes (`D[x^2, {x, 10^30}]` is 0); a function that never vanishes stays `D[f, {x, n}]`. `D::dvar` routes through the message funnel.

**High integer orders (review 2, H4).** `D[f, {x, n}]` no longer steps `n` times when
the answer is reached sooner: an iterate that is 0 ends it (`D[x, {x, 10^10}]` is
`0`), an iterate equal to one at most 8 steps back ends it by its period
(`D[x^3 + Sin[x], {x, 10^10}]` is `Sin[x]`), an iterate `c Derivative[k][g][x]` takes
all remaining orders at once (`D[f[x], {x, 10^10}]` is `Derivative[10^10][f][x]`),
and a sum distributes first. Anything else still steps once per order through the
evaluator, so `TimeConstrained` stops it. A `Derivative` order at `2^63 - 1` advances
to a big integer instead of wrapping negative.

### Inverse functions, If and Which (unreleased: c-c1)

- The inverse trigonometric and hyperbolic rules follow the principal branches:
  `D[ArcCosh[x], x] = 1/(Sqrt[x - 1] Sqrt[x + 1])` (not `1/Sqrt[x^2 - 1]`, which has the
  wrong sign for `x < -1`), `D[ArcSech[x], x] = -1/(x^2 Sqrt[1/x - 1] Sqrt[1/x + 1])`.
- `D` threads into the branch values of `If` and `Which`, the conditions unchanged:
  `D[If[x > 0, x^2, x^3], x]` is `If[x > 0, 2 x, 3 x^2]`.

## Dt

**Audit wave 4.** A number or string as the variable is `Dt::ivar` and stays unevaluated (`Dt[x, 1]` recursed to the recursion limit). `Dt[s, f[x]]` (a compound variable) and `Dt[s, {x, n}]` are irreducible forms; in a total derivative `Dt[s, x]` differentiates to `Dt[s, {x, 2}]` (`Dt[x y, {x, 2}]` is `2 Dt[y, x] + x Dt[y, {x, 2}]`).


Total derivative.
- `Dt[f]` -- total derivative of `f`. Numeric literals and the
  distinguished constants (`Pi`, `E`, `I`, `Infinity`,
  `ComplexInfinity`, `EulerGamma`, `Catalan`, `GoldenRatio`,
  `Degree`) vanish, as does a symbol with the `Constant` attribute
  (`SetAttributes[R, Constant]; Dt[R x]` is `R Dt[x]`). Unknown symbols `y`
  appear as `Dt[y]` factors, modelling implicit functional dependence.
- `Dt[f, x]`, `Dt[f, {x, n}]`, `Dt[f, x, y, ...]` -- *total* derivative
  with respect to each variable. Unlike `D`, every symbol other than the
  differentiation variable and the distinguished constants is an implicit
  function of that variable, so it contributes a `Dt[s, x]` term rather
  than vanishing. `Dt[x, x]` is `1`; a bare `Dt[s, x]` is its own normal
  form and stays unevaluated.
- `Options[Dt]` is `{Constants -> {}}`, as in the reference (it listed `D`'s
  `NonConstants`, which `Dt` reads as one more variable).
- `Dt[f, ..., Constants -> {c1, ...}]` -- the `ci` are constants for this
  derivative: `Dt[a x^2, x, Constants -> {a}]` is `2 a x`.

**Features**:
- `Protected`.
- Shares the elementary-function derivative table with `D`; the
  only dispatch difference is the base-case handling of symbols
  (free symbols become `Dt[s, x]` factors instead of `0`).

**Examples**:
```mathematica
In[1]:= Dt[y^2 + Sin[x]]
Out[1]= 2 y Dt[y] + Cos[x] Dt[x]

In[2]:= Dt[Pi + 3 + x y]
Out[2]= x Dt[y] + y Dt[x]

In[3]:= Dt[x^n, x]
Out[3]= x^(-1 + n) (n + x Log[x] Dt[n, x])

In[4]:= Dt[a x + b, x]
Out[4]= a + x Dt[a, x] + Dt[b, x]

In[5]:= Dt[x^2, {x, 2}]
Out[5]= 2
```

## Derivative

**Audit wave 4.** `Derivative[0, ..., 0][f]` is f, and `Derivative[n..][Derivative[k..][f]]` merges to `Derivative[n + k..][f]`.


Higher-order derivative operator; represents the symbolic object
`Derivative[n1, ..., nk][f]` (the mixed `(n1, ..., nk)`-th partial
of a `k`-argument function `f`).

**Derivatives of built-in function symbols**: `Derivative[n1, ..., nk][f]` with
`f` a built-in `NumericFunction` (and no DownValues) evaluates to the closed
form of `D[f[#1, ..., #k], {#1, n1}, ..., {#k, nk}]` as a pure function,
eta-reduced to a bare symbol when the body is `g[#1, ..., #k]` or `f` itself:
`Derivative[10][Exp]` is `Exp`, `Derivative[1][Sin]` is `Cos`,
`Derivative[2][Sin]` is `-Sin[#1] &`, `Derivative[1][Log]` is `1/#1 &`,
`Derivative[0, 1][BesselJ]` is `(BesselJ[-1 + #1, #2] - BesselJ[1 + #1, #2])/2 &`.
Without a closed form (`Derivative[1, 0][BesselJ]`), and for a symbol that is
not a built-in (`Derivative[1][f]`), the operator stays inert. So
`GaussianQuadratureError[5, Exp, 0, 1]` is `Exp/2534876467200`.

**Applied derivatives of built-in functions**: `Derivative[n1, ..., nk][f][a1, ..., ak]`
with `f` a built-in `NumericFunction` evaluates to what `D` gives for
`f[t1, ..., tk]` at `ti = ai`, when that is a closed form:
`Derivative[1][Sin][x]` is `Cos[x]`, `Derivative[0, 1][BesselJ][n, z]` is
`(BesselJ[n - 1, z] - BesselJ[n + 1, z])/2`, `Derivative[1][Gamma][0.5]` is a
number. A derivative with no closed form (`Derivative[1, 0][BesselJ][n, z]`)
and any derivative of a user symbol stay inert. The order derivative
`Derivative[1, 0]` of `BesselJ` / `BesselI` (any order) and `BesselY` /
`BesselK` (non-integer order) has a numeric value at inexact arguments, from
arb's power series in the order (`flint_num_bessel_order_deriv`).

**Features**:
- Attributes `{NHoldAll}` (not `Protected`: rules such as `Derivative[1][f] = g` may be attached).
- An applied derivative of a built-in numeric function up to total order 64 evaluates to its closed form (`Derivative[17][Sin][x]` is `Cos[x]`).
- Acts primarily as a tag carried through the differentiation
  pipeline: `D` and `Dt` produce `Derivative[...]` heads for
  unknown functions and advance their indices when differentiating
  an expression that already contains one.
- **Operator-form reduction**: `Derivative[n1, ..., nm][f]` is reduced
  at evaluation time when `f` has DownValues that match. The evaluator
  synthesises `Function[{t1, ..., tm}, f[t1, ..., tm]]` (with the
  DownValue rule expanded into the body) and differentiates that pure
  function via the existing pure-function pipeline. This makes
  `f'[x]` (i.e. `Derivative[1][f][x]`) compute the derivative of a
  user-defined `f`. `f` may be an indexed name defined by
  `g[1][x_] := x^3` or `Subscript[f, 1][x_] := x^2` (issue #359):
  `g[1]'[2]` is `12`, `Derivative[1][g[1]]` is `3 #1^2 &`.
  When `f` has no matching definition the form is
  left unevaluated, matching Mathematica.

**Examples**:
```mathematica
In[1]:= Derivative[2][f][x]
Out[1]= Derivative[2][f][x]

In[2]:= D[%, x]
Out[2]= Derivative[3][f][x]

In[3]:= D[f[x, y], y]
Out[3]= Derivative[0, 1][f][x, y]

In[4]:= f[x_] := x^5 + 6 x^3
In[5]:= f'[x]
Out[5]= 18 x^2 + 5 x^4

In[6]:= f'[5]
Out[6]= 3575

In[7]:= g[x_, y_] := x^2 y^3
In[8]:= Derivative[1, 1][g][a, b]
Out[8]= 6 a b^2
```

## Grad, Div, Curl, Laplacian

Vector-analysis differential operators (`src/vectoranal.c`). Each is
`Protected` and is assembled entirely from the derivative engine `D`
(nothing here re-implements differentiation), so it inherits every
elementary, special-function, and chain rule that `D` knows. Two
argument forms exist: a **Cartesian** 2-argument form, fully general in
the rank of the field, and a 3-argument **chart** form for the
orthogonal coordinate charts `"Cartesian"`, `"Polar"` (2-D),
`"Cylindrical"` (3-D) and `"Spherical"` (3-D), computed in the
orthonormal (physical) basis via the chart's scale factors (Lamé
coefficients). Field ranks that would need Christoffel symbols in a
curvilinear chart (tensor fields, the vector Laplacian, the gradient of
a vector field) and unrecognized charts are left unevaluated.

### Grad

Gradient / raised covariant derivative.
- `Grad[f, {x1, ..., xn}]` -- gradient `{D[f, x1], ..., D[f, xn]}` of a
  scalar `f`; exactly `D[f, {{x1, ..., xn}}]`. For an array `f` a new
  innermost tensor slot is appended, so a vector field yields its
  Jacobian and a rank-`k` array yields a rank-`(k+1)` array.
- `Grad[f, {x1, ..., xn}, chart]` -- gradient of a scalar in the
  orthonormal basis of `chart`: component `i` is `(1/h_i) D[f, x_i]`.

### Div

Divergence / contracted covariant derivative.
- `Div[{f1, ..., fn}, {x1, ..., xn}]` -- the divergence
  `D[f1, x1] + ... + D[fn, xn]`. For a rank-`k` array `f` the innermost
  slot (length `n`) is contracted against the variables, giving a
  rank-`(k-1)` result.
- `Div[f, {x1, ..., xn}, chart]` -- divergence of a vector field in the
  orthonormal basis: `(1/J) Sum_i D[(J/h_i) f_i, x_i]`, `J = Prod h_i`.

### Curl

**Audit wave 4.** The curl of a scalar field is the rank n - 1 tensor `eps[i1, ..., j] D[f, x_j]`: `Curl[f, {x, y}]` is `{D[f, y], -D[f, x]}`.


Curl / rotational.
- `Curl[{f1, f2}, {x1, x2}]` -- the scalar `D[f2, x1] - D[f1, x2]`.
- `Curl[{f1, f2, f3}, {x1, x2, x3}]` -- the vector curl
  `{D[f3,x2]-D[f2,x3], D[f1,x3]-D[f3,x1], D[f2,x1]-D[f1,x2]}`.
- `Curl[f, {x1, ..., xn}]` -- for an `n*n*...*n` array `f` of depth `k`,
  the generalized Levi-Civita curl of depth `n-k-1`.
- `Curl[f, {x1, ..., xn}, chart]` -- curl of a vector field (2-D scalar
  or 3-D vector) in the orthonormal basis of `chart`.

### Laplacian

Laplacian / Laplace-Beltrami operator.
- `Laplacian[f, {x1, ..., xn}]` -- `D[f, {x1, 2}] + ... + D[f, {xn, 2}]`;
  for an array `f` the scalar Laplacian is applied element-wise, so the
  result has the same dimensions as `f`.
- `Laplacian[f, {x1, ..., xn}, chart]` -- Laplacian of a scalar in the
  orthonormal basis: `(1/J) Sum_i D[(J/h_i^2) D[f, x_i], x_i]`.

```mathematica
In[1]:= Grad[Sin[x^2 + y^2], {x, y}]
Out[1]= {2 x Cos[x^2 + y^2], 2 y Cos[x^2 + y^2]}

In[2]:= Grad[{x y, y z, z x}, {x, y, z}]
Out[2]= {{y, x, 0}, {0, z, y}, {z, 0, x}}

In[3]:= Div[{x^2, y^2, z^2}, {x, y, z}]
Out[3]= 2 x + 2 y + 2 z

In[4]:= Curl[{y, -x}, {x, y}]
Out[4]= -2

In[5]:= Laplacian[x^2 + y^2 + z^2, {x, y, z}]
Out[5]= 6

In[6]:= Div[{r Sin[t], -r Cos[t]}, {r, t}, "Polar"]
Out[6]= 3 Sin[t]

In[7]:= -Grad[k q/r, {r, t, p}, "Spherical"]
Out[7]= {(k q)/r^2, 0, 0}

In[8]:= Laplacian[Sin[r^2], {r, t}, "Polar"] // Simplify
Out[8]= 4 Cos[r^2] - 4 r^2 Sin[r^2]
```

**Wave 5 (2026-11).** A `{chart, "Euclidean"}` specification names its chart, and the `"Cartesian"` chart is the two-argument form (vector fields included). A coordinate that is a list (`{{x, y, z}}`) is `::ivar`.

## Limit

**Known deficiency (recorded 2026-12-30, defint campaign F7): a one-sided limit
on a branch cut with a parametric argument.** `Limit[Log[a + I x], x -> 0,
Direction -> "FromAbove", Assumptions -> a < 0]` is `Log[a]`, and so is the limit
from below; the limits are `Log[-a] + I Pi` and `Log[-a] - I Pi`. The branch-cut
layer (`layer_branch_cut_side`) reads the side only when the argument's value at
the point is numeric (`Limit[Log[-1/2 + I x], x -> 0, Direction -> "FromAbove"]`
is `I Pi - Log[2]`). Newton-Leibniz relies on these limits at a cut, so it now
declines when the real part at a cut point is parametric and not provably
positive (`Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> a < 0]` stays
unevaluated instead of losing the jump `2 I Pi`). Reproducer and fix direction:
`tasks/limit_param_cut/`.

**Gruntz: imaginary branch constants (2026-12-29).** The mrv engine works
with real exp-log functions. An `I Pi` from a Log of a negative quantity, or
the `I Pi/2` of ArcTanh past ±1, made its series step abstain, and the
leading-order fallback then missed cancelling logarithms. So
`Limit[2 ArcTanh[1 - 2 z] - Log[1 - z], z -> 1, Direction -> "FromAbove",
Method -> "Gruntz"]` was `-Infinity`; the limit is 0. Before the engine runs:

- ArcTanh and ArcCoth of an argument that tends to ±1 are written as
  logarithms: `ArcTanh[u] = (Log[1 + u] - Log[1 - u])/2` and
  `ArcCoth[u] = ArcTanh[1/u]`. These identities hold on every branch Mathilda
  evaluates.
- A `Log[g]` whose argument the sign oracle finds eventually negative becomes
  `Log[-g] + I Pi`.
- An expression that is linear in its imaginary constants is split as
  `A + I B`. The limits of `A` and `B` are taken separately. A finite
  imaginary part next to an infinite real part is dropped, and an infinite
  imaginary part is an abstention.

`Limit[Log[1 - x - x^2] - 2 Log[x], x -> Infinity, Method -> "Gruntz"]` is
`I Pi`, and `Log[2 - 2 z] - Log[2 z] - Log[1 - z]` at `z -> 1` from above is
0. That one used to stay unevaluated.

**Cancelled leading coefficients (issue #289).** The leading-term reader
treats a coefficient as zero when the tester proves it, including:
- a coefficient carrying the problem's parameters (`C[k]`, symbols), when it is
  a polynomial in them whose numeric coefficients all vanish;
- on a one-sided approach, a coefficient that depends on `x` only through a
  phase that is constant on that side, simplified under the side assumption.

`Gamma[-1/5]` beside `-5 Gamma[4/5]` no longer makes a pole out of a finite
limit.

**One-sided limits expand on their side (issue #272).** At a finite point, a
`Direction -> "FromBelow"` / `"FromAbove"` limit gives its series probe the side
assumption from the first expansion. The sign of `x - x0` then resolves the
branch phase of every fractional power of a vanishing base as it is built. The
side-blind expansion carried those phases symbolically, canonicalised each one
at length, and re-expanded with the side anyway. A Newton-Leibniz endpoint of
`(12 - x^2)^(3/2)` at `2 Sqrt[3]` went from 1.7 s to 0.07 s.

**Partial sums and products (issue #279).** The limit of the partial sums of a series is the
series. When the limit variable enters a `Sum` or `Product` only through its bounds, and the
upper bound goes to `Infinity` (or the lower bound to `-Infinity`), the limit is the infinite
sum or product. Sum and Product decide convergence themselves, so a divergent series stays
unevaluated. A partial sum with a finite value inside a `Plus` or `Times` is replaced by that
value, and the limit of the rest is taken. A partial sum whose limit is infinite is left in
place, so `k (s_k - S)` is not taken apart. The asymptotics also cover incomplete
`Gamma[s, z]` of large order, `Gamma[s] - z^s E^(-z)/s`, and `pFq` whose lower parameters go to
`Infinity`, which tends to 1:

```
In[1]:= Limit[Sum[1/n!, {n, 0, k}], k -> Infinity]
Out[1]= E
In[2]:= Limit[Sum[1/(n^2 + 1), {n, -k, k}], k -> Infinity]
Out[2]= Pi Coth[Pi]
In[3]:= Limit[Product[1 - 1/(n + 1)^2, {n, 1, k}], k -> Infinity]
Out[3]= 1/2
In[4]:= Limit[k (Sum[1/n^2, {n, 1, k}] - Pi^2/6), k -> Infinity]
Out[4]= -1
```

**Exact constants (unreleased, review R3 D02/D04).** A sign or a zero that decides a limit is
proved, never read off a machine value: the side of a branch cut (`cut_numeric_sign`) and a
denominator that vanishes at an algebraic point only as an unsimplified expression (a
polynomial at its own `Root`, `has_hidden_zero_denominator_at`, which keeps substitution from
running) are decided by ball arithmetic and, for an algebraic zero, its minimal polynomial.

**Audit wave 4.** One-sided limits of `Sign`, `UnitStep` and `HeavisideTheta` at a jump are the head at the sign of the argument on that side (`Limit[UnitStep[x], x -> 0, Direction -> "FromBelow"]` is 0).


`Limit[f, x -> a]` finds the limiting value of `f` as `x` approaches `a`.
`Limit[f, {x1 -> a1, ...}]` is the iterated (rightmost-first) limit and
`Limit[f, {x1, ...} -> {a1, ...}]` the joint multivariate limit.

**Features**:
- `Protected` (matches Mathematica; `Limit` does *not*
  hold its arguments, so `Limit[%, x -> Infinity]` sees the evaluated `f`).
- Options: `Direction -> Automatic`, `Assumptions -> Automatic`,
  `Method -> Automatic`.
- **Direction** selects the approach: `Reals`/`"TwoSided"` (default),
  `"FromAbove"` (or `-1`), `"FromBelow"` (or `+1`), or `Complexes`.
- **Complex directions** (v0.7553). `Direction -> d` for any nonzero number
  `d` approaches along the ray `x = a - d t`, `t -> 0+` (a real `d` is the
  one-sided limit of its sign). `Limit[Log[x], x -> -1, Direction -> -I]` is
  `I Pi`, `Limit[Exp[-1/x^2], x -> 0, Direction -> I]` is `Infinity`,
  `Limit[Log[x], x -> -1, Direction -> 1 - I]` is `I Pi`. `Direction ->
  Complexes` (also the string) asks for the limit over a whole punctured
  neighbourhood: eight rays are taken, rays that disagree give
  `Indeterminate` (`Exp[-1/x^2]` at 0), and rays that agree give the common
  value only when the expression is certified uniform in the angle — built
  from rational operations, powers and `Log` whose argument does not tend to
  the branch cut, and meromorphic heads (`Exp`, trig, hyperbolic) of an
  argument with a finite limit. Otherwise `Limit` stays unevaluated. An
  infinite common value is `ComplexInfinity`. The point `ComplexInfinity`
  is `x = 1/w`, `w -> 0` over `Complexes`:
  `Limit[(x^2 + 1)/(2 x^2 + 3), x -> ComplexInfinity]` is `1/2`.
- **Real approach: the variable is real** (v0.7554). At a real point or
  `+-Infinity` with a real direction, `Re[x]`, `Im[x]`, `Conjugate[x]` of a
  real-valued `g` become `g`, `0`, `g`, and `Abs` splits over products and
  real-exponent powers (`|c^h| = |c|^h`). `Limit[Re[x]/x, x -> Infinity]` is 1,
  `Limit[Abs[x^n/n]^(1/n), n -> Infinity]` is `Abs[x]`,
  `Limit[Abs[2^n/n]^(1/n), n -> Infinity]` is 2. `DiracDelta[g]` is 0 off the
  point. A Series prefactor that still mentions `x` (a non-analytic head) is
  never multiplied into a 0 or `ComplexInfinity` read off the series.
- **Winding powers are not differentiated through** (v0.7554). A `Log` or
  non-integer power of an argument holding `c^h` (a constant `c` not known to be
  `>= 0`, an `h` depending on `x`) is refused unless the argument settles off
  the cut: `Log[x^n]/n` crosses the cut infinitely often, so L'Hospital's `Log[x]`
  and the power-tower collapse `(x^n)^(1/n) = x` were wrong (the truth is
  `Abs[x]`); both stay unevaluated. `Sqrt[4 + (-1/2)^n]` still gives 2.
- **Validity checks** (v0.7554). L'Hospital rejects a derivative ratio that
  holds an oscillation envelope (`Cos[Infinity]`); its `g`-only form (|g| -> oo,
  `g` a real exp-log function, so eventually monotone) is used when the
  numerator's value cannot be classified. The squeeze bound of a negative power
  is the exact magnitude, not an upper bound raised to a negative power. Gruntz
  accepts `Sin`/`Cos`/`Tan`/`Cot`/`Sec`/`Csc` only of an argument with a finite
  limit, and fails on `Gamma` at `-Infinity` (it used to be read through the
  `Erfc` reflection). `Exp[-x] Sec[x]`, `1/(x Sin[x] + 1/x)`, `x/(x + Sin[x])`
  at `Infinity` stay unevaluated rather than 0 or an `Interval`.
- **Two-variable limits at the origin** (v0.7554). The polar value is
  certified for a rational `N/D` when the lowest homogeneous part `D_m` has no
  real zero direction (then 0, or the constant `N_m/D_m`); otherwise the curves
  `y = l x + c x^k` and `x = c y^k` tangent to a zero direction are tried, and a
  different value gives `Indeterminate` (`x^2 y/(x^4 + y^2)` is 1/2 on
  `y = x^2`). Agreement without a certificate leaves the limit unevaluated.
- **Inverse functions on their cut** (v0.7554). `ArcTan`, `ArcTanh`, `ArcSin`,
  `ArcCos`, `ArcSinh` whose argument sits on the cut (or a branch point) at the
  point are rewritten to their principal `Log` form, so the side of the
  approach decides: `Limit[ArcTan[2 I + x], x -> 0, Direction -> "FromBelow"]`
  is `-Pi/2 + I Log[3]/2`; `Limit[ArcTan[x], x -> I]` is `I Infinity`.
- **A numeric constant factor is taken out first.** For a finite nonzero
  number `c`, `Limit[c g, x -> a]` is `c Limit[g, x -> a]`, and the cascade
  runs once, on `g` alone. So a single-head layer sees the bare call:
  `Limit[-ArcTan[z^2/Sqrt[z^3 + 1]]/(90 Sqrt[6]), z -> Infinity]` folds through
  `ArcTan[Infinity]` in milliseconds. It had cost 7 s in the Series layers, as
  a Newton-Leibniz boundary value of an elliptic antiderivative. A proven
  nonexistence keeps its form (`Limit[3 Sin[z], z -> Infinity]` is
  `Indeterminate`). A symbolic factor may vanish, so it is still left to the
  late linearity layer, and a pinned `Method` is not affected.
- **Branch phases at a finite point** (v0.6162). When the Series layer's
  expansion has coefficients that still depend on `x` — typically the branch
  phase of a fractional power or Log of a vanishing base (`Sqrt[x^2]` expands
  as `(Sqrt[x^2]/x) x`) — a one-sided limit re-expands with the side as an
  assumption (`x > a` / `x < a`), which reduces the phase to a constant, and a
  two-sided limit takes both sides and returns `Indeterminate` when they
  differ: `Limit[Sqrt[x^2]/x, x -> 0, Direction -> 1]` = `-1`,
  `Direction -> -1` = `1`, two-sided `Indeterminate`;
  `Limit[Sqrt[1 - Cos[x]]/x, x -> 0, Direction -> 1]` = `-1/Sqrt[2]`.
- **Constant 0 or infinity to a variable power** (#151). `c^e(x)` with `c` a
  constant 0 or infinity is locally constant: 0 / `ComplexInfinity` for
  `Re e > 0` / `< 0` (`Infinity^e`: `Infinity` for real `e > 0`, 0 for
  `Re e < 0`), undefined on `Re e = 0`. Likewise an infinite constant times
  `g(x)` is the infinity in direction `Sign[g]`, and `b(x)^(+-Infinity)` is 0,
  `Infinity` or `ComplexInfinity` according to `|b|` against 1. A pre-pass
  that runs before the cascade, whatever the `Method`, decides the side sign
  and swaps the node for its value on that side. A two-sided limit takes both
  sides. `Limit[0^t, t -> 0]` is `Indeterminate`, `Direction -> -1` gives 0,
  `Direction -> 1` gives `ComplexInfinity`. `Limit[0^(t^2), t -> 0]` is 0,
  `Limit[0^(I t), t -> 0]` is `Indeterminate`, and
  `Limit[Exp[t Log[0]], t -> 0, Direction -> -1]` is 0. An undecidable sign
  leaves `Limit` unevaluated. A symbolic exponent limit gives the generic
  `c^e0` (`Limit[0^(x + y), x -> 0]` is `0^y`). `Direction -> I` and
  `Complexes` are taken along rays: `Limit[0^(t^2), t -> 0, Direction ->
  Complexes]` is `Indeterminate`.
- **Negative and complex constant bases at infinity.** If the log of `f`
  tends to an infinity in direction `d` off the real axis, `f` tends to
  `ComplexInfinity` when `Re d > 0` and to 0 when `Re d < 0`. For a purely
  imaginary `d`, the limit of `Re[Log[f]]` decides: `+-Infinity` gives
  `ComplexInfinity` / 0, and a finite value gives `Indeterminate`, since the
  phase winds without bound. `Limit[(-2)^t, t -> Infinity]` is
  `ComplexInfinity`, `Limit[(-1)^t, t -> Infinity]` is `Indeterminate`, and
  `Limit[x (-1)^x, x -> Infinity]` is `ComplexInfinity`.
- **Exponential polynomials with constant bases** (v0.7484, issue #291;
  `src/calculus/limit_expoly.c`). This covers any rational function of atoms
  `b^(k G(x))`. The bases `b` are free of `x` and may be numbers or
  parameters of any sign or phase. All atoms share one real scale
  `G -> +-Infinity`, and the coefficients can be any expressions in `x`. The
  limit is decided from moduli alone. A monomial `prod A_j^e_j` has modulus
  `B^G` with `B = prod |b_j|^(k_j e_j)`, and its phase has modulus 1. So
  comparing two terms needs only `beta = B/B*` against 1, which `Refine`
  decides from the assumptions (`Abs[r] < 1` from `-1 < r < 1`), and the
  growth `l = lim Log|c|/G` of the coefficient ratio: the term vanishes when
  `l = -Infinity`, or when `E^l beta < 1`. Limit picks the dominant monomial
  of the denominator. If every other numerator term is negligible against
  it, the answer is the limit of the ratio of the two coefficients of that
  monomial. If instead one numerator monomial dominates and outgrows the
  denominator, the answer is `ComplexInfinity`, or a signed infinity when
  every base involved is positive. Three further rules handle atoms inside
  other functions:
  - When `f` depends on `x` only through one atom `t`, and `t -> 0`, the
    answer is the complex limit at `t = 0`, read from the Laurent series. A
    gate requires every head to be analytic at `t = 0` and keeps every `Log`
    and fractional power off its branch cut.
  - A subterm that vanishes at `t = 0` is written as `c t^k Phi` with
    `Phi -> 1`.
  - `Log[E] = Log[m*] + Log[E/m*]`, where the dominant monomial `m*` of `E`
    has positive bases.

  `Limit[(1 - r^n)/(1 - r), n -> Infinity, Assumptions -> -1 < r < 1]` is
  `1/(1 - r)`, under `Abs[r] < 1` too. More examples:
  - `Limit[1/(1 + (-1/2)^n), n -> Infinity]` is `1`. It was `Infinity`.
  - `Limit[((-2)^n + 1)/((-2)^n + 3), n -> Infinity]` is `1`.
  - `Limit[n p (1 - p)^(n - 1), n -> Infinity, Assumptions -> 0 < p < 2]` is
    `0`.
  - `Limit[(r^n - 1)/(r^n + 1), n -> Infinity, Assumptions -> r < -1]` is
    `1`.
  - `Limit[Log[1 + (-1/2)^n]/(-1/2)^n, n -> Infinity]` is `1`.
  - `Limit[(1 + (-1/2)^n)^n, n -> Infinity]` is `1`.
  - `Limit[(a^n + b^n)^(1/n), n -> Infinity, Assumptions -> a > b > 0]` is
    `a`.

  Some inputs stay unevaluated. Without an assumption, or under
  `-1 <= r < 1`, a symbolic base cannot be classified. Two scales together
  (`2^n` and `2^(n^2)`) are also left alone. An oscillation that does not
  wash out (`(2^n + (-2)^n)/2^n`) is left to the oscillatory layer, which
  returns `Indeterminate`. A parameter that the assumptions allow to be zero
  is treated as nonzero: the answer holds for generic parameter values, as
  elsewhere in `Limit`.
- **Method** restricts the internal strategy cascade to a single named
  group. `Automatic` runs the full cascade in order; a named method runs
  only that group and leaves `Limit` unevaluated if it does not apply
  (an unrecognised name emits `Limit::method` and is likewise left
  unevaluated). The restriction applies only to the outermost call —
  recursive sub-limits always use the full cascade. Methods:
  - `"Substitution"` — continuity / direct substitution, `Abs` kink
    resolution, atom-substitution and one-sided probes.
  - `"RationalFunction"` — leading-degree comparison for `P(x)/Q(x)`.
  - `"Series"` — Taylor / Laurent / Puiseux leading-term expansion.
  - `"LHospital"` — L'Hospital's rule with growth guardrails.
  - `"Asymptotic"` — dominant-term / `Log` / exponential reductions at
    infinity (a summand dominates only when its EXACT growth exponent beats
    every other summand's upper bound: `(1 - x)/x^2` is bounded by `x^1` but
    grows like `x^-1`, so it does not dominate `1` in `Log[1 + (1 - x)/x^2]`,
    whose split had wrapped by `2 Pi I` -- `Limit[3/32 (Log[1 + x + x^2] -
    Log[1 - x + x^2]), x -> Infinity]` is `0`, not `-15/16 I Pi`), including `f^g` via `Exp[g Log f]`, and the compose-at-infinity
    rule: for `f[g(x)]` whose inner argument diverges to `±Infinity`, apply the
    builtin's own value at Infinity (`Erf[Infinity] = 1`, `Tanh[Infinity] = 1`,
    `ArcTan[Infinity] = Pi/2`, `Gamma[Infinity] = Infinity`, …). Functions that
    do not self-evaluate there (oscillatory `Sin`, `Cos`) fall through and yield
    `Indeterminate`. Also splits a `Plus` at `±Infinity` whose term-wise sum
    fails because several summands each diverge: the finitely-converging terms
    are peeled off and the leftover group is re-limited together so its mutual
    divergences cancel — closing the real log-part of a rational antiderivative
    (`- b Log[1 - c x + x^2] + b Log[1 + c x + x^2] -> 0`), which is what lets
    `Integrate[1/(1 + x^4), {x, -Infinity, Infinity}]` close on the FTC path.
  - `"Bounded"` — squeeze envelope and bounded-oscillation `Interval`. Also
    covers a bounded base raised to a divergent positive power (`exp -> +Infinity`):
    with `B >= |base|` the pointwise magnitude bound, the limit is `0` when
    `Limit[B]` lies in `[0, 1)` (e.g. `(Sin[1/x]/2)^(1/x^2) -> 0` and the
    shrinking-bound `(x Sin[1/x]/2)^(1/x^2) -> 0` at `x -> 0`), and `Infinity`
    when the base is bounded below by a constant `> 1` and positive (e.g.
    `(2 + Sin[1/x]/2)^(1/x^2) -> Infinity`).
  - `"Oscillatory"` — the oscillatory normal form at `±Infinity`. `TrigToExp`
    plus `Expand` rewrites `f` as `c_0(x) + Sum_j c_j(x) E^(I theta_j(x))` with
    pairwise-distinct real phases carrying no constant term (a constant offset
    is folded into the amplitude, so `Cos[x]` and `Cos[x + 1]` share the phase
    `x`) and oscillation-free amplitudes. Distinct phases are asymptotically
    orthogonal, so the form decides the limit:
    - every `|c_j| -> 0` — the oscillation is squeezed away and the answer is
      `Limit[c_0]`: `Sin[x]/x -> 0`, `2 + Cos[x^2]/x -> 2`, and
      `Sin[x]^2 + Cos[x]^2 -> 1` where every oscillatory group cancels;
    - `Sum_j |c_j| / |c_0| -> r < 1` with `c_0 -> ±Infinity` — the oscillation
      cannot change the sign or the order of `f`, so the answer is `Limit[c_0]`:
      `x + Cos[x] -> Infinity`, `x^2 (2 + Cos[x]) -> Infinity` (`r = 1/2`);
    - one group strictly dominates all the others, its phase diverges and its
      amplitude has bounded argument — the intermediate value theorem produces
      two sequences with different limits, so **no limit exists** and the result
      is `Indeterminate`: `x Sin[x]`, `E^x Cos[x]`, `Sin[Log[x]]`;
    - every phase is a real polynomial of degree `>= 1` with numeric
      coefficients and `Limit[c_0]` is finite — then the Cesàro mean of `f` is
      `Limit[c_0]` and the Cesàro mean of `|f|^2` is `|Limit[c_0]|^2 +
      Sum_j (lim |c_j|)^2` (the cross terms die by van der Corput, every phase
      *difference* being a non-constant polynomial). A surviving oscillation
      therefore contradicts any finite limit, and `±Infinity` is excluded either
      because `f` is bounded or, for real `f`, by the window mean when
      `|c_j| = O(x^deg theta_j)`. Result `Indeterminate`:
      `Sin[x] + Cos[x]`, `Sin[x]^2`, `Cos[x] - Cos[x + 1]`, `Sin[x] Sin[x^2]`,
      and — the case with no dominant summand at all —
      `(Cos[x^2]/x^2 - Cos[(x+1)^2]/(x+1)^2) x^3`, which is asymptotically
      `2 x Sin[x^2 + x + 1/2] Sin[x + 1/2]`.

    A **finite** limit point reduces to this analysis through `x = a ± 1/t`
    with `t -> +Infinity` — an oscillation at a point is an oscillation at
    infinity in `t`, with the identical normal form — and a two-sided limit
    requires both sides to agree: `Sin[1/x]/x -> Indeterminate`,
    `Sin[1/x]^2 -> Indeterminate`, `x Sin[1/x] -> 0` at `x -> 0`.

    The layer abstains (leaving `Limit` unevaluated) whenever a hypothesis is
    not verifiable: a symbolic amplitude (`a Sin[x]`, since `a = 0` has the
    limit `0`), an amplitude that still carries an oscillation (`Tan`, `Sec` and
    `Csc` leave an exponential in a denominator), an envelope exactly equal to
    the smooth part (`x^2 (1 + Cos[x])`), or a phase that neither diverges nor
    is polynomial.
  - `"Gruntz"` — Gruntz's most-rapidly-varying (mrv) algorithm for exp-log
    functions (his 1996 ETH thesis). The whole function is expanded as a
    series in its most rapidly varying subexpression `w -> 0+`, which
    structurally avoids the intermediate expression swell that defeats
    bottom-up series methods on cancellation-heavy nested exponentials —
    e.g. `E^x (E^(1/x - E^-x) - E^(1/x)) -> -1`, `(3^x + 5^x)^(1/x) -> 5`,
    `x/Log[x^(Log[x]^(2/Log[x]))] -> Infinity`. It also runs as a last-resort
    fallback inside `Automatic` (after the series/L'Hospital layers), so these
    hard limits resolve without naming a method. Scope: real exp-log towers
    (`Exp`, `Log`, `Power`, `+`, `*`) plus tractable trig at a vanishing
    argument (`Sin`, `Cos`, …). A pre-processing pass also isolates the
    essential singularity of the semi-tractable special functions `Erf`,
    `Erfc`, `ExpIntegralEi`, `LogGamma`, `Gamma`, `PolyGamma[m, ·]`, `Zeta`,
    and the *modified* Bessel functions `BesselK[nu, ·]` / `BesselI[nu, ·]`
    (monotonic `Exp[∓z]` envelopes; the oscillatory `BesselJ`/`BesselY` are
    excluded) at infinity (thesis §5.2 transforms 5.6/5.7/5.8): each `F[g]` with
    `g -> ±oo` is replaced by its asymptotic expansion — obtained from
    `Series[F, {·, Infinity, n}]` — so the singular part becomes an explicit
    `Exp`/log head the mrv engine can handle, e.g.
    `ExpIntegralEi[x + E^-x] E^-x x -> 1` (thesis 5.4),
    `(Erf[x - E^-x] - Erf[x]) E^x E^(x^2) -> -2/Sqrt[Pi]`,
    `LogGamma[x]/(x Log[x]) -> 1`, `PolyGamma[x]/Log[x] -> 1`,
    `x PolyGamma[1, x] -> 1`, `x (PolyGamma[x] - Log[x]) -> -1/2` (digamma has a
    `Log[x]` growth head, `PolyGamma[m≥1]` decays like `x^-m`; the order `m`
    rides the 2-arg node fixed), `(Zeta[x] - 1) 2^x -> 1`,
    `Log[Zeta[x] - 1]/x -> -Log[2]` (`Zeta[x] = 1 + 2^-x + 3^-x + ...` collapses
    onto its exponential-scale Dirichlet head; a constant-exponent split
    normalises base-shifted terms like `2^-(x+1) -> (1/2) 2^-x` so same-class
    ratios `(Zeta[x]-1)/(Zeta[x+1]-1) -> 2` resolve), `Exp[x] Sqrt[x] BesselK[0, x]
    -> Sqrt[Pi/2]`, `BesselI[0, x] Exp[-x] Sqrt[x] -> 1/Sqrt[2 Pi]` (the Bessel
    order `nu` may be symbolic — the leading envelope is order-independent), and
    deep log-towers whose leading terms
    cancel, e.g. thesis 8.19
    `(Log[Log[x]+Log[Log[x]]]-Log[Log[x]])/Log[Log[x]+Log[Log[Log[x]]]] Log[x] -> 1`
    (each `Log` is expanded by factoring its `w`-pole out first, then the mrv
    `Series` runs in the positive log-scale `-Log[w]` so `Log[-Log[w]]` stays
    real). A separate pre-pass resolves `Max`/`Min` by *eventual dominance*:
    `Max[a, b]` eventually equals whichever argument is larger for large `x`,
    decided by the **leading-term** sign of `a - b` (so `Max[1/x, 2/x] = 2/x`
    though both `-> 0`), recursing so nested and factor-wrapped forms work —
    `Max[x, x^2] -> Infinity`, `x Max[1/x, 2/x] -> 2`, `Min[x, Log[x]] ->
    Infinity`, `Exp[x] Max[Exp[-x], Exp[-2x]] -> 1`. When the difference `a - b`
    involves a semi-tractable special function it is isolated to its asymptotic
    form before the sign is read, so `Max[PolyGamma[x], Log[x]] - Log[x] -> 0`
    and `Exp[x] Sqrt[x] Max[BesselK[0,x], BesselK[0,2x]] -> Sqrt[Pi/2]` resolve.
    A comparison that hinges on bounded oscillation (`Max[Sin[x], 2]`) has no
    leading-term sign and abstains.
    Still **not covered** (left unevaluated — never a wrong value): the
    thesis-8.31 `Gamma` Stirling difference (whose x^x-scale tower needs a
    deeper `Series` cancellation than the machinery reaches — a flagged `Series`
    limitation, not a wrong answer), `PolyGamma` with a symbolic order or at
    `-Infinity` (pole lattice), `Zeta` at `-Infinity` (trivial zeros), and —
    under an *exclusive*
    `Method -> "Gruntz"` — the oscillatory `BesselJ`/`BesselY` and bounded
    `Max`/`Min` cases below (the monotonic mrv engine cannot expand bounded
    oscillation). Under `Automatic` those resolve via a squeeze layer:
    `BesselJ[nu, x]`/`BesselY[nu, x] -> 0` (and as bounded factors, e.g.
    `BesselJ[0, x]/x -> 0`, while `x BesselJ[0, x]` correctly stays
    unevaluated — it has no limit), and `Max`/`Min` of a bounded oscillation
    against a dominating definite limit, e.g. `Max[Sin[x], 2] -> 2`,
    `Max[Sin[x], x] -> Infinity`, `Min[Cos[x], -x] -> -Infinity`.
- **Assumptions** carry the sign, magnitude, or domain of a symbolic
  parameter into the limit, so shapes that are indeterminate in the parameter
  resolve. The assumption is read from the `Assumptions -> ...` option, an
  enclosing `Assuming[...]`, or `$Assumptions` — the option wins over the
  ambient value — and is threaded through the whole cascade via the shared
  assumption engine (the same `AssumeCtx` `Simplify` and `PossibleZeroQ` use).
  With no informative assumption the result is byte-for-byte the
  assumption-free one. Reasoning is sound-only: a verdict is emitted just when
  the facts *entail* it; an unknown sign leaves `Limit` on its ordinary path.
  Decided shapes:
  - **exponent sign** — `Limit[x^n, x -> Infinity, Assumptions -> n > 0] =
    Infinity`, `n < 0 -> 0`; at `x -> 0` from above the two invert, and a
    positive real exponent gives `0` from any direction (`|x^e| = |x|^e`);
    `x -> -Infinity` resolves only for a known *even* exponent
    (`Element[n, Evens] && n > 0 -> Infinity`). The exponent may be any
    expression whose sign `Refine` decides from the assumptions:
    `Limit[x^(1 + n), x -> 0, Assumptions -> n > -1] = 0`.
  - **real base magnitude** — `Limit[a^x, x -> Infinity, Assumptions -> a > 1]
    = Infinity`, `0 < a < 1 -> 0`, inverted at `x -> -Infinity`. A *real* base
    `> 1` gives a real `Infinity`, distinct from the
    `Assumptions -> Abs[a] > 1 -> ComplexInfinity` verdict (unknown phase).
  - **coefficient / log sign** — the leading coefficient of a `Plus` or
    rational, or `Sign[Log[b]]` for a symbolic base, is read from the facts:
    `Limit[c x, x -> Infinity, Assumptions -> c > 0] = Infinity` (`-Infinity`
    for `c < 0`), `Limit[x Log[a], x -> Infinity, Assumptions -> a > 1] =
    Infinity`, and the compose / one-sided-pole cases follow
    (`Limit[Tanh[c x], x -> Infinity, Assumptions -> c < 0] = -1`,
    `Limit[c/x, x -> 0, Direction -> "FromBelow", Assumptions -> c < 0] =
    Infinity`). The coefficient's sign also reads through an affine threshold
    and an integer power: `Limit[x^s Zeta[s, x], x -> Infinity, Assumptions ->
    s > 1] = Infinity` (coefficient `1/(s - 1)`), never the non-canonical
    `DirectedInfinity[1/(-1 + s)]`. A coefficient whose sign stays undecidable
    is returned as `DirectedInfinity[c]` with the side of approach applied
    (`Limit[c/x, x -> 0, Direction -> "FromBelow"] = DirectedInfinity[-c]`; a
    two-sided odd pole is `ComplexInfinity`).
  - **growth ordering / divergent monomial** — a strict order fact ranks powers
    (`Limit[x^n/x^m, x -> Infinity, Assumptions -> n > m] = Infinity`), and a
    function of one divergent parametric monomial `x^a` (`a > 0`) is closed by
    the substitution `t = x^a` (`Limit[x^a/(x^a + 1), x -> Infinity,
    Assumptions -> a > 0] = 1`) — and its mirror at `a < 0`, where `x^a -> 0`
    (`Limit[1/(x^a + 1), x -> Infinity, Assumptions -> a < 0] = 1`) — which also
    feeds the bounded envelope (`Limit[Sin[x]/x^p, x -> Infinity,
    Assumptions -> p > 0] = 0`).
  - **product dominance** — a `Times` whose growth ordering the facts pin folds
    to `0`: a power beating a logarithm (`Limit[x^a Log[x], x -> 0,
    Direction -> "FromAbove", Assumptions -> a > 0] = 0`), a geometric decay
    beating a polynomial (`Limit[x a^x, x -> Infinity, Assumptions -> 0 < a < 1]
    = 0`), or a vanishing factor times a bounded oscillation
    (`Limit[x^a Sin[1/x], x -> 0, Direction -> "FromAbove", Assumptions ->
    a > 0] = 0`). A genuinely indeterminate `0 * Infinity` is left to Gruntz.
  - **symbolic-power log asymptotics** — `Limit[Log[x^a + 1]/Log[x],
    x -> Infinity, Assumptions -> a > 0] = a` (the dominant `x^a` summand is
    recognised under the assumption even when the integer-degree classifier
    cannot see the symbolic exponent).
  - **exponential decay by complex part** — `Limit[E^(c t), t -> Infinity]` is
    `0` when the oracle proves `Re[c] < 0`: `Limit[Exp[-w t], t -> Infinity,
    Assumptions -> Re[w] > 0] = 0` and `Limit[Exp[I w t], t -> Infinity,
    Assumptions -> Im[w] > 0] = 0`.
  - **step functions one-sided at an integer** — for `Floor`, `Ceiling`,
    `Round`, `IntegerPart`, `FractionalPart` at an integer point (a literal, or
    a symbolic `a` with `Element[a, Integers]`): `Limit[Floor[x], x -> a,
    Direction -> "FromBelow", Assumptions -> Element[a, Integers]] = a - 1`
    (`FromAbove -> a`), `Limit[FractionalPart[x], x -> a, Direction ->
    "FromBelow", ...] = 1` (`FromAbove -> 0`). A non-integer point is a point
    of continuity (`Limit[Floor[x], x -> 5/2] = 2`); a two-sided limit at an
    integer stays unevaluated. `Floor`/`Ceiling`/`Round`/`IntegerPart` are
    resolved where they sit inside a larger expression too (a sum, a product),
    so `Limit[2 ArcTan[Tan[x/2]/Sqrt[3]]/Sqrt[3] + 2 Pi Floor[(x - Pi)/(2 Pi)]/Sqrt[3],
    x -> 3 Pi, Direction -> "FromBelow"] = Pi/Sqrt[3]`.
  - **special-function leading asymptotics** — a Gamma ratio
    (`Limit[Gamma[x + a]/(x^a Gamma[x]), x -> Infinity] = 1`, rewritten to a
    pure power so no Gamma tower reaches `Series`), the Hurwitz zeta
    (`Limit[x^(a - 1) Zeta[a, x], x -> Infinity, Assumptions -> a > 1] =
    1/(a - 1)`), and the small-argument BesselJ
    (`Limit[BesselJ[a, x]/x^a, x -> 0, Direction -> "FromAbove",
    Assumptions -> a > 0] = 1/(2^a Gamma[a + 1])`).
  - **step functions away from an integer** — Floor/Ceiling/Round/IntegerPart in
    a product whose other factors vanish use `H[g] ~ g` as `g -> +-Infinity`
    (`Limit[x Floor[a/x], x -> 0] = a`, `Limit[Floor[t]/t, t -> Infinity] = 1`);
    a bounded `FractionalPart` times a vanishing factor goes to 0; and
    `Limit[Mod[a, x], x -> Infinity] = a` for `a >= 0`. (`Floor[x] - x`, which
    oscillates, is correctly left unevaluated.)
  - **vanishing-argument linearization** — `H[g] ~ g` for `g -> 0` and H in the
    Sin/Tan/Sinh/Tanh/ArcSin/ArcTan/ArcSinh/ArcTanh family
    (`Limit[x^a Sin[b/x^a], x -> Infinity] = b`); a late fallback, so an exact
    Series expansion always wins first.
  - **exponential decay by an ordering fact** — the decay rate is the exponent's
    slope, and a real rate whose sign is an ordering fact decides decay
    (`Limit[E^(a x^2 + b x)/E^(a x^2 + d x), x -> -Infinity, b > d] = 0`).
  - **Abs of a complex argument** folds to the modulus before the limit
    (`Limit[Abs[x + I a] - x, x -> Infinity] = 0`,
    `Limit[x (Abs[x + I a] - x), x -> Infinity] = a^2/2`), and the integrand is
    `Refine`d under the assumptions up front, so `Limit[Sin[a Pi + x]/x, x -> 0,
    Assumptions -> Element[a, Integers]] = (-1)^a`.
  - **further special-function asymptotics** — Erfc, the incomplete `Gamma[s, z]`,
    small-argument `BesselY`, and the full Stirling `Gamma[z]` (rewritten to an
    explicit power/exp form, never routed through `Series`).
    `Gamma[s, z]` is expanded both as `z -> Infinity` in any direction off the
    negative real axis (`Gamma[-1, I x]` at `x -> Infinity` is `0`) and as
    `z -> 0` for exact rational `s` — through its singular and constant terms,
    `Gamma[s] - Sum (-1)^k z^(s+k)/(k! (s+k))`, or for `s = -n` the logarithmic
    `(-1)^n/n! (PolyGamma[0, n + 1] - Log[z]) - Sum_(k != n) ...` (DLMF 8.7.3,
    8.4.15). That is the lower endpoint of the tables' antiderivatives of
    `Cos[x]/x^(n+1)`: `Integrate[(1 - Cos[x])/x^2, {x, 0, Infinity}] = Pi/2`,
    `Integrate[(1 - Cos[x^2])/x^3, {x, 0, Infinity}] = Pi/4`.
  - domain facts imply signs (`Element[n, PositiveIntegers]` gives `n > 0`), and
    the pre-existing `Assumptions -> Abs[B] R c` power dispatch (`|B| < 1 -> 0`,
    `|B| > 1 -> ComplexInfinity`, `|B| == 1 -> Indeterminate`) is unchanged.
- **Every method is also a head.** `Limit`Series[f, x -> a]` is exactly
  `Limit[f, x -> a, Method -> "Series"]`, so a strategy can be named without
  threading an option through — the natural way to ask "does *this* layer
  decide the limit?".  The heads are `Limit`Automatic`, `Limit`Substitution`,
  `Limit`RationalFunction`, `Limit`Asymptotic`, `Limit`Bounded`,
  `Limit`Series`, `Limit`LHospital`, `Limit`Gruntz` and `Limit`Oscillatory`,
  each with its own `Information` string and the attributes
  `{Protected}`.  The two positional arguments and every other
  option (`Direction`, `Assumptions`) are forwarded untouched; a `Method`
  option is dropped, since the head already names the method.  An abstention
  echoes the head the user asked for
  (`Limit`RationalFunction[Sin[x]/x, x -> 0]` stays unevaluated) rather than
  falling back to the cascade.
- **Joint multivariate** limits `Limit[f, {x1, ..., xn} -> {a1, ..., an}]`,
  any `n >= 2`, at finite, `Infinity`, `-Infinity` or mixed points. The point
  is moved to the origin (`x -> a + x`, and `x -> 1/x^2` at `Infinity`). A
  value is returned only with a **proof** over a whole punctured
  neighbourhood (`src/calculus/limit_mv.c`):
  - continuity: every subterm finite at the point, no discontinuous or
    unknown head (`Floor`, `Sign`, an undefined `f`) on the variables, every
    branch-cut argument off its cut (also for the cancelled `Together` form,
    so `(x^2 - y^2)/(x - y)` at `{1, 1}` is `2`);
  - a squeeze: `x y Sin[1/x]`, `x^2 y/(x^2 + y^2) Cos[1/(x y)]` -> `0`
    (a factor tending to `0` times globally bounded `Sin`, `Cos`, `ArcTan`,
    `Tanh`, `Erf` of a real argument);
  - a norm majorant uniform in the direction: `|f| <= B(rho)`,
    `rho = |(x1, ..., xn)|`, `B -> 0`, from `|xi| <= rho`, `|Sin u| <= |u|`,
    `x^2 + y^2 >= rho^2`, `|x|^p + |y|^p >= c rho^p`, a denominator replaced
    by one of its nonnegative terms or by `Sqrt[T1 T2]`
    (`x^2 y^2/(x^2 + y^4) <= y^2`, `x Log[x^2 + y^2]`, `x y/(Abs[x] + Abs[y])`);
  - a radial `f` (a function of `x1^2 + ... + xn^2`), a removable `g(u)` with
    `u` linear in one variable (`Sin[x y]/(x y)`, `Sin[x^2 + y]/(x^2 + y)`
    -> `1`), first-order replacements in a product (`Sin[u] -> u`,
    `E^u - 1 -> u`, `1 - Cos[u] -> u^2/2`, `Csc[u] -> 1/u` for `u -> 0`), and
    two-variable rational functions with a definite lowest denominator part;
  - `Infinity`/`-Infinity` for a radial `f` or a sign-definite `f` with a
    minorant tending to `Infinity` (`1/(x^2 + y^4)`).

  `Indeterminate` is returned only with a proof of **two paths with
  different limits** (or one with none): rays read off the polar/spherical
  radial limit at fixed angles, sampled rays, the coordinate hyperplanes
  (where `f` may be a different function: `x^y` is `0^y` on `x = 0`), and
  two-variable curves `y = l x + c x^k` hugging a real zero direction of the
  denominator's lowest homogeneous part, with powers `k` from the Newton
  polygon of numerator and denominator (`x^5 y/(x^10 + y^2)` is `1/2` on
  `y = x^5`). Rays that agree prove nothing: the radial limit at a fixed angle
  is a path value, never the answer. Anything neither certified nor refuted
  stays unevaluated (`(Sin[x] - Sin[y])/(x - y)` at the origin).
- May return a finite value, `Infinity`, `-Infinity`, `ComplexInfinity`,
  `Indeterminate`, an `Interval[{lo, hi}]`, or the original expression
  unevaluated when the limit cannot be determined.

**Examples**:
```mathematica
In[1]:= Limit[Sin[x]/x, x -> 0]
Out[1]= 1

In[2]:= Limit[(x^2 - 1)/(x - 1), x -> 1]
Out[2]= 2

In[3]:= Limit[(1 + 1/x)^x, x -> Infinity]
Out[3]= E

In[4]:= Limit[1/x, x -> 0]
Out[4]= ComplexInfinity

In[5]:= Limit[1/x, x -> 0, Direction -> "FromAbove"]
Out[5]= Infinity

In[6]:= Limit[x^2 + y^2, {x, y} -> {1, 2}]
Out[6]= 5

In[7]:= Limit[Sin[x]/x, x -> 0, Method -> "Series"]
Out[7]= 1

In[8]:= Limit[(2 x^2 + 1)/(x^2 + x), x -> Infinity, Method -> "RationalFunction"]
Out[8]= 2

In[9]:= Limit[Sin[x]/x, x -> 0, Method -> "RationalFunction"]
Out[9]= Limit[Sin[x]/x, x -> 0, Method -> "RationalFunction"]

In[10]:= Limit[E^x (E^(1/x - E^-x) - E^(1/x)), x -> Infinity, Method -> "Gruntz"]
Out[10]= -1

In[11]:= Limit[(3^x + 5^x)^(1/x), x -> Infinity]
Out[11]= 5

In[12]:= Limit[ExpIntegralEi[x + E^-x] E^-x x, x -> Infinity, Method -> "Gruntz"]
Out[12]= 1

In[13]:= Limit[(Erf[x - E^-x] - Erf[x]) E^x E^(x^2), x -> Infinity]
Out[13]= -2/Sqrt[Pi]

In[14]:= Limit[(Cos[x^2]/x^2 - Cos[(x+1)^2]/(x+1)^2)/(1/x^3), x -> Infinity]
Out[14]= Indeterminate

In[15]:= Limit[Sin[x] + Cos[x], x -> Infinity]
Out[15]= Indeterminate

In[16]:= Limit[x^2 (2 + Cos[x]), x -> Infinity]
Out[16]= Infinity

In[17]:= Limit[a Sin[x], x -> Infinity]
Out[17]= Limit[a Sin[x], x -> Infinity]

In[18]:= Limit[Sin[1/x]/x, x -> 0]
Out[18]= Indeterminate

In[19]:= Limit`Series[Sin[x]/x, x -> 0]
Out[19]= 1

In[20]:= Limit`RationalFunction[Sin[x]/x, x -> 0]
Out[20]= Limit`RationalFunction[Sin[x]/x, x -> 0]

In[21]:= Limit`Gruntz[x (E^(1/x) - 1), x -> Infinity]
Out[21]= 1

In[22]:= Limit[x^n, x -> Infinity, Assumptions -> n > 0]
Out[22]= Infinity

In[23]:= Assuming[a > 1, Limit[a^x, x -> Infinity]]
Out[23]= Infinity

In[24]:= Limit[x^a/(x^a + 1), x -> Infinity, Assumptions -> a > 0]
Out[24]= 1
```

**v0.6033.** The Series layer settles a positive leading exponent whose coefficient mentions x only through logarithms: `Limit[x Log[1 - E^(-I x)], x -> 0]` is `0`.

**Leading terms at a finite point.** After the Series layer, a limit at a
finite point is read off the leading term `c (x - x0)^p` (`c` provably
nonzero): `c` for `p = 0`, `0` for `p > 0`. The term is built structurally --
products multiply leading terms, integer powers raise them, and a composition
`F(G(x))` whose inner `G ~ b (x - x0)^q` vanishes (`q > 0`) has leading term
`a b^s (x - x0)^(s q)` from `F(y) ~ a y^s` at `y = 0` (`s` an integer, `a`
nonzero) -- and a truncated Series is used only for the sums that must cancel,
to the order the cancellation needs. `Limit[f[g[x]]/g[f[x]], x -> 0]` for the
ISSAC '97 problem 7 pair, both sides cancelling to `x^165`, is
`2451447860952057740817096729600000000000000000000/801034487517232030831498951509084442801`
in under a second. A factor with no term through order 64 that the zero tester
also finds zero is identically zero (`Limit[(Sin[x]^2 + Cos[x]^2 - 1)/x^5, x -> 0]`
is `0`).

At a finite point the oscillatory layer runs only when some phase -- the
argument of `Sin`/`Cos`/... or the imaginary exponent of `E^z` -- diverges
there (`Sin[1/x]` at 0); a phase finite at the point cannot oscillate. The
late small-argument rule `H[g] ~ g` (`Sin`, `Tan`, `ArcTan`, ...) is applied
only to a multiplicative factor, where it is exact for the limit; inside a sum
the dropped `O(g^3)` can be the leading term after cancellation.

**One-sheet expansions.** With the side unknown, Series expands a composed
branch point (`ArcTanh`, `Log` inside a sum) on the `x > x0` sheet, leaving
`x` in its coefficients. When the value read off such an expansion is
non-real or `Indeterminate`, the Series layer re-derives it per side, with
`x < x0` or `x > x0` assumed. If that fails, the one-sheet value is kept only
for `"FromAbove"` and infinite points. Real, zero and infinite values hold on
every sheet and are used as they are. `Limit[2 ArcTanh[1 - 2 z] - Log[1 - z],
z -> 1]` is `0` from either side (it was `2 I Pi` from below), and
`Limit[Log[x - 1] - Log[1 - x], x -> 1]` is `-I Pi` from above and `I Pi`
from below.

**Hidden zeros in a leading coefficient.** A Series coefficient that is a
closed-form constant but not a literal number is zero-tested before it is read
as the leading term: Series keeps special-function values at their special
points unnormalised, so `2 PolyGamma[2, 1] + 4 Zeta[3]` (zero) used to be read
as a pole. `Limit[(LogGamma[1 + x] + EulerGamma x - Zeta[2] x^2/2 + Zeta[3]
x^3/3)/x^4, x -> 0]` is `Pi^4/360` (it was `ComplexInfinity`). The Gruntz
engine does the same for its coefficients in the slower scales, after the log
scale is restored, so `Limit[(x^(x^x) - x)/(x^2 Log[x]^2), x -> 0, Direction ->
"FromAbove"]` is `1` (it crashed).

**Special-function asymptotics carry their remainder.** The leading-term
rewrites of `Erfc`, `Gamma` (Stirling), incomplete `Gamma`, Hurwitz `Zeta` at
`+Infinity` and `BesselJ`/`BesselY` at `0+` substitute `approx + c R`, `R` the
order of the first dropped term and `c` a fresh symbol, unless the function is
only a factor of the expression; a limit that depends on `c` depended on what
was dropped and the rewrite declines. `Erfc` is expanded through Series at
increasing order until the limit is free of `c`: `Limit[x^6 (Sqrt[Pi] x
E^(x^2) Erfc[x] - 1 + 1/(2 x^2) - 3/(4 x^4)), x -> Infinity]` is `-15/8` (it
was `Infinity`), `Limit[x^2 (Sqrt[Pi] x E^(x^2) Erfc[x] - 1), x -> Infinity]`
is `-1/2` and `Limit[x (Gamma[x] E^x x^(1/2 - x)/Sqrt[2 Pi] - 1), x ->
Infinity]` is `1/12` (both were `0`). `Gamma[A]/Gamma[B]` is `A^(A - B)`, not
`x^(A - B)`. Under `Method -> "Gruntz"` the semi-tractable expansions carry the
remainder as `+R` and `-R` and a value is accepted only when both agree.
`HarmonicNumber[u]` with `u -> Infinity` is rewritten exactly as
`PolyGamma[0, u + 1] + EulerGamma` (`HarmonicNumber[u, r]` as `Zeta[r] -
Zeta[r, u + 1]`): `Limit[n^2 (HarmonicNumber[n] - Log[n] - EulerGamma -
1/(2 n)), n -> Infinity]` is `-1/12`. `Limit[n (Zeta[1 + 1/n] - n -
EulerGamma), n -> Infinity]` is `-StieltjesGamma[1]`.

**Symbolic-point 0/0 under assumptions (v0.6492).** A denominator that
vanishes only under the assumptions (a parameter radical, Abs or Log) is
detected. Such a quotient is then resolved by L'Hôpital, up to three
derivatives, ahead of Series:
`Limit[(-a (x a^2)^(1/3) + Sqrt[2 x a^3 - x^4])/(a - (a x^3)^(1/4)), x -> a, Assumptions -> a > 0] = 16 a/9`.

### One-sided limits at a branch cut (v0.6539)

`Log[g]`, `Arg[g]`, `g^p` (p not an integer) and `ArcTan[u, v]` are
discontinuous across their branch cut. When the cut passes through the limit
point (`g` negative real there; `v = 0` with `u < 0`) and `g` is not real near
the point, the limit depends on which side of the cut `g` approaches from: the
sign `s` of `Im g` (of `v`) on the approach side, read from its leading term.
On that side `Log[g] = Log[-g] + s I Pi`, `Arg[g] = Arg[-g] + s Pi`,
`ArcTan[u, v] = ArcTan[-u, -v] + s Pi` and `g^p = (-g)^p E^(s I Pi p)`, each
continuous at the point, so the limit is taken of that form. A two-sided limit
takes both sides and is `Indeterminate` when they differ. A real `g`
(`Log[x - 2]` at `x = 1`) stays on its cut and keeps the principal value.

The logarithmic special functions carry the same cut and the same `2 I Pi`
jump, each being a `Log` plus an entire function: on side `s`,
`ExpIntegralEi[g] = -ExpIntegralE[1, -g] + s I Pi` (written back as
`ExpIntegralEi[-c] + s I Pi` at the point), `CosIntegral[g] = CosIntegral[-g]
+ s I Pi` and `CoshIntegral[g] = CoshIntegral[-g] + s I Pi`. `Ei`'s value ON
the cut is the real mean of the two sides, so substitution was wrong from
either side. Newton–Leibniz uses the one-sided limit, not substitution, at an
endpoint where the antiderivative has such a node
(`limit_point_on_branch_cut`): `Integrate[Cos[x]^2/(1/25 + x^2), {x, 0,
Infinity}]` was `5/4 Pi + 5 Pi/(4 E^(2/5)) - 5/4 E^(2/5) Pi`, now
`5/4 Pi + 5 Pi/(4 E^(2/5))`.

```
Limit[ExpIntegralEi[-1 + I x], x -> 0, Direction -> "FromBelow"]   (* -I Pi + ExpIntegralEi[-1] *)
Limit[CosIntegral[-1 - I x], x -> 0, Direction -> "FromAbove"]     (* -I Pi + CosIntegral[1] *)
```

```
Limit[ArcTan[-1, y], y -> 0, Direction -> "FromBelow"]      (* -Pi *)
Limit[ArcTan[-1, y], y -> 0]                                 (* Indeterminate *)
Limit[Log[-1 + I y], y -> 0, Direction -> "FromBelow"]       (* -I Pi *)
Limit[ArcTan[Cos[2x], -Sin[2x]], x -> Pi/2, Direction -> "FromBelow"]   (* -Pi *)
```

**Inverse functions and nested roots on the cut.** An inverse trigonometric
or hyperbolic head whose argument sits on its cut at the point is replaced by
a principal Log form, so the cut reader above picks the side. `ArcCosh` uses
`2 Log[Sqrt[(z + 1)/2] + Sqrt[(z - 1)/2]]`, whose Log never meets its own
cut, so the jump is carried by two square roots with linear arguments. The
reciprocal heads go through their base head at `1/z` (`ArcSec` through
`ArcCos`, `ArcCsc` through `ArcSin`, `ArcCot` through `ArcTan`, `ArcSech`
through `ArcCosh`, `ArcCsch` through `ArcSinh`, `ArcCoth` through `ArcTanh`).
A constant read this way is returned as `Re + I Im` (ComplexExpand). The
imaginary part of a nested square root is read with `ArcTan[Re w, Im w]` in
place of `Arg[w]`, and an answer holding `Derivative[k][Arg]` (or `Abs`, `Re`,
`Im`, `Conjugate`, `Sign`), which comes from a formal chain rule through a
non-analytic head, is rejected.

```
Limit[ArcCosh[-2 + I x], x -> 0, Direction -> "FromBelow"]   (* -I Pi + Log[2 + Sqrt[3]] *)
Limit[ArcCosh[-2 + I x], x -> 0]                             (* Indeterminate *)
Limit[ArcSech[2 + I x], x -> 0, Direction -> "FromAbove"]    (* -I Pi/3 *)
Limit[Log[-3 + Sqrt[1 + I x]], x -> 0, Direction -> "FromBelow"]   (* -I Pi + Log[2] *)
```

**Arg at a zero of its argument.** On one side of a real point, with
`d = side (x - x0) > 0`, `Arg[g] = Arg[g/d^k]`. When `g -> 0` with leading
term `c d^k`, `Arg[g]` tends to `Arg[c]` for `c` off the negative real axis.
For `c` on that axis, `Arg[g/d^k]` goes to the cut reader. A two-sided limit
through a jump of `Sign`, `UnitStep`, `HeavisideTheta`, `Floor`, `Ceiling`,
`Round`, `IntegerPart`, `FractionalPart` or `Arg` is decided from the two
one-sided limits. It is `Indeterminate` when they are proved different.

```
Limit[Arg[x], x -> 0]                              (* Indeterminate *)
Limit[Arg[x], x -> 0, Direction -> I]              (* -Pi/2 *)
Limit[Arg[x + I x^2], x -> 0, Direction -> "FromBelow"]   (* Pi *)
Limit[Sign[x], x -> 0]                             (* Indeterminate *)
```

### No limit at Infinity, proved along the phase (2026-12-30)

When the cascade leaves a limit at `+/-Infinity` held, and `f` is
`F(x, Sin[u], Cos[u])` with one real phase `u -> +/-Infinity` (`Tan`, `Cot`,
`Sec`, `Csc` written through `Sin` and `Cos`, and `F` otherwise built from
`Plus`, `Times`, `Power`, `Log` and `Abs`), then for each angle `t` the phase
equals `t + 2 k Pi` at points `x_k -> Infinity`. At `t = 0, Pi/2, Pi, 3 Pi/2`,
`F(x, Sin[t], Cos[t])` is either a function whose limit is `f`'s limit along
`x_k`, or singular. In the singular case, divergence of
`F(x, Sin[t + e], Cos[t + e])` as `e -> 0+` shows that `f` is unbounded near
every `x_k`. Two limits proved different, or unboundedness together with one
finite limit, give `Indeterminate`. Anything else stays held.

```
Limit[Exp[-x] Sec[x], x -> Infinity]          (* Indeterminate: poles, 0 along 2 k Pi *)
Limit[Log[Abs[Sin[x]]]/x, x -> Infinity]      (* Indeterminate *)
Limit[1/(x Sin[x] + 1/x), x -> Infinity]      (* Indeterminate: x along 2 k Pi, 0 along Pi/2 + 2 k Pi *)
```

### A power whose exponent vanishes (2026-12-30)

`g^h = Abs[g]^h Exp[I h Arg[g]]` with `|h Arg[g]| <= Pi |h|`. So when `h -> 0`,
the limit of `g^h`, or of a product with `g^h` as a factor, is the limit with
`Abs[g]^h` in its place. This is also how a base whose phase rotates, such as
`x^n` under `1/n`, is handled.

```
Limit[(x^n)^(1/n), n -> Infinity]       (* Abs[x], for complex x and x = 0 *)
Limit[(x^n/n)^(1/n), n -> Infinity]     (* Abs[x] *)
Limit[(x^(2 n))^(1/n), n -> Infinity]   (* Abs[x]^2 *)
```

### Alternating partial sums: a unimodular factor times a vanishing product (#322)

`c^g` with numeric `|c| = 1` and real `g` has modulus 1 along a real
approach. So at `+/-Infinity`, a product of such factors with a cofactor that
tends to 0 is 0. Inside a `Plus`, a summand of that kind is dropped before the
rest is evaluated, ahead of the special-function expansions. This is the
remainder of an alternating Taylor partial sum.

The Gruntz path splits an exponent `A + I B` with imaginary branch constants.
When both parts are infinite and `B/A -> 0`, it now takes the direction of
`A`; since v0.7530 it had abstained. The exponent of `(-1)^k Pi^(2k+3)/(2k+3)!`
after log reduction is of this kind.

```
Limit[Sum[(-1)^n Pi^(2 n + 1)/(2 n + 1)!, {n, 0, k}], k -> Infinity]   (* 0 *)
Limit[Sum[(-1)^n Pi^(2 n)/(2 n)!, {n, 0, k}], k -> Infinity]           (* -1 *)
```

### Regularized incomplete Gamma and Beta of a growing parameter (#321)

`Q(s, z) = GammaRegularized[s, z]` with `s -> Infinity`:

- **Fixed `z`, any complex value.** `|1 - Q| <= E^|z| |z|^s/Gamma[s + 1]`, so
  `Q -> 1`, and this bound is carried as the remainder.
- **Real `z -> Infinity`.** Let `m = lim (z - s)/Sqrt[s]`. If `m = -Infinity`
  then `Q -> 1`, and if `m = +Infinity` then `Q -> 0`; both follow from
  Chebyshev's inequality for a Gamma(s) variable. If `m` is finite, the
  central limit theorem gives `Q -> Erfc[m/Sqrt[2]]/2`. No rate of
  convergence is claimed, so this value is used only for `Q` itself or for a
  nonzero `Q` that enters as a factor.

`GammaRegularized[s, z0, z1]` is `Q(s, z0) - Q(s, z1)`. `Gamma[s, z]` with a
growing `z` is `Gamma[s] Q(s, z)`. For `BetaRegularized[z, a, b]` with fixed
`0 < z < 1`, the limit is 0 when `a -> Infinity` with `b > 0` fixed, and 1
when `b -> Infinity` with `a > 0` fixed.

```
Limit[GammaRegularized[k, 1], k -> Infinity]         (* 1 *)
Limit[Sum[1/(n - 1)!, {n, 1, k}], k -> Infinity]     (* E *)
Limit[GammaRegularized[k, k], k -> Infinity]         (* 1/2 *)
Limit[Gamma[k, Sqrt[k]]/Gamma[k], k -> Infinity]     (* 1 *)
```

### Parametric powers and the incomplete Gamma at a zero of the base

Substituting the point into `x^p` with a symbolic exponent leaves the husk
`0^p`, which the evaluator does not decide and `Together` treats as an
ordinary factor (`Limit[x^(1 - a)/(a - 1) + c, x -> 0, Direction ->
"FromAbove", Assumptions -> 1 < a < 3]` was `c`). Substitution no longer runs
when such a power's `Re p > 0` is not proved, and any layer's answer that
still holds a `0^p` is refined under the assumptions or discarded (now
`Infinity`). `Gamma[s, g]` at a zero of `g` is expanded as `Gamma[s] -
Sum (-1)^k g^(s+k)/(k! (s+k))` through the first `k` with `Re(s + k) > 0`
proved, since `Gamma[s, 0] = Gamma[s]` holds only for `Re s > 0`. Together
these give `Integrate[(1 - Sin[x]/x)/x^a, {x, 0, Infinity}, Assumptions ->
1 < a < 3 && a != 2]` = `Gamma[-a] Sin[Pi a/2]` (written with `I^a`), which
was `0`.

### ExpIntegralEi at an infinite argument off the real axis (v0.6539)

`Ei(z) = -E1(-z) + I Pi Sign[Im z]` off the real axis, so as `Re z -> -Infinity`
with `Im z` of one sign, `Ei(z) -> I Pi Sign[Im z]`, not 0. The Gruntz
expansion of `Ei` now carries that connection constant, and the
composition layer no longer folds `head[Limit[g]]` for a head whose two
boundary values on a cut reaching infinity are finite and different
(`ExpIntegralEi`, `CosIntegral`, `ArcTanh`) when `g` is not real.

```
Limit[ExpIntegralEi[t - I], t -> -Infinity]                  (* -I Pi *)
Limit[ExpIntegralEi[t - I a], t -> -Infinity, Assumptions -> a > 0]   (* -I Pi *)
```

### ExpIntegralEi / CosIntegral / CoshIntegral at a zero of the argument (v0.6542)

At `g = 0` these heads are `EulerGamma` plus a logarithm plus a convergent
power series in `g`: `Ei[g] = EulerGamma + (Log[g] - Log[1/g])/2 + Sum g^k/(k k!)`
(real on both sides of 0, since Ei is real on the negative axis),
`Ci[g] = EulerGamma + Log[g] + ...`, `Chi[g] = EulerGamma + Log[g] + ...`. A limit
at a zero of `g` substitutes the expansion truncated at two orders and accepts the
result only when both agree. `Series[ExpIntegralEi[x], {x, 0, n}]` with no side
given uses the two-sided log term; `Series` of `ExpIntegralEi[g]` with `g(x0) = 0`
expands that representation.

```
Limit[ExpIntegralEi[y] - Log[-y], y -> 0, Direction -> "FromBelow"]   (* EulerGamma *)
Series[ExpIntegralEi[x], {x, 0, 1}]   (* EulerGamma + (Log[x] - Log[1/x])/2 + x + O[x]^2 *)
```

**Wave 5 (2026-11).** At `Infinity`, `Fibonacci` and `LucasL` of the variable are read in Binet form: `Limit[Fibonacci[n + 1]/Fibonacci[n], n -> Infinity]` is `GoldenRatio`.

### Real jumps and Direction -> Automatic (unreleased: c-c3)

- At a point where a head jumps on the real line (`ArcCot[g]`, `ArcCoth[g]` at `g = 0`,
  `ArcTan[a, b]` at `b = 0, a <= 0`, `Arg[g]` at `g <= 0`) the limit is never read by
  substitution: `Limit[ArcCot[x], x -> 0, Direction -> 1]` is `-Pi/2`, from above `Pi/2`,
  two-sided `Indeterminate`.
- `Direction -> Automatic` is the default (two-sided).

## LaplaceTransform
`LaplaceTransform[f, t, s]` and `LaplaceTransform[f, t, s, Assumptions -> a]`
give the one-sided transform ∫₀^∞ f(t) e^(−st) dt. Attributes: `Protected`.
- Linear, and threads over lists. A term it cannot transform stays as
  `LaplaceTransform[term, t, s]`.
- Factors free of t come out, also of a term that stays held
  (`2 f[t]` → `2 LaplaceTransform[f[t], t, s]`). An exponential factor
  E^(at+b) shifts s → s − a and contributes E^b. A t-free remainder c is c/s.
- `Cosh[u]` and `Sinh[u]`, u linear in t, are written as exponentials, so they
  are shifts; the result is recombined by Simplify.
- A derivative of an undefined function, `Derivative[n][f][t]`, is
  s^n F(s) − s^(n−1) f(0) − … − f^(n−1)(0) with F = `LaplaceTransform[f[t], t, s]`.
- Anything else uses the defining integral, under the assumptions and s > 0. A
  `ConditionalExpression[F, cond]` result gives F, simplified under cond: the
  transform is the function the integral defines on its region of convergence
  (`Sin[b t]` → `b/(b^2 + s^2)` with no assumption on b). If Integrate does not
  close the integral, the transform stays unevaluated.
- The transform integrates from 0-: a delta at the origin counts in full,
  `DiracDelta[a t] h(t)` → h(0)/Abs[a] (`LaplaceTransform[DiracDelta[t], t, s]`
  is 1; the defining integral from 0 would split it and give 1/2).
- Operational rules for an unspecified function f (a head with no
  definitions), around the held F = `LaplaceTransform[f[t], t, s]`:
  - convolution: `Integrate[g1[u] g2[t - u], {u, 0, t}]` → G1(s) G2(s), in
    either order, with constant factors, any dummy variable, and term by term
    over a sum (`(t - u) f[u]` → F/s^2; the running integral
    `Integrate[f[u], {u, 0, t}]` → F/s);
  - `t^n g` → (−1)^n `D[G, {s, n}]`, the held derivative staying inert as in
    the reference (`t f[t]` → `-D[LaplaceTransform[f[t], t, s], s]`);
  - `g/t` → `Integrate[G(K[1]), {K[1], s, Infinity}]`;
  - an exponential shifts the held transform: `E^(a t) f[t]` →
    `LaplaceTransform[f[t], t, -a + s]`;
  - scaling: `f[a t]` → F(s/a)/a, also for a derivative (`f'[2 t]` →
    (s F(s/2)/2 − f(0))/2);
  - a delayed step: `h[t] UnitStep[t - a]` (or `HeavisideTheta`) →
    E^(−a s) L[h(t + a)] when a ≥ 0 is decided (a ≤ 0: the step is 1), for
    any h (`t UnitStep[t - 1]` → `(s^-2 + s^-1)/E^s`).
- Periodic and step functions (`Transforms`LTPeriodic` in
  `src/internal/Transforms.m`): `Floor`, `Ceiling`, `Round`, `IntegerPart`,
  `FractionalPart`, `Mod`, `SawtoothWave`, `SquareWave`, `TriangleWave`, and
  `Abs` / `Sign` / `UnitStep` / `HeavisideTheta` / `Max` / `Min` of `Sin` /
  `Cos`, times polynomials and exponentials. With t = kT + τ over the common
  period T, each piece of the period is integrated and the sum over k is
  closed: a periodic f gives ∫₀ᵀ f e^(−sτ) dτ / (1 − e^(−sT)), a step function
  a series Σ k^m z^k. The result is written in its hyperbolic form when no
  exponential is left over (`t - Floor[t]` → `(2 + s - s Coth[s/2])/(2 s^2)`,
  `SquareWave[t]` → `Tanh[s/4]/s`, `Abs[Sin[t]]` → `Coth[Pi s/2]/(1 + s^2)`),
  else factored (`Floor[t]` → `1/((-1 + E^s) s)`). A sum carrying such a head
  is taken whole (`Ceiling[t] - Floor[t]` → `1/s`). The periods must be
  commensurable and their signs decided (`Mod[t, a]` needs `a > 0`).
  Any affine argument works, and a function of the reduced argument is
  transformed whole (#281): `Sin[t/2 - Floor[t/2]]` →
  `2 (E^(2 s) - Cos[1] - 2 s Sin[1])/((-1 + E^(2 s)) (1 + 4 s^2))` (in its
  hyperbolic form), `Sin[t - Floor[t]]` →
  `(E^s - Cos[1] - s Sin[1])/((-1 + E^s) (1 + s^2))`, `Floor[(t + 1)/2]` →
  `Csch[s]/(2 s)`, `Sin[Mod[t, 3]]`, `E^(t/3 - Floor[t/3])`; a real integrand
  gives a real closed form.
- `Sum[h(k, t), {k, k0, k1}]` is transformed term by term and summed:
  `Sum[(-1)^k UnitStep[t - k], {k, 0, Infinity}]` → `E^s/(s + E^s s)`.
- Not yet closed: `UnitStep[t - a]` with no sign for a, and
  `DiracDelta[t - a]` with no sign for a.

```
LaplaceTransform[Cosh[2 t], t, s]         (* s/(-4 + s^2) *)
LaplaceTransform[f''[t], t, s]            (* -s f[0] + s^2 LaplaceTransform[f[t], t, s] - f'[0] *)
LaplaceTransform[t^n E^(a t), t, s]       (* (-a + s)^(-1 - n) Gamma[1 + n] *)
LaplaceTransform[BesselJ[0, t], t, s]     (* 1/Sqrt[1 + s^2] *)
LaplaceTransform[t^2 E^(3 t), t, s]        (* 2/(-3 + s)^3 *)
LaplaceTransform[E^(-2 t) Cos[t], t, s]    (* (2 + s)/(1 + (2 + s)^2) *)
```

**Limit (Gamma rewrite).** A limit whose expression contains Factorial,
Pochhammer or Binomial of the variable is re-run with those written as Gamma
ratios, which the Stirling/MRV machinery expands:
`Limit[n!/(Sqrt[2 Pi n] (n/E)^n), n -> Infinity] = 1`.

**Wave 5 (2026-11).** A numeric `s` gives the transform's value there (`LaplaceTransform[t^2, t, 3]` is `2/27`); constant factors come out of a held transform (`2 LaplaceTransform[f[t], t, s]`); a running integral `Integrate[g[u], {u, 0, t}]` transforms to `G(s)/s`.

### A numeric s and the region of convergence (unreleased: c-c8)

- At a numeric `s` the transform is the defining integral there: inside the region of
  convergence it is `F(s)`; outside it the transform stays unevaluated
  (`LaplaceTransform[1, t, -1]`); where the region is only bounded sufficiently the
  defining integral at that point decides (`LaplaceTransform[1/(1 + t^2), t, 0] = Pi/2`).

## Residue

**Audit wave 4.** The residue of an expression free of the variable is 0.

Inexact input: for an inexact rational `f` (decimal coefficients) and a point near one of its poles (e.g. `I Sqrt[1.5]`), `f` is rationalised, the denominator is solved exactly, the nearest pole (within 1e-6 relative) is used and the residue is returned as `N[...]`. `Residue[1/(x^2+1.5), {x, I Sqrt[1.5]}]` is `-0.408248 I`, not `0.`.


`Residue[f, {z, z0}]` gives the residue of `f` at the isolated singularity
`z = z0` — the coefficient of `(z - z0)^-1` in the Laurent expansion of `f`
(`src/calculus/residue.c`). Attribute: `Protected`. The numerical counterpart is
[`NResidue`](../builtins/numerical-calculus.md); the symbolic engine here is
exact but needs `f` to admit a Laurent series at `z0`.

**Method.** The residue is read straight out of `Series[f, {z, z0, 0}]`: an
order-0 expansion spans exponent `-1` for most integrands, and its `-1`
coefficient is the residue. When the pole's leading behaviour is carried by an
unknown function (e.g. `f[z]/z^5`), the series engine truncates relative to that
function's depth, so `Residue` raises the expansion order until the `-1`
coefficient is among the explicit terms (bounded, to stay safe at essential
singularities). A fractional-power (Puiseux) expansion, `den > 1`, signals a
**branch point**, where the residue is undefined — the call is left unevaluated;
so does a coefficient that still depends on `z` (the `Log[z]` of
`Residue[Log[z]/z, {z, 0}]`, a logarithmic branch point).

For a **rational** integrand two paths handle an algebraic (radical) pole
location robustly. A *simple* pole short-circuits to `Res = P(z0)/Q'(z0)`
(`P/Q = Together[f]`), computed directly through the evaluator — no Laurent
series at all, so a nested-radical location like `z0 = (-1)^(1/4)` cannot trip
the series inverter. Higher-order poles take the shift form, now built by
expanding the numerator and denominator polynomials *separately*
(`Expand[P(z0+w)] / Expand[Q(z0+w)]`) rather than `Together`-ing the shifted
rational: binomial expansion of `Q(z0+w)` keeps every algebraic coefficient in
the single minimal radical spelling of `z0` (so `((-1)^(1/4))^4 -> -1` still
reduces), usually collapses `Q`'s constant term to a literal `0` (exposing the
pole as a `w`-factor) -- and where it cannot, as at a root of unity `z0 =
(-1)^(1/3)` of `1 + z^2 + z^4` whose constant term stays `1 - (-1)^(1/3) +
(-1)^(2/3)`, the series engine zero-tests the exact leading coefficient (see
`Series`), so the pole is not lost -- and avoids the combinatorial blow-up that a second, `Together`-
introduced spelling (`(-1)^(3/4)` beside `(-1)^(1/4)`) would cause. `P`/`Q` are
coprime, so the `w^-1` coefficient is unchanged. If the shifted series still shows no principal part although
`Q(z0)` is provably 0 (a cancelling constant term that did not reduce to a
literal 0), the call is left unevaluated instead of returning 0. Transcendental /
special-function integrands keep the direct expansion, which uses the engine's
own knowledge of the Laurent series at `z0` (e.g. `Zeta` at `1`).

**Roots of unity.** A higher-order pole at a root of unity is answered in
either spelling, radical or `(-1)^(k/n)`: `Residue[1/(1 + x^2 + x^4)^2, {x,
1/2 + I Sqrt[3]/2}]` is `(-9 - 2 I Sqrt[3])/36` in about 0.2 s (it did not
return before, because `Series`' `Apart` preprocessing ran over the shifted
denominator's `Sqrt[3]` coefficients; see `Series`). An exact residue is
finally tidied by `Simplify` and `Together`, keeping the smaller spelling,
on a tie the one without a compound denominator or with smaller integers:
`(-5 - 5 I Sqrt[3])/72` rather than `180/(-18 - 18 I Sqrt[3])^2`, and
`(18 - I Sqrt[3])/144` rather than `(54 - 3 I Sqrt[3])/432`.

**Self-validation at higher-order poles.** A padded `Series` can return a `-1`
coefficient that is *present but inaccurate*: over an order-`m` pole the regular
cofactor is truncated too early and the principal part drops product-rule cross
terms, while the series still claims validity at that order. This is invisible to
a single read, and it silently corrupted the residue at a **symbolic** higher-order
pole (e.g. `Res[Exp[I z]/(z^2+a^2)^2, I a]` lost its `1/a^3` term). The coefficient
converges once the expansion order reaches `m-1` and is exactly stable thereafter,
so `Residue` now computes it at successive orders and accepts only when two
consecutive orders **agree** — correct for any pole order, at a numeric or symbolic
centre. A separate **dropped-pole guard** covers a concrete odd-denominator
rational power composed directly with a pole (e.g. `z^(1/3)/(1+z^2)^2` at `z = I`),
which made `Series` lose the principal part entirely and return a silent `0`: when
the direct expansion reports an analytic point but the denominator of `Together[f]`
vanishes at `z0`, `Residue` re-expands the shifted integrand `f /. z -> z0 + w`,
where `z^p` becomes an analytic binomial `(z0+w)^p` and the pole sits in `w`.

A **rational function over Q at a rational point** (built from `z`, rational
numbers, `Plus`, `Times` and integer powers, in any unexpanded spelling) skips
all of the above: its expansion runs in exact rational arithmetic, so the
residue is the single `(z - z0)^-1` coefficient of one expansion about `z0`.
For `p(z)/z^k` at `0` that is the `z^(k-1)` coefficient of `p`, at the cost of
one truncated product of `p`'s factors:
`Residue[p/x^3001, {x, 0}]` for `p = (x + 1)^2000 (x^2 + x + 1)^1000 (x^4 + x^3
+ x^2 + x + 1)^500` (a 1427-digit integer) takes about 0.2 s.

```
In[1]:= Residue[1/z, {z, 0}]
Out[1]= 1

In[2]:= Residue[1/z^2, {z, 0}]
Out[2]= 0

In[3]:= Residue[1/Sin[z]^5, {z, 0}]
Out[3]= 3/8

In[4]:= Residue[(z + 1)/(z^2 (z - 2)), {z, 0}]      (* order-2 pole *)
Out[4]= -3/4

In[5]:= Residue[1/(z^2 + 1), {z, I}]                (* complex pole *)
Out[5]= -1/2*I

In[6]:= Residue[x^3/(x^4 - 2), {x, 2^(1/4)}]        (* algebraic pole *)
Out[6]= 1/4

In[7]:= Residue[f[z]/z^5, {z, 0}]                   (* unknown numerator *)
Out[7]= 1/24 Derivative[4][f][0]

In[8]:= Residue[Zeta[z]/(z - 1)^10, {z, 1}]
Out[8]= -1/362880 StieltjesGamma[9]

In[9]:= Residue[1/Sqrt[z], {z, 0}]                  (* branch point *)
Out[9]= Residue[1/Sqrt[z], {z, 0}]
```

Consistency with Cauchy's theorem: for a contour enclosing only the pole,
`NIntegrate[f, {z, ...loop...}]/(2 Pi I)` agrees with `Residue`; e.g.
`Residue[1/Sin[z]^7, {z, 0}]` is `5/16`, matching `NResidue[1/Sin[z]^7, {z, 0}]`
≈ `0.3125`.

**Wave 5 (2026-11).** `Residue[f, {z, Infinity}]` is `-Residue[f(1/w)/w^2, {w, 0}]` (`Residue[z^2/(z - 1), {z, Infinity}]` is -1). An inexact integrand gives an inexact residue (`Residue[1.0/z, {z, 0}]` is `1.`).

## RSolve, RSolveValue (recurrence equations)

`RSolve[eqns, a[n], n]` solves recurrence equations for `a[n]` and returns
`{{a[n] -> expr}}`; `RSolve[eqns, a, n]` returns `{{a -> Function[{n}, expr]}}`;
a list of functions `{a, b, ...}` (or `{a[n], b[n], ...}`) solves a system.
`RSolveValue` returns only the value: the expression, the pure function, or a
list of them for a list of functions. Free constants are `C[1], C[2], ...`
(`GeneratedParameters -> K` renames them). Attributes: `{Protected}` for both,
as the reference (which also has `ReadProtected` on `RSolveValue`, which
Mathilda does not use). The methods are in `src/internal/RSolve.m`, read on the
first call; `src/calculus/rsolve.c` is the entry point. Issue #166.

**Input.** Equations may be a list or an `And`; a chained equation
`a[0] == a[1] == 1` is split into `a[0] == a[1]` and `a[1] == 1`. An equation is
a recurrence when every occurrence of an unknown function has an argument
`n + k` with `k` an integer (so `a[n]`, `a[n + 2]`, `a[n - 1]` mix freely: the
equation is shifted so that its least shift is 0), and an initial condition
when every argument is free of `n` (`a[0] == 2`, `a[1] == a[2]`). Initial
conditions fix the constants (by Solve); inconsistent ones give `{}`.

| class | method | example |
|---|---|---|
| linear, first order, any coefficients | `a(n) = P(n) (C[1] + Sum_{k=j0-1}^{n-1} q(k)/P(k+1))`, `P(n) = Prod_{j=j0}^{n-1} p(j)`, `j0 = 1` or past the last positive integer zero/pole of `p`; the sum term by term, trigonometric terms through exponentials, `Sum x^k/(k+m)!` as `E^x Gamma[N, x]/Gamma[N]` | `RSolve[a[n] == 3 a[n - 1], a, n]` is `{{a -> Function[{n}, 3^(-1 + n) C[1]]}}`; `RSolve[{d[n] == n d[n - 1] + (-1)^n, d[0] == 1}, d[n], n]` is `{{d[n] -> Gamma[1 + n, -1]/E}}` |
| linear, constant coefficients, order >= 2 | characteristic roots `r` with multiplicity `m` give `n^j r^n` (`j < m`); radicals for degree <= 2 factors, `Root` objects for irreducible factors of degree >= 3; a binomial `x^d - c` in the order `r w^k` of its principal root; `x^2 - x - 1` gives `Fibonacci[n]`, `LucasL[n]`. Right sides `Sum P(n) b^n` (trigonometric terms through exponentials, `E^(I Pi x)` as `(-1)^x`, a complex answer written back with Sin/Cos) by undetermined coefficients `n^m Q(n) b^n`; constants fitted to initial values are reduced by RootReduce to one `Root` object each | `RSolve[a[n] == a[n - 1] + 2 a[n - 2], a[n], n]` is `{{a[n] -> (-1)^n C[1] + 2^n C[2]}}`; `RSolve[a[n + 4] == a[n], a[n], n]` is `{{a[n] -> C[1] + I^n C[2] + (-1)^n C[3] + (-I)^n C[4]}}` |
| two terms `a(n + d) = p(n) a(n)`, `p` rational | `y = (c d^(deg))^(n/d) Prod Gamma((n + al)/d)/Prod Gamma((n + be)/d)` normalised by `y(0)`, times `w^n` for the `d`-th roots of unity | `RSolve[a[n + 2] == (n + 1) a[n], a[n], n]` is `{{a[n] -> (2^(n/2) C[1] Gamma[(1 + n)/2])/Sqrt[Pi] + ((-1)^n 2^(n/2) C[2] Gamma[(1 + n)/2])/Sqrt[Pi]}}` |
| linear, polynomial coefficients, order 2 to 5 | the hypergeometric solutions from Petkovsek's Hyper (`Sum`HyperSolutions`, shared with Sum's Zeilberger stage); at order 2 a single one is completed by reduction of order (`y1 Sum Prod`, the d'Alembertian solution); a hypergeometric right side `h` is annihilated by one more order | `RSolve[(n + 2) a[n + 2] - (2 n + 3) a[n + 1] + (n + 1) a[n] == 0, a[n], n]` is `{{a[n] -> C[1] + C[2] HarmonicNumber[n]}}` |
| systems, constant coefficients | the roots of the determinant of the operator matrix give the basis, the coefficient vectors come from linear algebra at consecutive points, and the constants are the initial values (`C[i] = x_i(0)` for a first-order system, the reference's convention); polynomial-exponential right sides by undetermined coefficients | `RSolve[{a[n + 1] == 2 a[n] + b[n], b[n + 1] == a[n] + 2 b[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]` is `{{a[n] -> (1 + 3^n)/2, b[n] -> (-1 + 3^n)/2}}` |
| nonlinear, first order | `a(n + 1) = c a(n)^k`: `c^(1/(1-k)) E^(k^n C[1])` (an initial value takes the principal logarithm: `a[0] == 2` gives `2^2^n`); Chebyshev maps `T_k(a)`: `Cos[k^n C[1]]`; Mobius maps `(al a + be)/(ga a + de)`: the reciprocal when `be = 0`, else `a = u(n+1)/(ga u(n)) - de/ga` with `u` linear of order 2 | `RSolve[a[n + 1] == a[n]/(1 + a[n]), a[n], n]` is `{{a[n] -> 1/(n + C[1])}}` |

**Verification.** Every answer is substituted back before it is returned:
each recurrence's residual must be zero (Together, then the integer-exponent
power rules `(b^k)^n -> b^(k n)`, then PossibleZeroQ; last, Simplify for
integer `n` and real constants, which for a residual linear in the constants
is the same statement and for a nonlinear family is the family over the
reals) and each initial condition must hold. A candidate that fails is
dropped; when no method succeeds the call stays unevaluated, with no message.

**Unevaluated** (the reference answers these): sums with no closed form in
the tree are kept as an inert `Sum[..., {K[1], lo, -1 + n}]` (the reference
writes `a[n + 1] == a[n] + n!` with `Subfactorial`); a d'Alembertian solution
through a zero of the hypergeometric solution (the reference uses `LerchPhi`);
q-difference and divide-and-conquer equations (`a[q n] == 2 a[n]`, `a[2 n] == a[n] + 1`);
Bessel-type recurrences; multivalued maps (`a[n + 1]^2 == a[n]`).
`RSolve` is symbolic: it has no packed-array, NDArray or `Compile` surface.

**Benchmark.** `benchmarks/274-rsolve/`: 192 recurrences in nine categories
against the stored outputs of the reference; see its REPORT.md.

## DSolve (symbolic differential equations)

**Audit wave 6.** `GeneratedParameters -> f` with a non-symbol `f` (`K[# + 1] &`) names the constants `f[1], f[2], ...`: `DSolve[y'[x] == y[x], y[x], x, GeneratedParameters -> (K[#+1]&)]` is `{{y[x] -> E^x K[2]}}`. An inexact coefficient no longer leaves `2.71828^(...)` or `0. + C[1]`: `DSolve[y'[x] == 0.5 y[x], y[x], x]` is `{{y[x] -> E^(0.5 x) C[1]}}`. Sinusoidal forcing gives a real trigonometric answer.


`DSolve[eqn, y, x]` solves an ordinary differential equation for the function
`y` with independent variable `x`, returning a rule list
`{{y -> Function[{x}, ...]}}`. Writing the dependent function applied,
`DSolve[eqn, y[x], x]`, returns the solution as an expression:
`{{y[x] -> ...}}`. Initial/boundary conditions are given as equations at points
(`y[0] == a`, `y'[x0] == b`); the generated constants `C[k]` are then fitted to
them. `GeneratedParameters -> f` renames the constants to `f[k]`. A fitted
solution carrying `UnitStep` / `HeavisideTheta` is expanded and collected on
those steps (no Simplify; kept only when no larger), so an integrating-factor
answer reads step by step: `DSolve[{y'[t] + y[t] == UnitStep[t - 1], y[0] == 0},
y[t], t]` is `(1 - E^(1 - t)) UnitStep[-1 + t]`, not
`(-E UnitStep[-1 + t] + E^t UnitStep[-1 + t])/E^t`.

**Fits at a branch point of the basis (issue #289).** An initial condition
at a point where the general solution's basis is singular is read through its
one-sided limit. `BesselY` and `HankelH` of non-integer order have their
series at a zero of the argument (`Y_p = (J_p Cos[p Pi] - J_{-p})/Sin[p Pi]`).
A singular-part fit equation that the zero tester proves to hold identically
is dropped. At an ordinary point of a linear ODE, a fit made from above must
also meet the conditions from below: a basis complex for `x < 0` is the
solution on one side only. The method then leaves the IVP to the cascade, and
`DSolve[{y''[x] + x^2 y[x] == 0, y[0] == 1, y'[0] == -1}, y[x], x]` is a
`Hypergeometric1F1` form valid on the whole line. It used to be `{}`.

**Explicit local solutions of IVPs (issues #262, #266).** When a method answers
an initial-value problem with an implicit relation `F(x, y[x]) == c`, DSolve
solves the relation for `y[x]`. It returns the explicit body, the local solution
through the initial point, when that body meets every condition exactly and
solves the ODE on both sides of the point. So
`DSolve[{y'[t] == 1/3 Sqrt[1 - y[t]^2], y[0] == 1/5}, y[t], t]` is
`{{y[t] -> Sin[t/3 + ArcSin[1/5]]}}`, and the pendulum
`DSolve[{y''[t] == -Sin[y[t]], y[0] == 0, y'[0] == 1}, y[t], t]` is
`{{y[t] -> 2 JacobiAmplitude[t/2, 4]}}`. A general solution keeps its implicit
first integral, which holds on every branch.

Like `Integrate`, `DSolve` is a **cascade polyalgorithm**: it tries a sequence
of methods, and `DSolve[eqn, y, x, Method -> "<name>"]` dispatches directly to a
single one (strict, no fallback). Each method is also callable as
`DSolve`<Method>[...]`. Its attributes are `Protected` (not
`HoldAll`): with the dependent function undefined the equation and its point
conditions evaluate to formal `Equal[...]` on their own, so an equation held in a
variable is solved rather than declined. The equation list is **flattened**: a
condition list spliced in as one item, `DSolve[{ode, {y[0] == 1, y'[0] == 2}}, y,
x]` (an `ic = {...}` variable), is the same problem as the flat list (since
v0.6160; before, the nested list was dropped and `C[k]` stayed in the answer).
Every returned branch is verified by back-substitution before it is returned.

An **automatic** `DSolve` returns only solutions: never a truncated `SeriesData`
and never a relation that still carries a derivative of the unknown (a first
integral `F(y, y') == C[1]` is a reduction of order, not a solution). Those shapes
come only from an explicitly pinned `Method` (`"PowerSeries"`, `"FrobeniusSeries"`,
`"FirstOrderPowerSeries"`, `"ReducibleFirstIntegral"`); an equation with no closed
form found stays unevaluated, as in Mathematica. A backstop in the dispatcher turns
any such answer from an automatic call into "unevaluated" (it never substitutes a
different answer). A nested `DSolve` -- a method's speculative sub-solve -- runs as
a muted probe region: its diagnostics (`Solve::nongen`, `Integrate::nonelem`) are
neither printed nor seen by an enclosing `Check[]`. So is the `Solve` that fits the
generated constants to the conditions: inverting `ArcCos[C[1] ...] == Pi/4` for
`C[1]` raises `Solve::ifun` inside it, and `Check[DSolve[{y'[x] == 1 - Sin[x + y[x]]/
(Sin[y[x]] Cos[x]), y[Pi/4] == Pi/4}, y, x], $Failed]` returns the solution.

A body is accepted when its residual is zero by `PossibleZeroQ`, or, for a body
carrying a radical, when the residual vanishes at generic **complex** values of the
independent variable and every parameter (`zero_test_decide_complex_generic`): the
real samples of the zero test can lie on the cut of a principal branch, where the
residual reads the jump. The same test overrides the real-grid branch filter for a
first-order explicit branch. A branch-mixed body (valid on a region only) is
zero at some complex points and not others, and stays rejected. So
`DSolve[k y''[x] == (1 + y'[x]^2)^(3/2), y, x]` is the single branch
`C[2] - k Sqrt[2 (x/k + C[1]) - (x/k + C[1])^2]`, right for both signs of `k`.

The fallback that fits conditions one at a time tries every root of each
condition's `Solve` and backtracks: a complete fit is accepted only when every
condition it was fitted to still holds (a root of a condition inverted through a
square root holds only on part of the later constants' range).

Answers are returned with two unconditional identities collapsed when a method
leaves them split across a sum: `c Cos[u]^2 + c Sin[u]^2 → c` and
`c Cosh[u] ± c Sinh[u] → c E^(±u)` (e.g. the system 2.2.42-4175's particular
`−½ E^x Cos[x]^2 − ½ E^x Sin[x]^2` is `−½ E^x`; the implicit 2.2.45-4408 answer
carries `E^(y^2)`, not `Cosh[y^2] + Sinh[y^2]`). An exponential or hyperbolic
function of an argument with a logarithmic term is written as the algebraic
function it is, by the identity `E^(a + q Log[w]) == E^a w^q` (the principal
power, for every complex `w`; `q` a real rational, and a rational `ArcSinh[r]` read
as `Log[r + Sqrt[1 + r^2]]`): the homogeneous `x y' == y + Sqrt[x^2 + y^2]` gives
`(E^(2 C[1]) x^2 - 1)/(2 E^C[1])`, not `x Sinh[C[1] + Log[x]]`, and with `y[3] == 4`
the answer is `(81 - x^2)/18`. The same identity puts an integrating factor
`Exp[Integrate[r, x]]` in algebraic form (then `PowerExpand`, a locally constant
change) before `DSolve`Exact` integrates with it: `y^2 (x y' + y) Sqrt[x^4 + 1] == x`
took > 20 s and declined there, and is now solved in 0.3 s. An initial condition evaluated
at a point off a step's breakpoint reads the step's derivative
`Piecewise[{{Indeterminate, u == 0}}, 0]` as its generic value `0`, so the fitted
constants carry no `Indeterminate` residue.

Methods implemented so far (first-order family; see `docs/notes/DSOLVE_PLAN.md` for the full
roadmap):

| Method | Solves |
|---|---|
| `DSolve`Factorable` | factors the equation as a product in the derivatives (`F1·F2·…==0`) and recurses the cascade on each *differential* factor, unioning the branch bodies (e.g. `(y'-y)(y'+y)==0`). Factors over plain-symbol substitutes under a `PolynomialQ` gate; keeps only factors containing a derivative (the trivial `y==0` factor is dropped). Runs at the front |
| `DSolve`NthAlgebraic` | algebraic of degree ≥ 2 in the top derivative `y^(n)`: `Solve` for `y^(n)`, recurse each branch (a branch free of `y` hits `Quadrature`), union — e.g. `(y')^2 == 4 y → (x+C[1])^2`, `(y')^2 == 2`; plus the degenerate no-derivative case. Runs at the front, so its per-root recursion is **bounded** (per-branch `TimeConstrained`, a wall-clock deadline, and a decline memo): the recursion is a full `DSolve` whose *implicit* results it then discards, which on a quadratic-in-`y'` equation could burn tens of seconds before the specialists downstream were ever reached **Degree 2 (v0.451):** a root's radical has its perfect-square factor pulled out first (`Sqrt[4Y²+4Y²Cot²] → 2Y Sqrt[1+Cot²]` from `FactorSquareFreeList`; for a quadratic `±s√r` and `±√(s²r)` are the same pair of roots), applied only when every rewritten root still annihilates the polynomial — `y'² + 2 y y' Cot x − y² == 0` becomes two linear ODEs. **Implicit second pass `DSolve`NthAlgebraicImplicit`:** when no branch is explicit but every root's sub-solve answered implicitly (`y'² == (y−1)y² → x/2 + ArcTan[Sqrt[y−1]] == C[1]`), the first integrals are stashed and returned late in the cascade, re-verified against the original ODE (`MATHILDA_NO_NA_IMPLICIT`, `MATHILDA_NO_NA_SQRT`) **Binomial separable form `y'^n == A(x) B(y)`:** when the factors of `S = y'^n` split into an `x`-part and a `y`-part and `∫B^(-1/n) dy` does not close (2 s), the `n` first integrals `∫B^(-1/n) dy − ω_k ∫A^(1/n) dx == C[1]` (`ω_k` the `n`-th roots of unity, non-elementary integrals kept as `Inactive[Integrate]`) are built directly from `FactorList` and returned by the slot right after this one (`y'^3 + f[x](y−a)²(y−b)² == 0`, `y'^4 == (y−a)³(y−b)²`; `MATHILDA_NO_NA_BINOMIAL`) |
| `DSolve`Quadrature` | `y^(n)[x] == f(x)` with `f` free of `y` (integrate n times) |
| `DSolve`LinearFirstOrder` | `y'[x] + p(x) y[x] == q(x)` (integrating factor `μ = Exp[∫p]`, general solution `y = μ⁻¹(∫μq dx + C[1])`). For a **distributional / step forcing on an IVP** the indefinite `∫μq` would stay inert and the IC-fit would then corrupt it (substituting `x→0` into the inert `Integrate` on its bound variable → a malformed `Integrate[·,0]` and an answer wrong past the breakpoint), so such a case is routed instead: a **numeric-breakpoint** `UnitStep`/`Piecewise` forcing declines to `DSolve`PiecewiseForcing` (clean `Piecewise`), while a **`DiracDelta` impulse** or a **symbolic-breakpoint** step (`UnitStep[t−a]`, discriminated by a `NumericQ`-after-probe test) first takes the plain integrating-factor form whenever `Integrate` closes `∫μq` (it now does for a step or impulse with a linear argument — the continuous antiderivative `(G(x)−G(a)) UnitStep[x−a]`, the sifted `g(a) HeavisideTheta[x−a]` — a closed form valid across the breakpoint, so the IC-fit is safe: `y'+y==UnitStep[t−a], y(0)==0 → E^(−t)(−UnitStep[−a] + E^a UnitStep[−a] + (E^t−E^a) UnitStep[t−a])`), and only otherwise the **causal definite convolution** `y = μ⁻¹(C[1] + Integrate[μ(s) q(s), {s, 0, x}])` — its definite `DiracDelta` integral sifts to a clean `f(a) HeavisideTheta[x−a]`, and its kernel vanishes at the base point so the IVP fit is well-posed (e.g. `y+y'==DiracDelta[t−5], y(0)=3 → E^(−t)(3 + E⁵ HeavisideTheta[t−5])`). A no-IC general-solution request keeps the plain indefinite form **Non-elementary integrating factor** (general solution only): when `∫p` does not close, the answer keeps it inert — `y' == f[x] + g[x] y → E^Inactive[Integrate][g[x],x] (C[1] + Inactive[Integrate][f[x] E^(−Inactive[Integrate][g[x],x]), x])`, Mathematica's form (§2.2.47-4651); `Inactive` so a re-evaluation never re-runs `Integrate`. The `μq` integrand is handed to `Integrate` in `Together` form when that strictly shrinks it (`(x²+1)y' == 1+x²−y ArcCot[x]`: 11.7 s → 1.9 s). An inverse-hyperbolic integrating factor rationalised to powers keeps only its `x`-dependent factors (μ is defined up to a constant): the leftover `(−2)^(−b/a) a^(b/a)` beside `(a+x)^(b/a)` sent `∫μq` into a ParallelMixedTower spin, so `v' + b v/(x(x+a)) == −c/(x(x+a))` (and through Bernoulli `x(x+a) y' == (b + c y) y`) timed out; now 0.04 s (v0.451, `MATHILDA_NO_LINFAC_CONST`) |
| `DSolve`Bernoulli` | `y'[x] == A(x) y + B(x) y^n`, n≠0,1 (substitution `v=y^(1-n)`). `n` may be any constant — integer, fractional/negative, **or irrational/transcendental** (`Pi`, `Sqrt[3]`): the exponent is read off a single term of `Expand[F − y F_y]` as a per-monomial logarithmic derivative, and `A`,`B` by abstracting `y^n` to a fresh symbol (so `Cancel`/`Plus` need not reduce a `y^Pi` kernel) The linear `v` equation uses the same inert-integrating-factor solver for a general solution (`y' == f[x] y + g[x] y^k`). **`DSolve`BernoulliExpanded` (v0.451):** the same method on `Expand[F]`, for an unexpanded `−y^−m (g y^(m+1) + h y^n)/f` that never shows `y^(n−m)` literally (`f y^m y' + g y^(m+1) + h y^n == 0`). A separate **late** cascade pass rather than a retry: expanding makes every right side quadratic in `y` look Bernoulli (`x' == 3x(5−x)`), and claiming those ahead of the specialists that already close them cost up to 9 s each. `Method -> "Bernoulli"` tries both (`MATHILDA_NO_BERN_EXPAND`) |
| `DSolve`Riccati` | `y'[x] == q0(x) + q1(x) y + q2(x) y^2`, q2≠0 (substitution `y=-u'/(q2 u)` → 2nd-order linear `u'' - (q1+q2'/q2) u' + q0 q2 u == 0`, solved by the scalar cascade) **Particular solution first**: `y_p` is searched among `c x^k` (`k = −2..2`), `c f[x]` for each arbitrary function, and `c K[u]` for the six trig kernels of each trig argument (`c` solved symbolically from the quadratic residual, the candidate kept only on a zero residual); `y_p == 0` when `q0 == 0`. Then `y = y_p + 1/v`, `v' + (q1 + 2q2 y_p) v == −q2`. Solves `x y' == y + (x²−y²) f[x]` (`y_p = x`), `y' + f² == f' + y²` (`y_p = f`), `2y' + 2Csc² == y Csc Sec − y² Sec²` (`y_p = 2Cot`). Skipped when the coefficients already carry a generated `C[k]` (a nested sub-solve). |
| `DSolve`Chini` | `y'[x] == f(x) y^n + g(x) y + h(x)`, n≠0,1,2 — two reductions, tried in order. (a) reducible-to-autonomous (`y = f^(-1/(n-1)) u` → `u' == u^n + B u + C` with B,C constant); **implicit** first integral `{{∫du/(u^n+Bu+C) − x == C[1]}}`, `u = y f^(1/(n-1))`. (b) linear-term removal (`y = e^(∫g) w` → `w' == P w^n + R`); when `R/P == c` is constant this is separable, giving `{{∫dw/(w^n+c) − ∫P dx == C[1]}}`, `w = y e^(-∫g)` — solves e.g. `y' == x E^(2x) y^3 − y − x E^-x` |
| `DSolve`Abel` | `y'[x] == f3 y^3 + f2 y^2 + f1 y + f0` (first kind, f3≠0, f2≠0) — removes the y² term (`z = y + f2/(3 f3)`) to a Chini n=3 equation; same implicit first integral |
| `DSolve`AbelAIR` | `y'[x] == N(x,y)/D(x,y)` with `D = c(x)(P1 y+P0)^k` a single linear y-factor (k∈{1,2}) — the Abel-2nd-kind / rational-in-y forms the polynomial-RHS specialists reject; scaling `u = y/s` (`s = -P0/P1`) makes it separable → **implicit** first integral. A partial Abel Invariant Rational method (the full rational-invariant solvable-class table is deferred); solves e.g. `y'+y == 2x E^-x/(1+E^x y)` |
| `DSolve`Homogeneous` | `y'[x] == F(y/x)` (substitution `y=v x` → separable) |
| `DSolve`Separable` | `y'[x] == g(x) h(y)` (`∫dy/h == ∫g dx + C[1]`). Dividing by `h` drops the constant solutions `h(y) == 0`; for an **IVP** whose regular family provably cannot reach the initial point (`Solve` returns `{}` for the constant — it would have to be infinite) the equilibrium `y == y0` is returned instead: `y' == x²y², y(1)=0 → y → 0`, where the family `1/(C[1]−x³/3)` was previously shipped with its constant unfitted. Keyed on that unsatisfiability rather than on `h(y0) == 0`, which also holds for cases that already fit (`y'==y, y(0)=0`) or are genuinely non-unique (`y'==Sqrt[y], y(0)=0`, where the reference answer is only `x²/4`). The two antiderivatives are attempted under a **shared wall-clock budget per top-level solve** (6 s, spanning the explicit entry and the implicit twin). The split search samples `F` at integer points, so the integrands are not the ones written: a trig kernel with a compound argument becomes a *shifted* kernel with a constant coefficient (`Cos[x−y]/(Sin x Sin y) − 1` yields `Csc[2] Csc[x] Cos[x−2]`), which `Integrate` could search for ~20 s before returning unevaluated. Unbounded, that spent the whole solve at cascade slot 7 on behalf of every method behind it (the mixed-angle shapes that exposed it are now split exactly, below). A timeout is a decline on **both** paths: a *decided* non-elementary integral is an answer the implicit twin keeps, a timed-out one has decided nothing **Structural split first**: when `F` is literally a product of `x`-only and `y`-only factors, `g`/`h` are read off directly (an empty side is `1`: an autonomous `y' == Log[1+y²]` is `g = 1`, `h = F`, not a sampled `g = F(x, 2) = Log[5]`) (the sampled split left unreduced `Csc[4] Sin[4]` constants that defeated the inversion; `y' + Sin[2x] Csc[2y] == 0 → ±½ArcCos[−2C[1]−Cos[2x]]`). **Addition-theorem split:** when `F` is not a product but carries a circular or hyperbolic function of an argument mixing `x` and `y`, the structural split is retried on `Factor[Together[TrigExpand[F]]]` (an identity, so no sampling): `Cos[x−y]/(Sin x Sin y) − 1` is `Cot[x] Cot[y]` and closes as `±ArcCos[E^(−C[1]−Log[Sin[x]])]` in ~0.03 s; `Sinh[x+y]/(Cosh x Sinh y) − 1`, `Sin[x+y] + Sin[x−y]` and the multiple-angle `Cos[x−2y]/(Sin x Sin 2y) − 1` (`Cot[x] Cot[2y]`, implicit) split the same way. Before, the sampled split's integrals carried `Cot[2]`, `Csc[2] Sec[2]`, …; once `Integrate` closed the sampled `1/h` (v0.6788), the explicit inversion failed and the implicit twin answered with those artefacts. An explicit inversion that **removes a root** of `h` is kept only if its residual vanishes for every sampled value of the constant (`p' == Sqrt[1+p²] → Sinh` is kept; `x y' == Sqrt[1−y²] → Sin[Log x + C]` is branch-only and defers to the implicit `ArcSin[y] − Log[x] == C[1]`). **Split screen (v0.451):** a candidate split is numerically pre-screened with every free **parameter** at moderate values as well as `x`, `y` — the exact zero test certifies asymptotic agreement as identity under a symbolic exponent (`x (a + x yⁿ) y' + b y == 0`), which had accepted wrong splits that spent the shared budget and shipped three wrong answers (`MATHILDA_NO_SEP_PARAMCHK`). An antiderivative with ≥ 2 distinct `Log`s in `y`, one wrapping a root of `y`, is not inverted explicitly (Solve reached a degree-16 `Root` in 5 s); the implicit twin answers (`MATHILDA_NO_SEP_LOGRAD`) |
| `DSolve`Exact` | `M + N y' == 0`, exact or via integrating factor `μ(x)`, `μ(y)`, or `μ = x^a y^b` (constant exponents `a,b` from the linear exactness condition `b(M/y) − a(N/x) + (M_y − N_x) == 0`, gated to polynomial `M,N` and accepted only after a symbolic exactness re-check) — solves e.g. `(x y − 2 x) y' == y − y^2 + 3 x^2 y^3` (`μ = x^-2 y^-3`). The potential `F` with `F_x = M`, `F_y = N` is inverted for `y` (`F == C[1]` explicit) only when it is a **rational function of `y`** (Solve then reduces to a terminating polynomial solve); a **radical/transcendental** potential (fractional powers of `y`, e.g. `6 x^(3/2) y^(4/3) − 10 x^(6/5) y^(3/2)`) is returned as the **implicit** first integral `{{F(x, y[x]) == C[1]}}` (verified by the implicit-function rule `y' == −M/N`), matching Maple/Mathematica **`μ(u)` (v0.451):** a factor depending on one combination `u ∈ {x+y, x−y, xy, x²+y², x²−y²}` (Kamke/Murphy test: `(M_y − N_x)/(u_x N − u_y M)` a function of `u` alone, decided by the vanishing Jacobian), for **algebraic** `M`, `N` and an **algebraic** factor only (`∫φ du` free of ArcTan/RootSum/…), never for a homogeneous equation (which `DSolve`Homogeneous` owns — `μ(y/x)` exists for all of them), with the follow-on potential integrals under a shared 2 s bound: `(x² + y² + x) y' == y → y − ArcTan[x/y] == C[1]` (`μ = 1/(x²+y²)`), and five 2nd-type Abel rationals of §2.2.52/53. This is the separate **late** pass **`DSolve`ExactMuU`** (explicit, then implicit): its relation is often implicit where a specialist closes explicitly (`p' == (x+p)²` gives `ArcTan[x+p] − x == C[1]`, where `p = −x − Tan[…]` follows, and the reduction of `y'' == (x+y')²` needs the explicit one). `Method -> "Exact"` tries it after the classical factors (`MATHILDA_NO_EXACT_MU_U`) |
| `DSolve`Clairaut` | `y == x y' + f(y')` (general lines + singular envelope). The residual need only be **polynomial** in `y`, not linear: a Clairaut equation written nonlinearly — `(y − x y')² == 1 + (y')²`, whose roots `y = x p ± Sqrt[1+p²]` are two Clairaut equations — is solved for `y` first and each root run through the same `d/dx Yexpr == p` test. That family was previously unreachable: this method declined on the nonlinearity and `SolvableForY` discards it deliberately (for a Clairaut equation its denominator `p − G_x` vanishes). A **transcendental** spelling is recognised structurally: with `y = x p + w` the residual must become free of `x`, `F(w, p) == 0`; each root `w(p)` of that (a periodic `ConditionalExpression` root contributes its representative) gives the lines `y = C[1] x + w(C[1])` — `(1 + y'²) Sin[x y' − y]² == 1` (`MATHILDA_NO_CLAIRAUT_SHIFT`) |
| `DSolve`Lagrange` | `y == x φ(y') + ψ(y')`, φ(y')≠y' (d'Alembert) — **parametric** general solution `{{x->Function[{t},X(t)], y->Function[{t},Y(t)]}}`, `t=y'`, `X` from the associated linear ODE |
| `DSolve`SolvableForY` | the **"dp" differentiation method** (Maple's `dp`), the general form of which `DSolve`Lagrange` is the linear special case. For an ODE `F(x,y,y')==0` that is **polynomial in `y`** (`PolynomialQ` gate) but not caught by an earlier specialist, isolate `y = G(x,p)` (`p=y'`), differentiate w.r.t. `x` (`p = G_x + G_p p'`), and recurse the cascade on the induced first-order ODE `dx/dp = G_p/(p − G_x)` for `x = X(p,C)`; the general solution is **parametric** `{{x->Function[{p},X], y->Function[{p},G(X,p)]}}`, back-substitution verified. Solves the 12000.org `y=_G(x,y')` class, e.g. `x^(n-1)(y')^n − n x y' + y == 0` (`y = n x y' − x^(n-1)(y')^n` is not affine in `x`, so Lagrange declines). Declines the Clairaut/singular case `p − G_x == 0` (owned earlier), a `G` free of `p`, and a `Root[…]`/implicit solve branch. Runs late in the first-order cascade (after every named specialist, before the Lie backstop); bounded (`TimeConstrained` sub-solves + wall-clock deadline + re-entry guard + decline memo); declines an IVP (parametric fitting is future) **Implicit elimination `DSolve`SolvableForYImplicit` (v0.451):** when the induced `x(p)` ODE solves only implicitly, `Φ(p, x) == C` (`y'² == x² + y`: `y = p² − x²` gives a homogeneous `dx/dp`), and the ODE has a single `y`-root, the slope is eliminated through each explicit root `p_k(x, y)`, giving one verified `Φ(p_k(x, y[x]), x) == C[1]` per root (Maple's dp answer). Not below the first nesting level (`g_dsolve_depth > 2` declines): two levels deep its recursion spent the budget of every method above it (`MATHILDA_NO_SFY_IMPLICIT`) |
| `DSolve`SolvableForX` | the `x`-mirror of `DSolve`SolvableForY`: isolate `x = H(y,p)` (`dx/dy = 1/p`) and recurse on `dy/dp = H_p/(1/p − H_y)` for `y = Y(p,C)`, then `x = H(Y,p)`. **Pinned-only** (opt-in, not in the automatic cascade — its automatic corpus yield is ~0 while a degree-1-in-`x` form with a cubic-denominator induced ODE produces a transcendental branch whose back-substitution verify is slow), matching `FirstOrderPowerSeries` / `EigenvalueProblem`. Solves e.g. `x − y y' − (y')^2 == 0`. **Automatic slot (gated):** one root `x = H(y,p)` whose induced `y(p)` ODE is **linear or Bernoulli** runs after `SolvableForY` (top level only) — the `x`-analogue of Lagrange, e.g. `y² y'³ − x y' + y == 0` (`MATHILDA_NO_SFX_LINEAR`) |
| `DSolve`ParametricQuadrature` | a first-order ODE with `x` **or** `y` missing that no method could solve for `y'`: `F(x, y') == 0` or `F(y, y') == 0`. The curve `F(u, p) == 0` is parametrised by isolating the present variable `u` after `p = t`, `t u`, `t + u` or `t − u` (Maple `_quadrature`), each closed-form root screened numerically with the parameters sampled, and the missing coordinate is one quadrature: `x = U(t), y = ∫P(t) U'(t) dt + C[1]` (y-free) or `y = U(t), x = ∫U'(t)/P(t) dt + C[1]` (x-free) — **parametric** `{{x -> Function[{t}, X], y -> Function[{t}, Y]}}`, verified by the parametric substrate. `Sin[y'] + y' == x → {x = t + Sin[t], y = t²/2 + Cos[t] + t Sin[t] + C[1]}`; `y'³ − a x y' + x³ == 0` (via `p = t x`); `E^(y'−y) − y'² + 1 == 0`. Not recursive; top level only; runs before `SolvableForY` and defers to `NthAlgebraicImplicit` when every `y'`-root has a first integral (`MATHILDA_NO_PARAMQUAD`) |
| `DSolve`InverseOrientation` | a first-order ODE `y' == F(x,y)` no specialist solves in the `y(x)` orientation, retried in the `x(y)` orientation: the reciprocal `dx/dy == 1/F` is often a class the cascade already handles (`y' == 1/(x y + x^3 y^3)` inverts to the Bernoulli `x'[y] == x y + x^3 y^3`). Solves for `y'`, swaps `x`↔`y` + reciprocates, recurses the cascade, isolates the constant (`Solve[x == h, C[1]] → Φ(x,y)`) and returns the implicit `Φ(x,y) == C[1]`, verified by the implicit-function rule against the original `y'` (so a mis-inversion only fails verify, never ships wrong). Runs **last** among the first-order backstops, **top-level only** (it recurses the whole engine), re-entry guarded, probe messages suppressed; `MATHILDA_NO_INVERSE` disables it |
| `DSolve`HomogeneousG` | Maple's **homogeneous class G** (isobaric) first-order ODE `F(x, y, y') == 0` with `F(λx, λᵏy, λ^(k−1)y') == λʷF` (v0.451). The weights solve the Euler identity `x F_x − p F_p + k(y F_y + p F_p) == w F` at exact rational sample points (`x = y = 1` first, so a symbolic exponent stays tractable: `x (a + x yⁿ) y' + b y == 0` gives `k = −1/n`) and are then checked identically; `y = xᵏ u`, `t = Log x` turns the unsplit equation into an **autonomous** ODE `F̃(u, u'(t)) == 0`, recursed and mapped back (`y'² + x y² y' + y³ == 0`, `k = −2`; the quadratic is never split into radical branches). Explicit answer `y = xᵏ u(Log x)` when every branch is explicit, otherwise **`DSolve`HomogeneousGImplicit`** returns one verified first integral per branch. Gated to equations algebraic in `x`, `y`, `y'` (no transcendental kernel has a scaling weight); `k == 1` is left to `DSolve`Homogeneous`; a family carrying an inert `Integrate` is declined (the back-map would rewrite its variable slot). Late in the first-order cascade, top-level only, re-entry guarded; `MATHILDA_NO_HOMOG_G` |
| `DSolve`LinearConstantCoefficients` | `a_n y^(n)+…+a_0 y == g(x)` (char. polynomial + variation of parameters). For a forcing the indefinite VoP integral cannot close — an **arbitrary function `f(x)`** or a **`DiracDelta` impulse** — it emits the causal Green's-function convolution `Integrate[Σ_i y_i(x) cof_i(s) g(s)/(a_n W(s)), {s,0,x}]`; the kernel vanishes on the diagonal so a zero-IC IVP fits its constants to 0. A resonant cos/sin forcing closes to the clean `x Sin[w x]`; a `DiracDelta[x−a]` forcing sifts to a `HeavisideTheta[x−a]` impulse response (e.g. `x''+4x==DiracDelta[x]`, `x(0)=x'(0)=0` → `½ Sin[2x] HeavisideTheta[x]`). A step / pulse forcing (`k(UnitStep[t−3/2]−UnitStep[t−5/2])`) is never read as homogeneous (the numeric zero test sees only its zero samples — that shipped `u == 0` for 2.2.16-1503), and an IVP whose VoP keeps an *indefinite* `Integrate` declines rather than fit through it (the fit would capture its bound variable). Since v0.6502 the shared fit is itself safe for every method: it rebases each indefinite `Integrate[g(x), x]` at the condition point (`Integrate[g(K), {K, x0, x}]`) before evaluating there, so `y''+4y==f[t], y(0)=y'(0)=0` gives the Duhamel convolution `E^(2 I t) Integrate[(-I/4) E^(-2 I K) f[K], {K, 0, t}] + …` With decimal coefficients a root is accepted when `|p(r)| <= 1e-9 * Σ|term_k(r)|` (rounding residue such as `2.2e-16` is not nonzero), so `y''+1.3066666666666666 y==0` keeps its Cos/Sin basis (#171). A symbolic root pair `±r` with `r^2` superficially negative is an oscillator: `y''==-k/m y` gives `C[1] Cos[(Sqrt[k] t)/Sqrt[m]] + C[2] Sin[(Sqrt[k] t)/Sqrt[m]]`, not `E^(±Sqrt[-k m] t/m)`, with frequency `PowerExpand[Sqrt[-r^2]]` (declined when that is visibly complex, e.g. `y''''==-k y`); a conjugate pair uses the positive frequency, so `y''==-y` gives `C[1] Cos[t] + C[2] Sin[t]` (#189) |
| `DSolve`UndeterminedCoefficients` | tidy particular for a constant-coefficient linear ODE with UC forcing `g` (polynomial · exp · sin/cos, and sums), by superposition over `Expand[g]` with the ansatz `x^s Exp[a x](Cos[b x] Σ A_k x^k + Sin[b x] Σ B_k x^k)`; the resonance shift `s` is found by incrementing until the coefficient system solves (e.g. `y''-y==E^x → …+½ x E^x`). Runs before `LinearConstantCoefficients`, which stays the variation-of-parameters fallback for any other forcing Each forcing term is first screened structurally (product of x-free factors, `x^k`, `E^(affine)`, `Sin/Cos[affine]`); any other term declines at once instead of spinning in the ansatz solve (`y''−2y'+y == E^(2x)/(1+E^x)²`: >15 s → instant via `LinearConstantCoefficients`). A jump function is not a constant: `UnitStep[t−a]` (classical derivative zero off `a`) once passed the `x`-free screen and returned the discontinuous non-solution `y_p = UnitStep[t−a]` for `y''+y==UnitStep[t−a]`; it now declines to `LinearConstantCoefficients`, whose closing VoP integrals give `(1 − Cos[t−a]) UnitStep[t−a]`. |
| `DSolve`PiecewiseForcing` | linear ODE **IVP** with **piecewise / step / Heaviside** forcing (`Piecewise[…]`, `UnitStep[…]`), by **interval continuation** — no `LaplaceTransform` needed. Normalize the forcing's finite breakpoints `t0<b1<…<bm`; solve interval 0 with the given ICs (recursing the cascade), read off the `C^(n-1)` continuity data `y,…,y^(n-1)` at each breakpoint as the next interval's ICs, and assemble a back-substitution-verified `Piecewise` (Mathematica's own form). E.g. `y''+4y==Piecewise[{{1,0<=t<Pi}},0], y(0)=1,y'(0)=0 → Piecewise[{{1/4+3/4 Cos[2t], t<Pi},{Cos[2t], t>=Pi}},0]`. Runs before `UndeterminedCoefficients`/`LinearConstantCoefficients` (whose VoP would leave an inert `Integrate[UnitStep[…]·Cos,t]`), gated to step-forced linear IVPs; carries its own per-interval + per-IC numeric verify |
| `DSolve`EulerCauchy` | equidimensional `a_n (x−b)^n y^(n)+…+a_0 y == g(x)` about any constant centre `b` (detected as `b = x − n c_n/c_n'`), via the indicial polynomial (trial `(x−b)^r`). Real roots take the homogeneous `(x−b)^r` basis plus variation of parameters in `x` (keeps special-function forcing such as `∫e^x/x dx → ExpIntegralEi`); complex roots reduce to a constant-coefficient ODE by `(x−b)=e^t` and map back by `t→Log[x−b]` (hang-free particular solution, no trig-of-`Log` products) |
| `DSolve`ExactODE` | order ≥ 2 that is a total derivative `L[y] == d/dx(M[y])`: integrate once to the first integral `M[y] == ∫g dx + C[k]` and recurse into the scalar cascade on the order-(n−1) equation. **Linear** `L` by coefficient matching (exactness `Σ(-1)^k a_k^(k) == 0`, tested as `a_0 == b_0'`). **Nonlinear** `L` by peeling the total derivative over the jet variables `j_k = y^(k)`: since `dF/dx = F_x + Σ F_{j_k} j_{k+1}`, `∂L/∂j_n` integrates in `j_{n-1}` to recover `F`'s top-jet dependence, and subtracting that piece's total derivative leaves a shorter expression for the same step — so peeling `k = n … 1` either exhausts `L` or leaves a remainder still carrying a derivative, which PROVES non-exactness; one exact `dF/dx == L` comparison is the acceptance certificate. Solves e.g. `2 y y''' + 2(y+3y')y'' + 2 y'^2 == Sin[x]` (its first integral `2 y y'' + 2 y y' + 2 y'^2` is `(y²)'' + (y²)'`). The nonlinear path occupies its own **late** cascade slot (after the nonlinear-2nd-order specialists, before the series fallbacks) and is **general-solution only**, both for the same reason: it is a general backstop that claims any equation whose left side happens to be a total derivative, so from the linear path's early slot it preempted methods that answer the same equations directly — `y y''' == y' y''` reached the identical answer in 9.96 s against `AutonomousReduction`'s 0.08 s, and for an IVP `AutonomousReduction` fits the reduction's constants from the point conditions and answers better. From the late slot it can only turn a decline into an answer. Pinning `DSolve`ExactODE` tries both paths, so the pinned method stays complete. The first-integral constant is a private plain symbol (a `C[k]` there drives the reduced engine into the DiffUnderInt escalation), carried **one name per nesting level** and renamed to one past the sub-solve's own largest `C[k]` — with a single shared name a *doubly*-exact equation merged two constants into one and returned an incomplete general solution, whose residual is still exactly zero A reduced sub-solve that leaves a **non-elementary quadrature** is now returned (the first-integral constant is split out of each inert integrand before the rename, so no `C[k]` enters an integral): `y''+Sin[x]y'+Cos[x]y==0 → E^Cos[x](C[1] + C[2] Integrate[E^−Cos[x], x])` (§2.2.46-4595). (The old decline sent such equations to a series fallback M68 removed.) |
| `DSolve`SpecialFunctionForm` | 2nd-order forms → **Legendre / associated Legendre** (`(1-x²)y''−2x y'+(ν(ν+1)−μ²/(1-x²))y==0` → `LegendreP[ν,(μ,)x]`, `LegendreQ[ν,(μ,)x]`, e.g. `(1-x²)y''−2x y'+(15/4)y==0 → LegendreP[3/2,x]`, `LegendreQ[3/2,x]`), Airy (`y''==(Ax+B)y`), Bessel / modified Bessel, the **Bessel-reducible pure-power potential** `y'' + A xᵐ y == 0` (`m` numeric OR **symbolic**, ≠ 0, −2) → `Sqrt[x] Z_{1/(m+2)}((2√A/(m+2)) x^{(m+2)/2})` with `Z = J/Y` (e.g. `y''−x⁴y==0 → Sqrt[x](C[1] BesselI[1/6, x³/3] + C[2] BesselK[1/6, x³/3])`; a symbolic `m` — e.g. `y''+x^n y==0` — previously fell to the series fallback and now returns the closed Bessel form), the **two-term power potential** `y'' + (α x^{2c} + β x^{c-1}) y == 0` — NOT Bessel but confluent: under `ξ = x^{c+1}` it becomes a Coulomb equation, solved by `x^{(1-d)/2} WhittakerM[κ, ±μ, z]` (`d = c+1`, `μ = 1/(2d)`, `κ = β/(2 d √(-α))`, `z = (2√(-α)/d) x^d`) emitted as the verifiable `Exp[-z/2] z^{1/2±μ} Hypergeometric1F1[1/2±μ-κ, 1±2μ, z]` (its `y'`-carrying siblings `y''+a xⁿ y'+b x^{n-1} y==0` reach it through the Liouville normal-form pre-pass; both numeric self-verified), the **exponential-argument Bessel** `y'' + A e^{λx} y == 0 → Z_0((2√\|A\|/λ) e^{λx/2})` (e.g. `y''−e^{5x}y==0 → BesselI[0,(2/5)e^{5x/2}]`, `BesselK[0,·]`), the **normal-form Bessel** `y'' + (A + B/x²) y == 0 → Sqrt[x] Z_{√(1/4−B)}(√\|A\| x)`, Kummer confluent hypergeometric (`x y''+(b−s x)y'−a s y==0` → `Hypergeometric1F1[a,b,s x]`; for an **integer `b`** the dependent second `₁F₁` is replaced by Tricomi's `HypergeometricU[a,b,s x]` — Mathematica's basis — e.g. `x y''+(1−x)y'+k y==0 → C[1] ₁F₁[−k,1,x] + C[2] HypergeometricU[−k,1,x]` for symbolic `k`; in the **degenerate** case where the `₁F₁` solution is a polynomial — `b ≥ 1, a = −n`, or `b ≤ 0, a−b+1 = −n` — `U` is a constant multiple of it (`U[−n,b,z] = (−1)ⁿ(b)ₙ ₁F₁[−n,b,z]`), so the independent partner is instead the logarithmic solution `p(z) ExpIntegralEi[z] + E^z R(z)` (`p` the polynomial, `R` a Laurent polynomial from a two-term coefficient recurrence; times `z^(1−b)` when `b ≤ 0`), e.g. Laguerre `x y''+(1−x)y'+2y==0 → C[1](1−2x+x²/2) + C[2](E^x(3/2−x/2) + ExpIntegralEi[x](1−2x+x²/2))`) and Gauss hypergeometric (`x(1-x) y''+(c-(a+b+1)x)y'-a b y==0` → `Hypergeometric2F1`); the hypergeometric second solution is emitted whenever the exponent parameter (`b` resp. `c`) is not a **provable integer** — including a symbolic parameter (e.g. symbolic `a,b,c` give both `Hypergeometric2F1` solutions). Any rational-coefficient equation with two finite regular singular points `{x1,x2}` off `{0,1}` is mapped affinely onto `x(1-x)` and its local exponents pulled out via `Y = s^r0 (1-s)^r1 F`, reaching **`Hypergeometric2F1`** for **Gegenbauer / Jacobi / associated Legendre at symbolic degree/order** (numeric self-verified; ordinary Legendre keeps `LegendreP`). An equation carrying a `y'` term is also tried through its **Liouville normal form** `z''=r z` against the Airy/Bessel recognisers; the recovery factor `μ = Exp[−∫P/2]` is distributed over the basis terms so it cancels against their own powers (2.2.41-4009 `x²y''+x(1−x)y'−7y==0 → C[1] x^√7 ₁F₁[√7, 1+2√7, x] + C[2] x^−√7 ₁F₁[−√7, 1−2√7, x]`, not `E^(x/2)/√x (…)`). **Confluent / Whittaker** (y'-free `P==0` surface): a `y''+Q y==0` whose `Q` has ONE finite regular singular point (a double pole) and a rank-1 irregular point at infinity (`Q → b2 ≠ 0`) is Whittaker's equation, emitted as `Exp[-z/2] z^(1/2±μ) Hypergeometric1F1[1/2±μ-κ, 1±2μ, z]` (`z=2√(-b2)(x-x0)`, `μ=√(1/4-b0)`, `κ=b1/(2√(-b2))`; e.g. `x²y''+(c x²+b x+a)y==0`), self-verified against the reduced equation and declining when `2μ` is an integer (dependent partners). The `P≠0` confluent family (with a recovery factor) is future work. **General Bessel** (M60): a two-term potential `Q = A x^m + B x^(-2)` gives `Sqrt[x] Z_ν(κ x^((m+2)/2))` with `ν = Sqrt[1−4B]/(m+2)`, `κ = 2 Sqrt[A]/(m+2)`, `Z = BesselJ/BesselY` — a strict generalisation of the single-power row (`B == 0` gives the same `ν = 1/(m+2)`) that also reaches the inverse-power pair `{-1,-2}` the Whittaker condition `P_big − 2 P_sm == 2` misses (`y'' + (1/x + 1/x²) y == 0 → Sqrt[x] Z_{I Sqrt[3]}(2 Sqrt[x])`, the order-2 right factor `OperatorFactor`'s adjoint peel hands back on 2.1.2-294). A complex `ν` is admissible — BesselJ/Y numericize there, so the numeric self-verify gate stays genuine |
| `DSolve`SpecialFunctionTransform` | LATE slot (after `Kovacic`/`ChangeOfVariable`, before `VariationOfParameters`): a homogeneous 2nd-order linear ODE with rational coefficients that reaches a confluent / hypergeometric row only after a change of variables. (1) **Linear coefficients** `(a2 x+b2)y''+(a1 x+b1)y'+(a0 x+b0)y==0` (Laplace / Kummer class): shift the single finite singular point to the origin, `y = E^(λ t) w` with `λ²+Aλ+C==0`, giving Kummer in `z = √(A²−4C) t` → `Hypergeometric1F1`/`HypergeometricU` (a **symbolic** `b` is allowed, basis `{₁F₁, U}`), or Bessel `t^((1−B)/2) Z_(B−1)(2√(K t))` at a double root; e.g. `(x+a)y''+(b1 x+a1)y'+(b2 x+a2)y==0`, `(x+a)y+x y''==0`. (2) The Liouville normal form read by the Whittaker row with the **degenerate** `2μ ∈ ℤ` admitted (`HypergeometricU` partner). (3) **Quadratic argument**: a normal form even about a centre `x0` (its single pole, or the vertex of a polynomial potential) read in `z = (x−x0)²` (Liouville transformation with its Schwarzian term `3/(16 z²)`): Weber `y''+(c x²+b x+a)y==0`, Hermite-type `y''+(b x+a)y'+c y==0`, and `x²y''+x y'−(c²x⁴+b²x²+a²)y==0` (Whittaker in `x²`). (4) The two-finite-singular-point affine→Gauss row with **both orientations** tried, so the point whose exponent difference is non-integer is the expansion point (`4t²(1−t)Y''+t(2−6t)Y'−a(a+1)Y==0`, exponents `{0,0}` at `t=1`). Every answer is numerically back-substituted into the original equation with the parameters sampled. `MATHILDA_NO_SF_TRANSFORM` disables it. |
| `DSolve`RiemannP` | LATE slot (right after `SpecialFunctionTransform`): a homogeneous 2nd-order linear ODE with rational coefficients whose singular points on the Riemann sphere are **exactly three regular singular points** — the roots of the squarefree part of the coefficient denominators (linear and quadratic factors: rational, symbolic, or radical such as `±I/√a`; a factor of degree ≥ 3 declines) plus `Infinity` when it is singular (it is ordinary iff `P = 2/x + O(x⁻²)`, `Q = O(x⁻⁴)`; two finite points with an ordinary `Infinity` take `Infinity` as the third point with exponents `{0, 1}`). The local data come from L'Hôpital at each root (`(x−r)P → N(r)/D'(r)`), so no cancellation over the root's field is needed; any irregular point declines. Riemann's equation has no accessory parameter, so a Möbius map `a→0, b→∞, c→1` and the exponent shift give `y = (x−a)^α (x−c)^γ (x−b)^(−α−γ) Hypergeometric2F1[α+β+γ, α+β'+γ, 1+α−α', z]`, `z = (x−a)(c−b)/((x−b)(c−a))` (factors at `Infinity` dropped), with the `α ↔ α'` partner; the point sent to 0 must have a non-integer exponent difference (all six assignments tried). With two finite points and `Infinity`, products of powers `(x−x1)^r (x−x2)^s` (`r`, `s` exponents there and `−(r+s)` one at `Infinity` — a Möbius image of Euler's equation) are written directly, a double exponent taking the `Log[(x−x1)/(x−x2)]` partner. **Logarithmic case** (every usable difference an integer): a terminating — hence elementary — `2F1` solution (both choices of `γ`, the second being Euler's transform) seeds a reduction of order through `KnownSolutionReduction`'s builder and verifier; left to `KnownSolutionReduction` itself when the equation has a monomial solution. **Degenerate sphere**: the Liouville normal form `w''+q w==0` with `q` constant or `c/(x−x0)²` gives `y = μ E^(±√−q x)` / `μ (x−x0)^ρ`. Examples: `(x−a)²(x−b)² y'' == k² y`, `b y + (x−a)² x² y''==0`, `(x²+1)y''+x y'+a² y==0` (points `±I`), `(c x²+b x+a)² y''+A y==0`, `x(1−x)²y''==2y` (logarithmic). Every candidate is gated numerically at **complex** sample points (off every branch cut of the powers and of `2F1`), relative to the size of the residual's terms, 20 digits, parameters instantiated. Not recursive; `MATHILDA_NO_RIEMANNP` disables it. |
| `DSolve`RationalSubstitution` | LATE slot (after `RiemannP`): a homogeneous 2nd-order linear ODE solved through a rational change of the independent variable, the transformed equation (denominators cleared) handed to `SpecialFunctionForm`, `RiemannP`, `SpecialFunctionTransform`, then the whole cascade. (1) **Power argument** `t = x^k` when `x P` and `x² Q` are rational in `x^k` — `k` symbolic (read off a power `x^k` in the coefficients) or `2, 3, 4`: `Y'' + (k−1+u)/(k t) Y' + v/(k² t²) Y == 0` (`u = xP`, `v = x²Q`); an equation symmetric under `x → −x` folds its points `0, ±x1, ∞` onto three, and `(a2+b2 x^k)y + x(a1+b1 x^k)y' + x²(a0+b0 x^k)y'' == 0` becomes Gauss in `t`. (2) **Inversion** `x = x0 + 1/t` at a finite irregular singular point (a pole of `P` of order ≥ 2 or of `Q` of order ≥ 3), moving it to `Infinity` where the confluent rows live: `x³y''+2x y'−y==0 → t Y''+(2−2t)Y'−Y==0` (Kummer), `(b x+a)⁴y''+y==0`. The answer is composed with `t = g(x)` (`PowerExpand`-ed, the raw form as fallback) and gated at complex points on the ORIGINAL equation. Recursive: top-level only, re-entry guard (TimeConstrained-unwind registered), 6 s deadline over all candidates (≤ 3 s per sub-solve), per-top-level decline memo; `MATHILDA_NO_RATSUBST` disables it. |
| `DSolve`Kovacic` | 2nd-order linear `y'' + P y' + Q y == 0` → Liouvillian solutions via the reduced form `z'' == r z`: **Case 1** (rational `ω`, `z == P Exp[∫ω]`) as the *full* classical algorithm — `ω = s(∞)[√r]_∞ + Σ_c(s(c)[√r]_c + α_c^{s(c)}/(x−c))` with the local `[√r]_c` (even-order poles ≥ 4 supported) and, when `r` grows at ∞ (`O(∞) = degd−degn ≤ 0`), the non-constant polynomial part `[√r]_∞`; degree bound `d = α_∞^{s(∞)} − Σ_c α_c^{s(c)}`, monic `P` solving `P''+2ωP'+(ω'+ω²−r)P==0`. Prefers two independent `P·Exp` families directly (e.g. `y''−(x²+3/(4x²))y==0 → x^(−1/2)(C[1]e^{−x²/2}+C[2]e^{x²/2})`), else reduction of order; solves the **Legendre / Chebyshev / Gegenbauer / Jacobi** family and completely-reducible higher-pole / growth-at-∞ equations in elementary form. A denominator-degree gate declines high-degree `r` up front (no unbounded Factor/Solve), and a reduction-of-order integral in a hang-prone special function (`Erf`/`Erfi`/…) is declined rather than Simplify'd. **Case 2** (degree-2 algebraic, numeric-verified; skipped when a denominator factor is degree ≥ 2, to avoid a σ-solve blow-up); declines otherwise (non-elementary 2nd solution, or Case 3). An **inhomogeneous** equation `y''+Py'+Qy == g(x)` is closed by variation of parameters over the recovered fundamental set — first **de-obfuscated** (`Exp[c Log u]→uᶜ`, radicands split via `FactorList`, `PowerExpand`, so e.g. the Legendre-type `(x²−1)y''−2xy'+2y == x²−1`'s hidden `{x, (x−1)²}` basis surfaces and the VoP integral closes) — then re-verified numerically |
| `DSolve`SymmetricSquare` | homogeneous linear of order 3 whose solution space is the **symmetric square** of a 2nd-order equation: depress `y'''+p2 y''+p1 y'+p0 y==0` to `w'''+P1 w'+P0 w==0` (closed-form `P1 = p1−p2²/3−p2'`, `P0 = p0−p1 p2/3+2p2³/27−p2''/3`), test the signature `P0 == P1'/2`, solve the underlying `u'' + (P1/4) u == 0` (Airy/Bessel/…), and return `C1 u1² + C2 u1 u2 + C3 u2²` times the depression factor. Runs before `OperatorFactor`. E.g. `y'''−4(x+2)y'−2y==0 → AiryAi[2+x]²`, `AiryAi[2+x]AiryBi[2+x]`, `AiryBi[2+x]²`; the Bessel case gives Bessel products. The answer's power exponents are expanded and the depression factor distributed, so `(1−a²)x y'+3x²y''+x³y'''==0` gives `x^a C[1] + C[2] + C[3]/x^a`, not `(x^(2(1/2+a/2)) C[1] + …)/x` (v0.6160) |
| `DSolve`GeneralizedAiry` | linear of order n ≥ 3 that becomes the **pure-power potential** `u^(n) == A x^m u` after the depression `y = w u`, `w = Exp[−∫c_{n−1}/n]` (the higher-order analogue of Airy's equation). Fundamental set `x^j HypergeometricPFQ[{}, {1 + (j−i)/p : i ≠ j}, A x^p/p^n]` for `j = 0..n−1`, `p = m + n`; e.g. `y''' == x y → ₀F₂({}, {1/2, 3/4}, x⁴/64)` and its `x`, `x²` partners, and `x y''' + 3 y'' == A x² y` through the gauge `w = 1/x`. `A` and `m` may be **symbolic** (`y''' == a x^b y`). Forcing is added by variation of parameters. Declines `p == 0` (the Euler case), a lower parameter that is a non-positive integer (exponents differing by a multiple of `p` — the logarithmic Frobenius case, e.g. `x w''' + w == 0` and `x² y'''' == A y`), and any non-power potential. Every branch is gated by an in-method numeric back-substitution with free parameters instantiated, so a misread declines rather than shipping a wrong answer |
| `DSolve`OperatorFactor` | linear of order ≥ 2, homogeneous **or forced**, factored two ways. **Right factor:** find a first-order `(D − r)`, `r ∈ C(x)` (a hyperexponential solution `Exp[∫r]`, via a rational Riccati `Σ a_k P_k(r) == 0` search), peel it by operator right-division, recurse on the order-(n−1) quotient (which keeps the forcing), and close with one first-order linear solve. Order 2 is admitted because `Kovacic` runs first and owns the tidy answers there — what reaches here is the Case-1 residue it declined, and a closed form beats the truncated Frobenius series that would otherwise win (this is also what lets the order-3 peel's own order-2 quotient close, e.g. 2.1.2-250/253). **Left factor (Beke):** failing that, run the same search on the adjoint `L* = Σ (−1)^k D^k ∘ a_k`; since `(A∘B)* = B*∘A*` and `(D − s)* = −(D + s)`, a right factor of `L*` is a first-order LEFT factor `(D + s)` of `L`, i.e. an order-(n−1) RIGHT factor `Q` — the classical 2nd-order-right-factor case for `n = 3`, without exterior powers. `Q[z] == 0` is solved by recursion and `L[y] == g` closed by variation of parameters over `Q`'s fundamental set for the forcing `W = Exp[−∫s](∫ g Exp[∫s] dx + C[n])`. Gates: a pole-count **and** ansatz-width bound decline a determining system too wide to solve; the left peel requires an elementary quotient basis (a series or special-function basis makes the VoP integrals churn without closing) |
| `DSolve`DFactor` | `DSolve`DFactor[eqn, y, x]` returns the operator factorization `{Dx − r1, Dx − r2, …}` (`Dx` an inert d/dx operator) **innermost first**: `L = (Dx − rk) ∘ … ∘ (Dx − r1)`, so `r1` is the right factor found first. A first-order LEFT factor, found through the adjoint, is the outermost operator and is therefore emitted last — e.g. `(D + 1/x) ∘ (D² − x)` returns `{Dx² − x, Dx + 1/x}`, the order-2 right factor of an operator with no first-order right factor at all. A not-fully-reducible operator returns its factors plus an inert remainder operator `Σ q_j Dx^j` |
| `DSolve`FirstOrderSubstitution` | `y'[x] == F(a x + b y + c)` (substitution `v = y + (F_x/F_y) x` → autonomous separable). When the separation integral is non-elementary, as it always is for an arbitrary `F`, the implicit first integral keeps it as a definite inert integral over a dummy, `-x + Inactive[Integrate][1/(1 + f[K]), {K, 1, x + y[x]}] == C[1]` (v0.6499; it used to integrate with respect to the expression `x + y[x]`) |
| `DSolve`PolynomialShiftSubstitution` | `y'[x] == R(x) + g(x)(φ(x)+c y)^p` (`p` non-integer, `φ` polynomial in x, `c` constant, `R = −φ'/c`): the x-dependent-shift generalisation of `FirstOrderSubstitution`. `u = φ(x)+c y` reduces it to the separable `u' == c g(x) u^p`; returns the **implicit** first integral `{{u^(1−p)/(1−p) − ∫c g dx == C[1]}}` (branch-safe; verified by the implicit-function rule). The deterministic replacement for the radical `[F(x),G(x)]`-symmetry cases the Lie `abaco2_similar` heuristic aborts on, e.g. `y' == x²/2 + (1+x²+x³)Sqrt[x³−6y]` → `2Sqrt[x³−6y] + 6x + 2x³ + 3x⁴/2 == C[1]` |
| `DSolve`LinearCoefficients` | `y'[x] == (a₁x+b₁y+c₁)/(a₂x+b₂y+c₂)`: det≠0 shifts to the lines' intersection → `Homogeneous` (explicit Root-form, or implicit log-spiral first integral); det=0 (parallel) substitutes `v=a₁x+b₁y` → separable. Deterministic, earlier than the Lie `linear` heuristic |
| `DSolve`AlmostLinear` | `f(x)g(y)y' + k(x)l(y) + m(x)==0` — substitution `u=Integrate[g,y]` linearises it to `u'+P(x)u==Q(x)` (integrating factor), then `l(y)==U(x)` solved for `y` (e.g. `2 y y' + y² − x == 0`) Its three `Simplify` calls are bounded (1 s each, a timeout declines; v0.451) — unbounded, one spun on a radical coefficient deep inside another method's reduction |
| `DSolve`SeparableReduced` | `x y'/y == G(x^n y)` — power `n = x r_x/(y r_y)` (constant iff of this form), substitution `w = x^n y` → separable; **implicit** first integral (e.g. `y' == y²/(1 + x y)`) |
| `DSolve`LieSymmetry` (alias `DSolve`LieGroup`) | first-order `y'[x] == ω(x,y)` via a **Lie point symmetry** `V = ξ ∂ₓ + η ∂_y`: a table of ansatz *heuristics* proposes `(ξ,η)`, each gated by the linearized symmetry condition `η_x + (η_y − ξ_x)ω − ξ_y ω² − ξ ω_x − η ω_y == 0`; the accepted symmetry gives the Lie integrating factor `μ == 1/(η − ξ ω)`, whose exact-equation quadrature is the **implicit** first integral `{{G(x,y[x]) == C[1]}}` (verified by implicit differentiation). The general first-order backstop, run after the deterministic specialists and before the series fallback. The only heuristic method in the cascade — first-order symmetry finding is an underdetermined PDE. Heuristics implemented (tried cheapest-first): `abaco1_simple` (one-variable ansätze), `linear` (affine ansatz — the **linear-coefficients** class `y'==(a1 x+b1 y+c1)/(a2 x+b2 y+c2)`, solved via the determining-system `NullSpace`, e.g. `y'==(x+2y-4)/(2x+y-5)`), `abaco1_product` (the product ansatz `[ξ=F(x)G(y), η=0]` and its inverse `[0, F(x)G(y)]` — a rational-but-non-polynomial infinitesimal such as `ξ=y/x` that the polynomial ansätze miss, e.g. `y'==2xy/(x²+2y⁴+2)`; via the Cheb-Terrab & Roche Eq-19 product-separability), `function_sum` (the additive ansatz `[ξ=F(x)+G(y), η=0]` and its inverse `[0, F(x)+G(y)]` — §4.2, from the rational factor `ω·∂²ₓ(1/ω)=F''/(F+G)` whose reciprocal separates by product), `abaco2_similar` (the similarity ansatz `[ξ=F(x), η=H(x)]` and its inverse `[F(y), H(y)]` — the first to reach **irrational** `ω`, from `Q=ω_y/ω_yy`, `T=Q_x/Q_y` free of `y`, `F=Exp[∫((T ω_y − T_x − ω_x)/(ω+T)) dx]`, `H=−T F`; solves `y'==Sqrt[a x+b y+c]` and `(a x+b y+c)^p`, `p` non-integer, via Cheb-Terrab & Roche §4.3), `abaco2_unique_unknown` (the ansätze `[ξ=F(x), η=G(y)]` and `[ξ=G(y), η=F(x)]` — §4.4.1, from a function or non-integer power of both variables in `ω`: for each such mapping `M`, `R=M_y/M_x`, and when `R` separates by product with x-factor `X` the candidates `[X, −X/R]`/`[−R/X, 1/X]` are gated; solves `y'==(x/y)(x²+y²)^(1/3)`; plus the §4.4.1 "differential invariant of order zero" extension — the non-separable candidates `[−R,1]`/`[1,−R]`/`[1,−1/R]`, catching Kamke ODE 433 `(x y'+y+2x)²==4(x y+x²+a)` → `x−Sqrt[x²+x y+a]==C[1]`), and `bivariate` (general degree-2/3 bivariate-polynomial ansatz — the same `NullSpace` determining system at higher degree, catching genuinely quadratic/projective symmetries the affine case misses, e.g. `ξ=x², η=x y` for `y' == -1/x + y/x + y²/x³`), and `chi` (CPC 101 1997, 5th algorithm — the `η==ξω+χ` reformulation: a rich-basis ansatz for `χ` in the transcendental **atoms** of `ω` (`Sin/Cos`, `Sinh/Cosh`, `Log`, inverse trig) over their product, cleared + reduced modulo the Pythagorean relations → `NullSpace` determining system; the one heuristic whose `χ` may be a genuine transcendental beyond `bivariate`'s polynomial reach, e.g. Kamke ODE 357 `x y' ln(x)sin(y)+cos(y)(1−x cos(y))==0` → `−x+Log[x]Sec[y[x]]==C[1]`). An `ω` carrying an undefined function of both variables (`Tan[ArcTan[y]+F[x²+y²]]`) declines promptly rather than hanging (a node budget on the hot-path helpers + a polynomial zero-test + an undefined-function gate). The formal §4.4.2 Case I/II (`abaco2_unique_general`) is a documented exemption (impractical per the source paper). See `docs/design/dsolve_lie_symmetry.md` |
| `DSolve`ReductionOfOrder` | 2nd-order missing `y`, `y'' == F(x, y')` (reduce to 1st order in `p = y'`, then integrate). For a general solution whose quadrature `Integrate[p, x]` does not close (or `p` already carries an inert integrating factor), each additive term of `p` is integrated on its own — bounded, muted, x-free factors pulled out — and a term that does not close is held as `Inactive[Integrate]`: `y'' + f[x] y' == 0 → C[2] + C[1] Inactive[Integrate][E^-Inactive[Integrate][f[x], x], x]`. `MATHILDA_NO_RO_INERT` disables the inert form |
| `DSolve`KnownSolutionReduction` | 2nd-order linear `c2 y'' + c1 y' + c0 y == g` with an **elementary known solution** `y1` of the homogeneous part — a monomial `x^m` (`|m| <= 3`) or an exponential `E^(λ x)` with `c2 λ² + c1 λ + c0 ≡ 0` in `x` — certified by `L[y1] == 0`. Reduction of order: `y = y1 (C[2] + C[1] ∫1/μ + ∫(1/μ)∫ μ g/(c2 y1))`, `μ = y1² E^∫(c1/c2)`; each quadrature bounded (3 s) and held as `Inactive[Integrate]` when it does not close (a non-elementary closed antiderivative that cannot be certified numerically, e.g. an incomplete `Gamma` of negative argument, is retried inert). Self-verified (inert integrals replaced by symbols after differentiation, then an exact identity or exact-rational sampling). `x y'' + (2 + f[x] x) y' + f[x] y == 0 → C[2]/x + C[1] Inactive[Integrate][E^-Inactive[Integrate][f[x], x], x]/x`; `x² y'' + a y' − b(b x² + a) y == 0 → E^(b x)(C[2] + C[1] Inactive[Integrate][E^(a/x − 2 b x), x])`; `y'' − x² y' + x y == x → 1 + x C[2] + x C[1] Inactive[Integrate][E^(x³/3)/x², x]`. Late slot (just before the inert VoP backstop), top-level only, re-entry guarded, decline memo; an IVP with an inert quadrature declines; `MATHILDA_NO_KNOWNSOL` disables it |
| `DSolve`TangentLine` | LAST Automatic slot, and the second candidate of the singular-IVP fallback: a first-order scalar IVP `y' == F(x, y)`, `y(x0) == y0` whose solution curve is the **tangent line** `L = y0 + F(x0, y0)(x − x0)`. `L` must satisfy the ODE identically (`F(x, L) − F(x0, y0)` proved zero by the zero test), and `F_y(x0, y0)` must be finite, so by Picard–Lindelöf `L` is the unique solution. The line is an invariant curve the general-solution methods divide out, so their family cannot reach the point (its fitted constant is infinite). `y' == x Log[y], y(1)=1 → 1`; `y' == Log[1+y²], y(0)=0 → 0`; `y' == Sqrt[x−y], y(2)=1 → x − 1`; the fallback: `y' == 1 + (y−x)², y(0)=0 → x` (the Riccati family `x + 1/(−x − C[1])` used to be shipped unfitted). A non-Lipschitz point (`y' == Sqrt[y], y(0)=0`) is left to the other methods. `MATHILDA_NO_TANGENTLINE` disables it |
| `DSolve`LowerDerivativeReduction` | Applies to order ≥ 3 when `y` and every derivative below some order `m ≥ 1` are absent. **Method:** set `p = y^(m)` (the order drops by `m`) and solve the order-`(n−m)` equation. **Every** branch of the reduced solution is kept. Each `p` gets a radical cleanup, `Sqrt[s² R] → s Sqrt[R]` (`ds_sqrt_extract_squares`), kept only if the rewritten `p` still solves the reduced ODE. `p` is then integrated back by **Cauchy's repeated-integration formula**, `y = Σₖ (−1)ᵏ x^(m−1−k)/(k!(m−1−k)!) ∫ xᵏ p dx + C x^(m−1) + …`: one quadrature per `k`, each in `p`'s own class, rather than `m` nested quadratures that re-integrate a `Log`. The result is collected over its `Log`/`Sqrt` terms. In a general solution, a quadrature that does not close (5 s, muted) is held as `Inactive[Integrate]`; `MATHILDA_NO_LR_INERT` turns that off. **Examples:** `7 y' y''' − 11 y''² == 0 → C3 − C2/(3(4x+7C1)^{3/4})` (via `7 p p'' − 11 p'² == 0`). The curvature equation `(1 + y'²) y''' == 3 y' y''²` gives circles, `Sqrt[2C1 − C1² + 2x C2 − …]/C2 + C3`. `y'' y''' == a Sqrt[1 + b² y''²]` gives two closed branches with `Sqrt` and `Log[…]` (v0.6160) |
| `DSolve`AutonomousReduction` | autonomous ODE of **any order n ≥ 2**, `y⁽ⁿ⁾ == f(y, y', …, y⁽ⁿ⁻¹⁾)` missing `x`: the reduction `p = y'(y)` (derivative chain `D_{k+1}=p·d/dy(D_k)`) gives an order-(n−1) ODE in `p(y)`, solved by recursion, then `y' == p(y)` separable; stage-1 constants `C[1..n−1]` frozen to `C[2..n]` before stage 2. Order 2 is the classical `p p_y == f` (`y y''==(y')² → C E^(C x)`); order 3 solves e.g. `y y'''==y'y''`. A stage-2 spin-guard declines when the separable quadrature `∫dy/p` is non-elementary (a `Log`- or y-denominator radicand, where Integrate spins uninterruptibly); those are instead picked up by the **implicit companion (M59)**, which returns the inert first integral `Inactive[Integrate][1/p, y[x]] − x == C[1]` (built and verified without running Integrate, so no spin — e.g. the order-3 autonomous `y y'''==(x²yy'+…)` family). The explicit-then-implicit method is wired so an elementary-quadrature case (`y y'''==y'y''`) still gets the full explicit solution first. For an **IVP** the stage-1 constants are fitted from the point conditions *before* stage 2 is judged — the conditions determine them exactly (`D_k(y0) == y⁽ᵏ⁾(x0)`) and independently of the quadrature — which turns a symbolic-parameter integrand the spin guard rejects into an elementary one: `y''+2yy'==0, y(0)=0, y'(0)=1` reduces to `p == C[2]−y²`, and with `C[2]==1` fitted the quadrature is `ArcTanh[y]`, giving `Tanh[x]`. Where the quadrature stays non-elementary the inert relation is still fitted, written in **definite** form `Inactive[Integrate][1/p, {t, y0, y[x]}]` (`D` reduces that by the Leibniz rule, so it verifies); the indefinite form could not be fitted at all, because substituting `y[x] -> y0` also rewrites the integration variable. Stage 1 is **normalised** before either path judges it: an exponent carrying a `Log` is split (`E^(c (C[2] + d Log[y])) → E^(c C[2]) y^(c d)`, symbolic exponents combined over a common denominator) and a stage-1 constant appearing only as `E^(α_i C[k])` with rational `α_i/α_0` is absorbed into a renamed `C[k]` — so `y y''==b+a y'^2` gives `∫ -2a/Sqrt[-4a(b − 2 C[2] a y^(2a))] dy − x == C[1]` instead of nested `E^(… Log[y])` forms the spin guard rejected. The implicit companion **attempts the quadrature** (2 s budget, nonelem muted, derivative re-checked against the integrand) whenever the spin guard allows, and keeps it inert only when it does not close The reduced ODE is handed over **divided by `p`** (`p' == F/p`, the same ODE away from the excluded `p == 0`), so `p p' + f(y) p + g(y) p² == 0` is seen as LINEAR and `p p' + f p² + g == 0` as Bernoulli; the implicit companion uses **every** stage-1 branch (`p == ±Sqrt[…]` gives two relations; the explicit pass keeps the first branch that closes), a branch missing a stage-1 constant (a singular solution such as `p == b ± I`) is dropped, and a stage-1 answer that is only IMPLICIT is solved for `p` (constants and `p[y]` as plain symbols, which Solve's radical isolation needs: `-a y²/2 - 1/Sqrt[1 + p²] == C`), each root re-verified on an open set of constants (two constant draws, since a squared-up root holds only where the radical's sign condition does). The stage-2 quadrature is tried once (constants as plain symbols — `Integrate` with an applied `C[2]` spent its whole budget where a symbol declined in 0.07 s), cached per top-level evaluation, and the separable stage-2 sub-solve is skipped when it does not close. A provably **elliptic/hyperelliptic** quadrature (`p == c Sqrt[P(y)]`, `P` squarefree of degree ≥ 3) or one `Integrate` declines is claimed by an early implicit slot right after the explicit method: `y'' == a0 + a1 y + a2 y² + a3 y³` went from 13 s to 0.01 s. A numerically undecidable residual (arbitrary `f[y]`, inert quadratures) is decided by sampling with those atoms abstracted (`dsolve_abstract_zero`) |
| `DSolve`Liouville` | `y'' + g(y)(y')² + h(x)y' == 0` (both `y` and `x` present, so the missing-`y`/missing-`x` reductions decline) by two quadratures: `Integrate[Exp[Integrate[g,y]],y] == C[1] Integrate[Exp[-Integrate[h,x]],x] + C[2]`, solved for `y` (e.g. `y'' + (y')²/y + y'/x == 0`). Where a quadrature does not close (or `g`, `h` are arbitrary functions) the **implicit companion** (late slot) returns the general integral itself, `(∫Exp[∫g dy] dy − C[2]) / ∫Exp[−∫h dx] dx == C[1]`, non-closing integrals inert — verified at order two by implicit differentiation (`dsolve_verify_implicit2`) |
| `DSolve`ScalingReduction` | second-order ODE invariant under a **scaling**. (1) **Homogeneous in `y`**: `Y F_Y + P F_P + Q F_Q == w F` with `w` free of the jet variables — `u = y'/y` (`y' = u y`, `y'' = (u' + u²) y`) gives the first-order `F(x, 1, u, u' + u²) == 0`, solved by the cascade, then `y = C[2] Exp[∫u dx]` (quadrature inert when it does not close): `y y'' == g y² + f y y' + y'²` → `u' == g + f u`; `y y'' == c y² + b y y' + a y'²` → constant-coefficient Riccati. (2) **Isobaric** `x → λx, y → λᵏy`: the weights solve the Euler identity `x F_x − P F_P − 2Q F_Q + k(Y F_Y + P F_P + Q F_Q) == w F` at exact rational samples and are checked identically (gated to equations algebraic in `x, y, y', y''`); `y = xᵏ u(t)`, `t = Log x` makes it **autonomous** in `u` (then `AutonomousReduction`), mapped back: Lane–Emden index 5 `x y'' + 2y' + x y⁵ == 0` (`k = −1/2`, `u'' == u/4 − u⁵`) → `∫_1^{√x y} ds/Sqrt[s²/4 − s⁶/3 + C[2]] − Log x == C[1]`; `x³ y'' == a (x y' − y)²` (`k = 1`) → `x (C[2] − Log[a/x + C[1]]/a)`. (3) **Translation** `x → x + ε, y → y − ρε`: `R_x == ρ R_y` with `ρ` constant — `v = y + ρx` makes it autonomous: `(x − y) y'' + 2y'(y' + 1) == 0` (`ρ = −1`), `(a x + b y) y'³ + y'' == 0` (`ρ = a/b`). Explicit `u` gives an explicit `y` (back-substitution verified); implicit relations are mapped with each inert quadrature made **definite** (lower limit a point where the integrand is finite) and returned by **`DSolve`ScalingReductionImplicit`** after a numeric order-two verification (`y' = −G_x/G_y` and its total derivative into the residual, constants and parameters sampled). Linear equations are left to the linear methods. Slot right after `Liouville`, ahead of the integrating-factor and point-symmetry searches (heuristic; together 7 s on the `(a x + b y) y'³` example, which this reduces in 1 s); top level only, re-entry guarded; `MATHILDA_NO_SCALING2`. Inside its sub-solves the autonomous implicit companion claims any non-closing quadrature early |
| `DSolve`ChangeOfVariable` | 2nd-order **linear** with **transcendental** coefficients `y''+P(x)y'+Q(x)y==0`: a change of the independent variable `t=φ(x)` (`Cos`/`Sin`/`Tan`) that rationalizes the coefficients (`A=(φ''+Pφ')/φ'²`, `B=Q/φ'²` become rational in `t`), then the transformed equation is handed back to the cascade and the solution composed with `t=φ(x)`. E.g. `y''+Cot[x]y'+k(k+1)y==0 --(t=Cos[x])--> (1−t²)Y''−2tY'+k(k+1)Y==0` (Legendre). NUMERICALLY verified on the original (Legendre-Q carries `Log`); bounded sub-solves + re-entry guard; declines already-rational equations. **Since v0.6148** two further families run after the bare-`x` one declines: **scaled trig** — every trig argument an integer multiple of one base `k x` (`Cot[2x]`, `Tan[x/2]^2`, `Cot[b x]`, symbolic `k`), solved in `s = k x` after rewriting to `Sin`/`Cos` and `TrigExpand`, with `t = Sin[s]^2` added (a coefficient set even in `Sin`, `Cos` lands on the Gauss points `0, 1, ∞`); and **exponential / hyperbolic** — every `E^(c x)` (hyperbolic heads via `TrigToExp`) an integer multiple of one `k x`, `t = E^(k x)` then `t = E^(2 k x)` (even sets such as `Tanh`, `Coth`). E.g. `y''+a y'+(b+c E^(k x))y==0` → Bessel in `E^(k x/2)`, `y''+(a+b E^x+c E^(2x))y==0` → Whittaker, `y''−Cot[2x]y'+2y==0`, `y''+a Tanh[x]y'+b y==0`. The new families hand the cascade the denominator-cleared transformed equation (a nested `DSolve` skips the linear normaliser) and compose `t^p` as `E^(p k x)` |
| `DSolve`VariationOfParameters` | general nonhomogeneous backstop `L[y]==g(x)` (`g≢0`) with **transcendental** coefficients — the `ChangeOfVariable` family, whose homogeneous part is solved by a method that does not itself carry forcing. Recurses `DSolve` on `L[y]==0`, normalises the fundamental set (`PowerExpand[Simplify[·]]`, reducing residual radicals such as `1/Sqrt[Sec²x]→Cos x` so the VoP integrals close), adds the particular by variation of parameters, returns `hom+yp` (numerically self-verified; declines on an inert `Integrate`). Runs after `SpecialFunctionForm`/`Kovacic`/`ChangeOfVariable`, so it is a pure backstop (never preempts them); gated to trigonometric coefficients (rational cases are Kovacic's/Euler's domain). E.g. `Sin[x]y''+(2Sin−Cos)y'+(Sin−Cos)y==E^-x → −E^-x Sin[x] + {E^-x, E^-x Cos[x]}`. A second mode runs in the **last** cascade slot, after every other method has declined, for the **regular-singular** family: a 2nd-order equation with rational coefficients, a singular point and **polynomial** forcing, whose homogeneous fundamental set is Bessel or hypergeometric and whose variation-of-parameters quadratures are therefore not elementary. The particular is returned with those quadratures held **inert** as `Inactive[Integrate]` — Mathematica's own answer shape for the family — e.g. `x y''+3y'−y==x`, `9x²y''+(3x+2)y==x⁴+x²`. The homogeneous part is solved by the pinned `SpecialFunctionForm`, which structurally guarantees a closed-form basis, so a truncated-series basis can never produce an inert particular; an integrand whose **denominator** carries a special function is not even handed to `Integrate` (the failing attempt costs tens of seconds). Correctness rests on an in-method gate, since every other verifier keeps a residual containing an integral: the residual is linear in its inert integrals, so each is replaced by a symbol and every coefficient of the resulting linear form is required to vanish, sampled at exact rationals relative to the size of its own terms. An **IVP declines** — an inert particular has no value at a point, so its constants cannot be fitted |
| `DSolve`ReducibleIntegratingFactor` | general **nonlinear** 2nd-order `y'' == Φ(x,y,y')` via an **integrating factor** `μ` of a restricted form (Cheb-Terrab & Roche 1999; Maple `_reducible, _mu_*`): `μ(y''−Φ)` a total x-derivative `dR/dx` gives `μ=R_{y'}`, `R=∫μ dy'+G(x,y)` with `G` from `R_x+y'R_y+Φ R_{y'}==0`; then `R(x,y,y')==C[1]` is a **first-order ODE** solved by recursing the cascade. Stage 1 = `μ(x,y)`: Φ a degree-≤2 polynomial in `y'` (`y''=a y'²+b y'+c`), branch on `2a_x−b_y` — Case A closed-form `μ`, Case B `μ=ν(x)e^{−∫a dy}` with `ν` from one linear ODE (e.g. `y y'+y''==1`, `y''−y y'==6` → Airy; `−(y'²/y²)+y''/y+2Coth[2x]y'/y==2`). Two verify gates (symbolic first-integral test `R_x+y'R_y+Φ R_{y'}==0` + numeric back-substitution) mean a wrong `μ` yields a clean decline, never a wrong answer; a **linearity gate** declines linear ODEs; `TimeConstrained`-bounded sub-solves + deadline + decline memo. Runs before `SecondOrderSymmetry` (algebraic μ-search is cheaper and reaches ODEs with no point symmetry). Stage 2 = `μ(x,y')` (Section 2.2, Lemma 3): 𝓕 from the y'-only factors of `Υ=Φ_y` (Case A), the y-only factors + `p'=𝓗_x/𝓗_y` (Case C), or `Υ_y=0` with `p'=Ψ_x` (Case D), and `μ̃(x)` by Lemma 2 — solves e.g. Kamke 226 `y''=(x²yy'+xy²)/y'` (μ=y'), Kamke 136 `y''=(1+y'²)/(x−y)`, Kamke 66 `y''=a(c+bx+y)(1+y'²)^{3/2}` |
| `DSolve`ReducibleFirstIntegral` | the **reduction-of-order** companion of `DSolve`ReducibleIntegratingFactor`: finds the same integrating factor `μ` and reconstructs the first integral `R(x,y,y')` (gated by the exactness test `R_x+y'R_y+Φ R_{y'}==0`, symbolic + numeric), then returns it as the implicit relation `{{ R(x, y[x], y'[x]) == C[1] }}` — used when that first-order ODE has **no elementary explicit solution** (Maple-style, e.g. Kamke 226 → `y'[x]²/2 − x²y[x]²/2 == C[1]`). **Pinned-only** (`Method -> "ReducibleFirstIntegral"`): the answer still carries `y'`, so it is not in the automatic cascade (from there it pre-empted the autonomous reduction, which answers the same autonomous ODEs in `x` and `y` alone); declines an IVP (one constant cannot fit two conditions) |
| `DSolve`SecondOrderSymmetry` | general **nonlinear** 2nd-order `y'' == Φ(x,y,y')` via a Lie **point** symmetry `X=ξ∂ₓ+η∂_y`: a polynomial-ansatz determining system (2nd-prolongation `NullSpace`, the first-order Lie machinery lifted to `{x,y,p}`) finds `(ξ,η)`, then canonical coordinates `(r,s)` reduce the order to a first-order `dq/dr==F(r,q)` (solved by recursing the cascade), integrated to `s==S(r)+C[2]` and inverted for `y`. Every inversion branch is **numerically** back-substitution verified (a wrong branch with a symbolically-undecidable residual would else slip through `dsolve_run`'s symbolic verify); linear ODEs are declined (Euler/Kovacic/SpecialFunction/Frobenius own them); all recursive sub-solves are `TimeConstrained`-bounded + a wall-clock deadline + a decline memo, so a decline is a clean bounded fall-through. Solves the scaling/projective/`_mu_*`-reducible Kamke/Murphy families (e.g. `x³y''==(y−xy')²`, `x²yy''+x²y'²−5xyy'==4y²`, `x²(x+y)y''==(xy'−y)²`) |
| `DSolve`FrobeniusSeries` / `DSolve`PowerSeries` | truncated series about `x == 0`, **opt-in only** (`Method -> "PowerSeries"` / `"FrobeniusSeries"`, or the direct builtins; never from the automatic cascade, since a truncated series is not a solution): ordinary point → two power series; regular singular → Frobenius `x^s Σ a_n x^n` (indicial quadratic `s(s-1)+p₀ s+q₀`, with a `Log` term for equal roots). **Expansion point = initial-condition point:** with conditions at one point `x0 != 0`, the series is the Taylor series about `x0` (`SeriesData[x, x0, …]`, printed in `(x - x0)` with `O[x - x0]^7`), so each condition fixes a leading coefficient exactly — `DSolve[{y''[x] + y[x] == 0, y[2] == 1, y'[2] == 3}, y[x], x, Method -> "PowerSeries"]` equals `Series[Cos[x - 2] + 3 Sin[x - 2], {x, 2, 6}]` (before, a series about 0 was fitted at the far point: a wrong answer). `x0` must be ordinary (a Frobenius series about a singular `x0 != 0` is not built; such an IVP declines); conditions at 0 or none keep the classification of `x == 0` above; conditions at several points decline with `DSolve::serpt`. Without conditions, the direct builtins keep their "series about the origin, else decline" contract; through the `Method` option a *rational*-coefficient linear ODE whose `x == 0` is irregular/obstructed is expanded about a nearby ordinary point instead (`SeriesData[x, x0, …]`). The `SeriesData` display splices a product coefficient into one flat `Times`, so a negative compound coefficient prints `C[1] + C[2] x - (C[2] + 4 C[1]) x^2 - 1/6 (…) x^3` |
| `DSolve`FirstOrderPowerSeries` | truncated power series about an ordinary point `x0` — the initial-condition point when one is given (`DSolve[{y'[x] == 2 y[x], y[1] == 1}, y[x], x, Method -> "FirstOrderPowerSeries"]` is `Series[E^(2 (x - 1)), {x, 1, 6}]`), else `0`; conditions at several points decline with `DSolve::serpt` — for a first-order `y'[x] == F(x, y)` (a₀ == C[1]; `[xⁿ]F` depends only on a₀..aₙ, one Taylor read per order) — e.g. the nonlinear `y' == x + y²`. **Pinned-only** (not in the automatic cascade): a first-order ODE with no closed form stays unevaluated by default, matching SymPy's opt-in `1st_power_series` and the reference DSolve |

`DSolve`Lagrange` returns a **parametric** solution — a branch is the pair of
rules `{x -> Function[{t}, X(t)], y -> Function[{t}, Y(t)]}` with the slope `y'`
as the parameter `t` — because a d'Alembert equation generally has no explicit
`y(x)`. The singular-line solutions `y = p₀ x + ψ(p₀)` (for each root `p₀` of
`φ(y') = y'`) are returned as additional explicit branches under
`IncludeSingularSolutions -> True`. Parametric IVP constant-fitting is future
work; an initial condition currently declines rather than being ignored.

Utility (not a solver — returns the reduced equation, not a solution):

| Method | Returns |
|---|---|
| `DSolve`NormalForm` | for `y'' + P y' + Q y == 0`, the pair `{r, w}`: `y == w z` with `w == Exp[-∫P/2]` reduces to `z'' == r z`, `r == P²/4 + P'/2 − Q` (the form Kovacic and the special-function recognizers operate on) |

Systems (`nfun > 1`) are dispatched to their own cascade,
`DecoupleSystem → TriangularSystem → LinearFirstOrderSystem → LinearSystemVarCoeff`;
each is also callable as a pinned `DSolve`<Name>[...]` builtin (with its own docstring):

| Method | Solves |
|---|---|
| `DSolve`DecoupleSystem` | each equation mentions one function (recurse per function) |
| `DSolve`TriangularSystem` | DAG dependency graph — solve in order, substitute forward, at any coefficient (constant or variable, e.g. `{y'==y/x, z'==y}`) |
| `DSolve`LinearFirstOrderSystem` | `Y' == A Y + b(x)`, constant `A`, **any** spectrum — fundamental matrix `e^{Ax}` from `JordanDecomposition` (diagonalizable, **defective**, or complex); forcing by variation of parameters. A **real-irrational** eigenvalue is abstracted to a fresh symbol before the VoP integral (else `Integrate` rationalises the `1/λᵏ` coefficient into a hundreds-of-digit integer and spins — `{x'=2x+4y+3eᵗ, y'=5x−y−t²}`, `λ=(1±√89)/2`, ran >90 s), then substituted back; complex and rational spectra stay concrete (resonance-safe, and the complex real-trig path is untouched) A **second pass** (only after the first declines) rewrites a complex-exponential variation-of-parameters integrand to real trig when that strictly shrinks it, and carries `Log`-bearing antiderivatives past the `ComplexExpand` tidy: `Sec`/`Csc` forcing over complex eigenvalues (`{x' == x − y + Sec[t], y' == 2x − y}`, §2.2.46-4550/4575). |
| `DSolve`LinearSystemVarCoeff` | genuinely-coupled, non-triangular, **variable-coefficient** `Y' == A(x) Y + b(x)` of the scalar-factor class `A(x) == f(x) B` (`B` constant): `t = ∫f dx` reduces it to `dY/dt == B Y`, so `Φ == e^{B t}` reuses the constant-matrix builder; forcing by variation of parameters. Solves `{y'==(2y+z)/x, z'==(y+2z)/x}` (→ `x`, `x³`) and `{y'==x z, z'==-x y}` (→ `Cos/Sin[x²/2]`). Declines a constant `A` (that is `LinearFirstOrderSystem`'s) and any non-scalar-factor `A(x)`; the wider commutative-antiderivative / Floquet-Magnus class is future |

The PDE methods (first- and second-order, separation of variables, the wave
d'Alembert IVP, the heat-kernel Cauchy problem) and the Sturm-Liouville eigenvalue
method are likewise pinned:

| Method | Solves |
|---|---|
| `DSolve`PDELinearFirstOrder` | constant-coefficient `a u_{v1} + b u_{v2} + c u == f` (method of characteristics; the generated arbitrary function is `C[1][·]`). A quadrature along the characteristic that is not elementary (an arbitrary `f[x]` forcing or coefficient) is kept as a **definite** inert integral `Inactive[Integrate][g(K[1], ξ), {K[1], 1, v1}]` (v0.6949), which stays an antiderivative after `ξ → a v2 − b v1` and is differentiated by D's Leibniz rule |
| `DSolve`PDECharacteristics` | first-order **linear** PDE in **n ≥ 2 variables** with variable coefficients, `a1(x) w_{x1} + … + an(x) w_{xn} + c(x) w == f(x)` (v0.6949). The characteristic system `dx_j/dx_k = a_j/a_k` (parameter `x_k`: a constant coefficient, else one in its own variable) is solved by the ODE **system** cascade; inverting `x_j == X_j(x_k; c)` for the constants gives the `n − 1` invariants `ξ_i`; along a characteristic `w = μ⁻¹ (C[1][ξ1, …, ξ(n−1)] + ∫ μ f/a_k)`, `μ = Exp[∫ c/a_k]`, non-elementary quadratures kept definite and inert. Verified with the multi-argument arbitrary function pinned. **Polynomial first integrals** (v0.6950, `dsolve_pde_firstint.c`) close **coupled** systems the cascade cannot separate (Polyanin 6.6.1.10–20). The ansatz `F = Σ c_m x^m` (degree 1, then 2) turns `Σ a_k ∂F/∂x_k ≡ 0` into a linear system for the `c_m`, and a functionally independent subset of its solutions is kept. A coupled system tries these first; a triangular one tries the cascade first, with the integrals as fallback. Example: `b c (y−z) w_x + a c (z−x) w_y + a b (x−y) w_z == 0 → C[1][x + b y/a + c z/a, x² + b y²/a + c z²/a]`. **Parameter, curves and fallbacks (v0.6958):**
<ul>
<li>The parameter `x_k` is judged on the cancelled ratio system `Together[a_j/a_k]`. A triangular system scores highest, then ratios free of the other variables, then a constant `a_k`. The previous rule's choice is the fallback when the first answer does not verify. A common factor such as `u` in Lagrange's `(u, −u, u² + (x+y)²)` cancels.</li>
<li>Characteristic inversions take the principal branch of `Solve`'s `ConditionalExpression`, with its `2 π i C[k]` set to 0. Each cascade invariant must satisfy `Σ a_j ∂ξ/∂x_j ≡ 0` (refused only when decided non-zero) before it is used.</li>
<li>A curve's indefinite inert quadrature `Inactive[Integrate][g(t, C), t]` is made definite over `K[1]` before its constants become invariants. This is how arbitrary-function coefficients `f[x, y]` are handled (Polyanin 6.6.25, 6.7.26, 6.8.25).</li>
<li>A triangular system that the joint `DSolve` or `Solve` misses is solved one scalar equation at a time. An implicit solution `G == C` is its own invariant (Polyanin 6.6.14), and each constant is inverted alone.</li>
<li>Polynomial first integrals go up to degree 3 (`x y z` beside a quadratic, Polyanin 6.6.2.24, 6.6.3.4).</li>
<li><b>Reduction by partial integrals (W1c):</b> when the sources give fewer than `n − 1` invariants, `n − 2` integrals are used. These are polynomial ones, or pair integrals from a ratio `a_i/a_j` that involves only `x_i, x_j`. They are solved for that many variables, the remaining characteristic equation is one scalar ODE, and its invariant gets `c_i → F_i`. Every invariant must be exact and the set independent (the Jacobian decided nonzero). Polyanin 6.6.1.11–17, 6.6.2.27 and 6.6.3.1 solve this way. The reaction and forcing terms must not need the eliminated curves.</li>
</ul>
Runs automatically for `n ≥ 3` (after `PDELinearFirstOrder`); pinned for `n = 2`. Declines nonlinear and quasilinear equations, a single derivative, conditions, and characteristic systems the ODE cascade does not solve explicitly |
| `DSolve`PDECheck` | not a method: `DSolve`PDECheck[eqns, u, vars, sol]` runs the PDE verifier on a candidate — `True` when the PDE holds with every `C[k][…]` of any arity pinned (one argument: `Sin`, `Cos`, `Exp`, `#^2`; several: `Sin[k + Σ i a_i] + (Σ a_i)^2 + k`) and every initial/boundary condition holds |
| `DSolve`PDEQuasilinear` | first-order **quasilinear** `P u_{v1} + Q u_{v2} == R` (linear in the first derivatives; `P, Q, R` may depend on `u`) by **Lagrange's** method of characteristics `dv1/P = dv2/Q = du/R`. Two tractable classes: **semilinear** (`P, Q` free of `u`, `R` affine in `u`) — the base characteristic `dv2/dv1 = Q/P` decouples (recurse the scalar cascade for its invariant `ξ`), giving the **explicit** general solution with an arbitrary function `C[1][ξ]` (e.g. `x u_x + y u_y == u → x C[1][y/x]`; generalizes `PDELinearFirstOrder` to variable coefficients); **conservation law** (`R == 0`, coefficients touching `u`) — `u` is invariant along characteristics, giving the **implicit** relation `φ1(v1,v2,u) == C[1][u]` (inviscid Burgers `u u_x + u_y == 0`, verified by implicit differentiation). Declines coefficients depending on `u` with `R ≠ 0`, and non-elementary characteristic integrals **Since v0.6951 (wave W2):**
<ul>
<li>A non-elementary quadrature along the characteristic is kept as a definite inert integral.</li>
<li>The characteristic ODE runs under a CPU budget.</li>
<li>Of several `Solve` roots for the invariant, the one with `P ξ_x + Q ξ_y ≡ 0` is kept, in its principal-branch form when that is the exact invariant (`√y − b√x/a`).</li>
<li>The ODE's explicit curve `y = Y(x; k)` is followed instead of inverting `ξ` for `y`.</li>
<li>**Lagrange's method** solves the general quasilinear class (`u` in `P` and `Q`, `R ≠ 0`) and `R` nonlinear in `u`. Through `ds_char_invariants`, the n-variable invariant machinery is applied to the field `(P, Q, R)` on `(x, y, u)`, giving the implicit answer `φ1 == C[1][φ2]`. Examples: `u u_x + u_y == 1 → u − y == C[1][x + y²/2 − y u]`, and `x u_x + y u_y == u² → Log[x] + 1/u == C[1][y/x]`.</li>
</ul> |
| `DSolve`PDECauchy` | the **Cauchy problem** for a first-order PDE in n ≥ 2 variables, with data on a curve or hypersurface the condition spells: `u[x, 0] == g[x]`, `u[0, y]`, `u[1, y]`, `u[x, x^2] == g[x]`, `u[x, y, 0] == g[x, y]` (v0.6955, wave W3, `dsolve_pde_cauchy.c`). The variables in the condition's arguments are the curve parameters `s`. The general solution comes from the PDE cascade (a nested `DSolve` of the PDE alone), so every first-order method feeds it: explicit `B(x; C[1][ξ])` or Lagrange's implicit `Φ == C[1][Ψ]`. On the data surface the invariants become `z = ξ(γ(s), g(s))`, the relation is solved for `C[1]` as `h(s)`, and `Solve` inverts `z(s)`, giving `C[1] = Function[z, h(s(z))]`. An implicit relation is then solved for `u`. Every inversion branch and every root is a candidate; the answer is the first that satisfies the PDE **and** the condition by back-substitution, so the data chooses the branch. Example: `u_x + u u_y == 1, u(0, y) == a y → u = (2x + a x² + 2a y)/(2 + 2a x)`. **Nonlinear equations:** when the general solution is a complete integral `F(x, y; C[1], C[2])` (Clairaut, Charpit), the strip conditions `F(γ(s); a, b) == g(s)` and `∂_s F == g'(s)` give `(a, b)(s)` on every branch. The envelope over `s` gives the candidates, and every verified one is returned: `u == x u_x + y u_y + (u_x² + u_y²)/2, u(x, 0) == (1 − x²)/2 → u = (1 − x²)/2 ± y` (pde-21). Runs after `PDEInitialValue`, whose invariant families stay the fast path for their shapes. Declines data on a characteristic (an invariant constant on the curve), derivative data, two or more conditions, higher order, data that depend on a non-parameter variable, and a general solution that does not invert |
| `DSolve`PDEClairaut` | the first-order PDE **Clairaut** form `u == v1 u_{v1} + v2 u_{v2} + f(u_{v1}, u_{v2})`; the complete integral is the two-parameter plane family `u == C[1] v1 + C[2] v2 + f(C[1], C[2])`. With `IncludeSingularSolutions -> True` the singular integral (the envelope, from eliminating the constants of `{v1 + f_{C1} == 0, v2 + f_{C2} == 0}`) is also returned — e.g. `u == x u_x + y u_y + u_x u_y → C[1] C[2] + C[1] x + C[2] y` plus the envelope `-x y`. Nonlinear in the derivatives, so the linear/quasilinear methods decline to it (a degenerate linear `f` is a semilinear PDE, claimed by `PDEQuasilinear` first) |
| `DSolve`PDECharpit` | first-order **fully nonlinear** PDE `F(v1, v2, u, p, q) == 0` (`p = u_{v1}`, `q = u_{v2}`) for a complete integral, by **Charpit's** method restricted to the three classic standard forms: **`F(p,q)`** (free of `v1,v2,u`) → explicit `u == C[1] v1 + q v2 + C[2]`, `q` from `F(C[1],q)==0` (e.g. `p²+q²==1`); **`F(u,p,q)`** (free of `v1,v2`) → the **implicit** relation `Integrate[1/P, u] == v1 + C[1] v2 + C[2]`, `P` from `q==C[1] p` (e.g. `p q == u`); **separable `f(v1,p) == g(v2,q)`** (free of `u`) → explicit `u == Integrate[P,v1] + Integrate[Q,v2] + C[2]` (e.g. `p²−q²==v1−v2`). Runs after the quasilinear/Clairaut methods (it is nonlinear in the derivatives). Declines equations depending on all of `v1, v2, u` (the general integrable-combination search is future) and non-elementary integrals |
| `DSolve`PDELinearSecondOrder` | constant-coefficient 2nd-order linear PDE `A u_{v1 v1} + B u_{v1 v2} + C u_{v2 v2} + D u_{v1} + E u_{v2} + F u == 0` by operator factoring. **Principal part only** (`D=E=F=0`): the trial `u == f(v2 + λ v1)` gives the characteristic quadratic `A λ² + B λ + C == 0`, covering all three discriminant signs — distinct real roots (hyperbolic) → `C[1][v2+λ1 v1] + C[2][v2+λ2 v1]` (the wave equation `u_tt == c² u_xx → C[1][x-c t] + C[2][x+c t]`, d'Alembert); complex roots (elliptic) → the complex-characteristic form (Laplace `u_xx + u_yy == 0 → C[1][y-I x] + C[2][y+I x]`); a repeated root (parabolic) → `C[1][w] + v1 C[2][w]`, `w == v2 + λ v1`. **With lower-order terms**: when the full symbol factors into two first-order operators `(∂_v1 − λ_i ∂_v2 + m_i)`, each contributes `e^{−m_i v1} C[i][v2 + λ_i v1]` — the exponential-damped form, e.g. the distortionless telegraph `u_tt − c² u_xx + a u_t + (a²/4) u == 0 → e^{−a t/2}(C[1][x+c t] + C[2][x−c t])`, or the pure-mixed `u_xy + u_x == 0 → C[1][y] + e^{−y} C[2][x]`. Declines a non-factorable symbol (the general telegraph `b ≠ a²/4` needs Bessel functions), forcing, and non-constant coefficients |
| `DSolve`SeparationOfVariables` | separated product solution `u == X(v1) Y(v2)` of a homogeneous, constant-coefficient linear PDE with **no mixed derivative term**. Dividing by `X Y` splits it into two constant-coefficient ODEs in a separation constant λ — `Σ a_i X^(i) − λ X == 0` and `Σ b_j Y^(j) + (e + λ) Y == 0` — each solved by recursing into the scalar cascade; λ becomes a generated constant, and the one redundant overall scale is absorbed. The heat equation `u_t == u_xx` gives `E^(λ t)(C[1] E^(−√λ x) + C[2] E^(√λ x))`; also Helmholtz `u_xx + u_yy + u == 0`. Returns the *representative product mode* (the general solution is a superposition over λ), so **pinned-only** — not in the automatic cascade. Declines mixed-derivative, inhomogeneous, and non-constant-coefficient equations |
| `DSolve`WaveDAlembert` | the initial-value problem for the 1-D wave equation on the whole line — `u_tt == c² u_xx` with `u(x,t0) == f(x)`, `u_t(x,t0) == g(x)` — by d'Alembert's formula `u = (f(x−cτ) + f(x+cτ))/2 + 1/(2c) Integrate[g(K), {K, x−cτ, x+cτ}]`, `τ = t−t0`. The two initial conditions are two-argument point conditions the shared parser does not split off, so they arrive as ordinary equations; the method identifies the PDE and the two conditions itself (the fixed variable is time, the free one space), and verifies by rebuilding the solution with `f == Cos, g == Sin`. Also solved automatically by `DSolve`. Declines non-hyperbolic equations, problems without the two conditions, and (v0.6498) any PDE with a term beyond `u_tt` and `u_xx` — forcing, lower-order or higher-derivative terms |
| `DSolve`HeatKernel` | the Cauchy problem for the 1-D heat equation on the whole line — `u_t == k u_xx` with `u(x,t0) == f(x)` — by the heat kernel: `u = 1/Sqrt[4 π k τ] Integrate[f(K) Exp[-(x−K)²/(4 k τ)], {K, -∞, ∞}]`, `τ = t−t0`. The Gaussian convolution is nonelementary, so the integral is kept unevaluated for a general `f`; the solution is verified at the kernel level (the heat kernel `G` solves `G_t == k G_xx`, so the convolution does), the initial condition holding by the kernel's convergence to a delta as `τ → 0+`. Also solved automatically by `DSolve`. Requires `k > 0`; declines backward-heat, second-order-in-time, advection, and reaction equations, and (v0.6498) any PDE with a term beyond `u_t` and `u_xx`, such as forcing or `u_xxxx`. Step data closes to an `Erf` form (`HeavisideTheta[x]` gives `1/2 (1 + Erf[x/(2 Sqrt[k t])])`) |
| `DSolve`EigenvalueProblem` | Sturm-Liouville `y'' + λ y == 0` on `[a,b]` with two homogeneous BCs (Dirichlet `y==0`, Neumann `y'==0`, or mixed) at two distinct points → the eigenvalue family + eigenfunctions: `{{λ -> ConditionalExpression[w_n², Element[C[1],Integers] && C[1]>=1], y -> Function[{x}, C[2] Sin/Cos[w_n(x-a)]]}}`, `w_n == n Pi/(b-a)` (same-type BCs) or `(2n-1)Pi/(2(b-a))` (mixed), `C[1]` the integer index, `C[2]` the amplitude. Every eigenpair is back-substitution verified under `C[1]` integer. **Pinned-only** (never misfires on an ordinary IVP/BVP). Constant weight only; Robin/periodic BCs and the `λ==0` Neumann mode are future |

**PDE substrate (v0.6949).** Every PDE method shares one set of helpers in
`dsolve_common.c`. They cover:

- the derivative terms and placeholders for **n** variables (`ds_pde_deriv`,
  `ds_pde_placeholders`, `ds_pde_multi_indices`);
- the condition splitter (`ds_pde_split_conditions`), which the wave, heat and
  initial-value runners now use in place of three private copies;
- the check of every condition against the user's own data (`ds_pde_conds_hold`).
  d'Alembert's answer is now checked against the given `f` and `g`, and the heat
  kernel's closed form against the PDE and `u(x, t0)`;
- the multi-argument arbitrary function `C[k][a1, …, am]`, which the verifier pins
  by arity.

A residual that `zero_test` cannot decide is judged by `PossibleZeroQ`, which
cancels inert integrals over the same range by linearity. The merge is cancel-only
(v0.6957): a group whose combined integrand is zero is dropped, and any other group
is left as it was. A merged nonzero integral would be a new atom, unrelated to the
same integrals elsewhere in the expression (inside an exponential, for example), so
an identically zero residual would read as nonzero. A PDE may pin a method
with `Method -> "<Name>"`, using the names of the pinned builtins without the
`DSolve`` prefix: `PDELinearFirstOrder`, `PDECharacteristics`, `PDEQuasilinear`,
`PDEClairaut`, `PDECharpit`, `PDELinearSecondOrder`, `PDEInitialValue`,
`PDECauchy`, `WaveDAlembert`, `HeatKernel`, and `SeparationOfVariables`, which is reachable
only this way. An ODE method name on a PDE, or a PDE method name on an ODE,
declines.

A **boundary-value problem** with multiple point conditions is fitted through the same
substrate as an IVP (each condition's `Solve` constraint on the generated constants). An
inconsistent / over-determined BVP (e.g. `y''+y==0, y[0]==1, y[Pi]==1`) returns `{}` (no
solution), matching Mathematica — distinct from an unhandled equation, which stays
symbolic. An under-determined BVP returns the family with its remaining free constant.

```
In[5]:= DSolve[y''[x] + 4 y'[x] + 5 y[x] == 0, y[x], x]
Out[5]= {{y[x] -> C[1] Cos[x] E^(-2 x) - C[2] Sin[x] E^(-2 x)}}

In[6]:= DSolve[y'''[x] + 4 y'[x] == 5 y[x], y[x], x]
Out[6]= {{y[x] -> C[1] E^x + C[2] E^(-1/2 x) Cos[1/2 Sqrt[19] x] - C[3] E^(-1/2 x) Sin[1/2 Sqrt[19] x]}}

In[7]:= DSolve[{y''[x] + y[x] == 0, y[0] == 0, y[Pi/2] == 1}, y[x], x]  (* BVP *)
Out[7]= {{y[x] -> Sin[x]}}

In[8]:= DSolve[y''[x] - (x^2 + 3) y[x] == 0, y[x], x]   (* Kovacic Case 1 *)
Out[8]= {{y[x] -> (C[1] (x^2)^(3/4) E^(1/2 x^2))/Sqrt[x] + (C[2] (x^2)^(1/4) HypergeometricPFQ[{1}, {1/2}, x^2] E^(-1/2 x^2))/Sqrt[x]}}

In[9]:= DSolve[y''[x] + Sin[x] y[x] == 0, y[x], x]       (* no closed form → unevaluated *)
Out[9]= DSolve[Derivative[2][y][x] + Sin[x] y[x] == 0, y[x], x]

In[10]:= DSolve[y''[x] + Sin[x] y[x] == 0, y[x], x, Method -> "PowerSeries"]  (* series only when pinned *)
Out[10]= {{y[x] -> C[1] + C[2] x - 1/6 C[1] x^3 - 1/12 C[2] x^4 + 1/120 C[1] x^5 + 1/180 (C[1] + C[2]) x^6 + O[x]^7}}

In[8]:= DSolve[x^2 y''[x] + 4 x y'[x] + 7 y[x] == 0, y[x], x]  (* Euler-Cauchy *)
Out[8]= {{y[x] -> (C[1] Cos[1/2 Sqrt[19] Log[x]])/x^(3/2) - (C[2] Sin[1/2 Sqrt[19] Log[x]])/x^(3/2)}}

In[9]:= DSolve[y''[x] - x y[x] == 0, y[x], x]  (* Airy *)
Out[9]= {{y[x] -> C[1] AiryAi[x] + C[2] AiryBi[x]}}

In[10]:= DSolve[x^2 y''[x] + x y'[x] + (x^2 - 4) y[x] == 0, y[x], x]  (* Bessel *)
Out[10]= {{y[x] -> C[1] BesselJ[2, x] + C[2] BesselY[2, x]}}

In[11]:= DSolve[y'[x] == (x + y[x])^2, y[x], x]   (* first-order substitution *)
Out[11]= {{y[x] -> -x - Tan[-C[1] - x]}}

In[12]:= DSolve[y[x] y''[x] == y'[x]^2, y[x], x]  (* 2nd-order autonomous, nonlinear *)
Out[12]= {{y[x] -> C[1] E^(C[2] x)}}

In[11]:= DSolve[{y'[x] == y[x] - 2 z[x], z'[x] == y[x] - z[x],
                 y[0] == 1, z[0] == 4}, {y[x], z[x]}, x]  (* system, complex eigenvalues *)
Out[11]= {{y[x] -> Cos[x] - 7 Sin[x], z[x] -> Sin[x] + 4 (Cos[x] - Sin[x])}}

In[12]:= DSolve[{y'[t] == 0, x'[t] + y[t] == 0}, {y[t], x[t]}, t]  (* defective + singular *)
Out[12]= {{y[t] -> C[1], x[t] -> C[2] - C[1] t}}

In[13]:= DSolve[{u'[t] == u[t] - v[t], v'[t] == u[t] + 3 v[t]}, {u[t], v[t]}, t]  (* defective, x e^{2t} *)
Out[13]= {{u[t] -> C[1] E^(2 t) - C[1] t E^(2 t) - C[2] t E^(2 t), v[t] -> C[2] E^(2 t) + C[1] t E^(2 t) + C[2] t E^(2 t)}}

In[14]:= DSolve[{y'[x] == (2 y[x] + z[x])/x, z'[x] == (y[x] + 2 z[x])/x}, {y, z}, x]  (* coupled variable-coeff *)
Out[14]= {{y -> Function[{x}, 1/2 x (C[1] - C[2] + C[1] x^2 + C[2] x^2)], z -> Function[{x}, 1/2 x (C[2] - C[1] + C[1] x^2 + C[2] x^2)]}}

In[15]:= DSolve[{y''[x] + y[x] == 0, y[0] == 1, y[Pi] == 1}, y, x]   (* inconsistent BVP *)
Out[15]= {}

In[16]:= DSolve`EigenvalueProblem[{y''[x] + w y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x]
Out[16]= {{w -> ConditionalExpression[C[1]^2, Element[C[1], Integers] && C[1] >= 1],
           y -> Function[{x}, C[2] Sin[C[1] x]]}}
```

Systems (`nfun > 1`) are dispatched through the cascade `DecoupleSystem`
(each equation involves one function — solve each scalar and renumber the
constants) → `TriangularSystem` (DAG dependency graph, forward substitution, at any
coefficient) → `LinearFirstOrderSystem` (constant-coefficient `Y' == A Y + b`, the
fundamental matrix `e^{Ax}` from `JordanDecomposition` — diagonalizable, defective, or
complex — with forcing by variation of parameters) → `LinearSystemVarCoeff`
(genuinely-coupled variable-coefficient `Y' == f(x) B Y + b(x)` via `t = ∫f dx`).

First-order linear PDEs (`DSolve[eqn, u, {x, y}]`) are solved by the method of
characteristics; the general solution carries an arbitrary function `C[1][ξ]`:

```
In[12]:= DSolve[D[u[t,x],t] + c D[u[t,x],x] == 0, u, {t,x}]  (* transport *)
Out[12]= {{u -> Function[{t, x}, C[1][-c t + x]]}}

In[13]:= DSolve[D[u[x,y],x] + 3 D[u[x,y],y] + u[x,y] == 1, u, {x,y}]
Out[13]= {{u -> Function[{x, y}, E^(-x) (E^x + C[1][-3 x + y])]}}
```

Homogeneous, constant-coefficient, principal-part-only **second-order** linear
PDEs are solved by operator factoring — the characteristic quadratic
`A λ² + B λ + C == 0` from the trial `u == f(v2 + λ v1)` — which yields two
arbitrary functions and covers all three discriminant types uniformly:

```
In[14]:= DSolve[D[u[t,x],{t,2}] == c^2 D[u[t,x],{x,2}], u, {t,x}]  (* wave/d'Alembert *)
Out[14]= {{u -> Function[{t, x}, C[1][-Sqrt[c^2] t + x] + C[2][Sqrt[c^2] t + x]]}}

In[15]:= DSolve[D[u[x,y],{x,2}] + D[u[x,y],{y,2}] == 0, u, {x,y}]  (* Laplace/elliptic *)
Out[15]= {{u -> Function[{x, y}, C[1][-I x + y] + C[2][I x + y]]}}
```

For an equation with a lower-order term or mixed derivative orders (the heat
equation `u_t == u_xx`, Helmholtz, ...), `DSolve`SeparationOfVariables` returns a
separated product mode `X(v1) Y(v2)` with the separation constant as a generated
constant (pinned-only — the general solution is a superposition over that
constant):

```
In[16]:= DSolve`SeparationOfVariables[D[u[x,t],t] == D[u[x,t],{x,2}], u, {x,t}]
Out[16]= {{u -> Function[{x, t}, E^(-C[3] t) (C[1] E^(-1/2 Sqrt[-4 C[3]] x) + C[2] E^(1/2 Sqrt[-4 C[3]] x))]}}
```

`PDEClassify[eqn, u, {v1, v2}]` classifies a second-order linear PDE by the
discriminant `Δ = B² − 4 A C` of its principal part `A u_{v1 v1} + B u_{v1 v2} +
C u_{v2 v2}` (only the highest-order terms matter): `"Hyperbolic"` (Δ>0),
`"Parabolic"` (Δ=0), `"Elliptic"` (Δ<0). A mixed-type / parameter-dependent
discriminant whose sign is not a decidable constant leaves the call unevaluated.

```
In[17]:= PDEClassify[D[u[t,x],{t,2}] == c^2 D[u[t,x],{x,2}] /. c -> 2, u, {t,x}]
Out[17]= "Hyperbolic"

In[18]:= {PDEClassify[D[u[x,t],t] == D[u[x,t],{x,2}], u, {x,t}],
          PDEClassify[D[u[x,y],{x,2}] + D[u[x,y],{y,2}] == 0, u, {x,y}]}
Out[18]= {"Parabolic", "Elliptic"}
```

The **initial-value problem** for the wave equation on the whole line is solved by
d'Alembert's formula — automatically, or via the pinned `DSolve`WaveDAlembert`:

```
In[19]:= DSolve[{D[u[x,t],{t,2}] == c^2 D[u[x,t],{x,2}], u[x,0] == f[x],
                 Derivative[0,1][u][x,0] == g[x]}, u, {x,t}]
Out[19]= {{u -> Function[{x, t}, 1/2 (f[Sqrt[c^2] t + x] + f[-Sqrt[c^2] t + x]) + Integrate[g[K], {K, -Sqrt[c^2] t + x, Sqrt[c^2] t + x}]/(2 Sqrt[c^2])]}}

In[20]:= DSolve[{D[u[x,t],{t,2}] == 4 D[u[x,t],{x,2}], u[x,0] == Sin[x],
                 Derivative[0,1][u][x,0] == 0}, u, {x,t}]
Out[20]= {{u -> Function[{x, t}, 1/2 (Sin[-2 t + x] + Sin[2 t + x])]}}
```

The **Cauchy problem** for the heat equation on the whole line is solved by the
heat kernel (the Gaussian convolution is nonelementary, so it is kept as an
integral — matching Mathematica for a general `f`):

```
In[21]:= DSolve[{D[u[x,t],t] == k D[u[x,t],{x,2}], u[x,0] == f[x]}, u, {x,t}]
Out[21]= {{u -> Function[{x, t}, 1/(2 Sqrt[Pi k t]) Integrate[f[K] E^(-(-K + x)^2/(4 k t)), {K, -Infinity, Infinity}]]}}
```

```
In[1]:= DSolve[y'[x] + y[x] == a Sin[x], y[x], x]
Out[1]= {{y[x] -> E^(-x) (C[1] + (-1/4 - 1/4*I) a E^((1 + I) x) + (-1/4 + 1/4*I) a E^((1 - I) x))}}

In[2]:= DSolve[{y'[x] == 3 y[x], y[0] == 5}, y[x], x]
Out[2]= {{y[x] -> 5 E^(3 x)}}

In[3]:= DSolve[{y'[x] == -3 y[x]^2, y[1] == 2}, y[x], x]
Out[3]= {{y[x] -> 1/(-5/2 + 3 x)}}

In[4]:= DSolve[y''[x] == 7, y, x]
Out[4]= {{y -> Function[{x}, C[1] + C[2] x + 7/2 x^2]}}
```

Options: `GeneratedParameters` (constant head, default `C`), `Assumptions`,
`Method`, `IncludeSingularSolutions`.

**v0.6037.**
- The constant-coefficient and Euler bases pair complex roots with the parameters taken real (`y'' + a^2 y == 0` has the Cos/Sin basis).
- Kummer's equation behind an exponential (`P = p0 + p1/x`, `Q = q0 + q1/x`) is solved with `E^(lambda x) {1F1, U}`.
- OperatorFactor bounds its polynomial ansatz by the Newton polygon at infinity.
- Linearizable tries linear reductions first and takes a trig kernel of y alone.
- Riccati no longer simplifies across an unevaluated integral.
- Undetermined coefficients verifies a structurally zero residual without Simplify, and keeps the raw `A Cos + B Sin` form.
- The integrating factor's exponents are simplified, and Exact drops a variable its coefficient only appears to depend on.
- IVP fits evaluate a basis that is singular at the point by PowerExpand (or a one-sided limit), and prefer real constants.

- **Conditions at a singular point** (v0.6490). When the general solution is
  infinite at a condition's point even after PowerExpand and a one-sided Limit (a
  pole or log of a basis member at a regular singular point: `Cos[x]/x`, `Log[r]`,
  `x^-2`), the condition is fitted from the Laurent/Puiseux expansion at the point:
  every principal-part coefficient and every Log coefficient of the constant term
  must vanish, and the Log-free constant term must equal the condition's value.
  Lane–Emden n = 1 `y'' + y + 2y'/x == 0, y(0) == 1, y'(0) == 0` gives `Sin[x]/x`
  (previously a stack overflow), n = 0 gives `1 - x^2/6`, Poiseuille flow
  `u'' + u'/r == -G/mu, u(R) == 0, u'(0) == 0` gives `G (R^2 - r^2)/(4 mu)`
  (previously `{}`).

**Answer forms (v0.6492).**
- A fitted IVP answer of a real equation is returned in real form when
  possible (`Sin[x]/x`).
- An autonomous first-order equation whose every y′-root integrates is
  answered implicitly in x and y, not parametrically (the brachistochrone).
- A constant factor shared by every term of an implicit relation is removed.
- Elliptic first integrals close in EllipticF (the pendulum).
- A constant fitted to Infinity at a singular point is never returned.

**PDE initial-value problems (`DSolve`PDEInitialValue`, v0.6496).** An
evolution PDE with initial data is solved by an invariant family of the data:
amplitude θ(t)·u0(x), shift u0(x − c t), or exponential polynomial
c0 Exp[Σ θ_m(t) x^m]. The family reduces the PDE to an ODE in t.
- Half-line problems with constant data are solved by the similarity variable
  y/√t.
- Time-harmonic boundary data gives the periodic steady state.
- `a u_xy + b E^(m u) == 0` (Liouville) has its general solution.
- Answers are verified by back-substitution.
- Examples: KdV, sine-Gordon, Fisher–KPP, Burgers, the heat and Schrödinger
  Gaussians, Lamb–Oseen, Taylor–Green, Stokes I/II.

## Integrate (rational-function integration, Phase 1-8d)

Definite integrals over an infinite range with inexact (decimal) coefficients are rationalised, integrated exactly and numericalised, so `Integrate[1/(x^2+1.5), {x, -Infinity, Infinity}]` is `2.5651` (the residue machinery's exact-zero tests do not hold for float poles). Piecewise integrands (`Abs`, `Sign`, `UnitStep`, `Boole`, `Piecewise`, `Max`, `Min`) whose branch switch is a transcendental root add the second Lambert (`ProductLog[-1, .]`) root and audit Solve's roots against a 400-point sign scan of the argument on finite ranges; a missed real root makes the integral decline (unevaluated) instead of choosing one branch for the whole range.

**Undecided breakpoints and bounds (issue #260).** A breakpoint may lie at an undecided position against a symbolic bound (`Integrate[UnitStep[1 - x], {x, 0, t}, Assumptions -> t > 0]`), or a symbolic breakpoint may lie at an undecided position against the bounds (`UnitStep[x - c]`). The piecewise stage then splits on the breakpoint's four placements: inside, inside a reversed range, below both bounds, above both bounds. It does the same for the order of two finite bounds. Each placement the assumptions do not refute is integrated under its own condition, and the values are combined into one flat `Piecewise`. So the example gives `Piecewise[{{1, 1 < t}}, t]`, and `Integrate[UnitStep[x - c], {x, 0, 3}]` gives `Piecewise[{{3 - c, 0 < c < 3}, {3, c <= 0}}, 0]`. A reversed numeric range is minus the forward one: `Integrate[UnitStep[1 - x], {x, 3, 0}]` is `-1` (it was `0`).

**`$Assumptions` and a Pythagorean pre-pass (#182, #183).** A definite `Integrate` with no `Assumptions` option uses `$Assumptions` (so `Assuming[t > 2, Integrate[Log[x], {x, 2, t}]]` is `2 - t - 2 Log[2] + t Log[t]`); an explicit option overrides it, and the indefinite form does not yet consume assumptions. An integrand with a `Plus` holding both a `Sin[u]^even` and a `Cos[u]^even` term (`a Cos[v]^2 + a Sin[v]^2`, `1/(r^2 Cos[t]^2 + r^2 Sin[t]^2)`) is first sent through `Simplify`, the result kept only when smaller: `Integrate[a Cos[v]^2 + a Sin[v]^2, {v, 0, 2 Pi}]` is `2 a Pi`, and `Integrate[1/(r^2 Cos[t]^2 + r^2 Sin[t]^2), {t, 0, 1}]` is `1/r^2`. The symmetry stage's half-interval descent is capped at three nested levels.

**Symbolic bounds, no assumptions (#181).** The gap split of audit wave 6 below also takes elementary integrands. Their real singular points are the poles plus the branch points: zeros of a `Log` argument or of a radicand (non-integer power), and `u = ±1` under `ArcSin`/`ArcCos`/`ArcTanh`. `Integrate[Log[x], {x, 2, t}]` is `ConditionalExpression[2 - t - 2 Log[2] + t Log[t], t > 0]`. A numeric bound sitting on a singular point is an improper endpoint of both neighbouring gaps. When a bound's symbol occurs in the integrand, `x = a + (b - a) u` maps the segment onto `[0, 1]`. Each radical or `Log` whose `u`-part keeps one sign on `(0, 1)` is split, using `(c g)^r = c^r g^r` and `Log[c g] = Log[c] + Log[g]` for `g > 0`, which hold for any `c`. When every term then separates into a parameter factor times a parameter-free integral, the answer holds for every parameter value: `Integrate[Sqrt[s^2 - x^2], {x, 0, s}]` is `(Pi s Sqrt[s^2])/4`. With a symbolic bound, Newton–Leibniz no longer reports a complex sample value as a divergence, and that sample now respects `Assumptions`, so `Integrate[Sqrt[1 - x^2], {x, 0, s}]` no longer raises a false `Integrate::idiv`.

**Audit wave 6.** (1) A rational integrand with numeric real poles and a symbolic bound gives a `ConditionalExpression`: the integral is taken with both bounds in each gap between poles, and the answer proved on most gaps (another gap joins when `Simplify` under its condition proves the difference 0) is returned with the condition naming them -- `Integrate[1/x, {x, a, b}]` is `ConditionalExpression[-Log[a] + Log[b], a < 0 && b < 0 || a > 0 && b > 0]`. (2) An antiderivative of an integrand without `I` that comes back in complex exponentials is rewritten exactly (`E^(p + I q) = E^p (Cos[q] + I Sin[q])`) when every `I` cancels: `Integrate[E^x Sin[x], x]` is `1/2 E^x (-Cos[x] + Sin[x])`. (3) The inexact round trip keeps the base of `E^u`: `Integrate[E^(-0.5 x), x]` is `-2. E^(-0.5 x)`.


**Audit wave 4.** `GenerateConditions -> False` drops the condition of a `ConditionalExpression` answer (`Integrate[E^(-a x), {x, 0, Infinity}, GenerateConditions -> False]` is `1/a`); `True`/`Automatic` keep the default. A call that does not evaluate without the option stays as written, with no further message; the indefinite form accepts and ignores `PrincipalValue`. The CRC table entries for `ArcCsch[a x]`, `x ArcCsch[a x]`, `x^n ArcCsch[a x]` and `ArcCsch[a x]/x^2` now hold for a x < 0 too (they were correct for a x > 0 only).


`Integrate[f, x]` is the public entry point for the rational-function
integrator implemented in `src/calculus/integrate.c` (System dispatcher) and
`src/calculus/intrat.c` (algorithm package).  Phase 1 of the
`IntegrateRational.m` port (see `docs/notes/plans/INTEGRATE_PLAN.md`) closes the
following classes of integrand:

A **list integrand** threads element-wise: `Integrate[{f1, ..., fn}, spec...]`
returns `{Integrate[f1, spec...], ..., Integrate[fn, spec...]}` for both the
indefinite `x` and the definite `{x, a, b}` / contour spec forms.  (`Integrate`
is deliberately not `Listable`, which would wrongly also thread over the range
spec; the integrand-only threading is handled explicitly.)

An **indefinite integral with one step or impulse factor of a linear argument**
(real-literal slope `c ≠ 0`; the point `x0` may be symbolic) is closed ahead of the
rest of the cascade (`Integrate` stage `01b UnitStep`):
`Integrate[g(x) UnitStep[c x + d], x] = (G(x) − G(x0)) UnitStep[c x + d]` with
`G = ∫g` — the **continuous** antiderivative, valid across `x0`, for either sign of
`c` (also for `HeavisideTheta`); `Integrate[g(x) DiracDelta[c x + d], x] =
g(x0)/|c| HeavisideTheta[x − x0]`. E.g. `Integrate[E^s UnitStep[s − a], s] =
(E^s − E^a) UnitStep[s − a]`, `Integrate[UnitStep[x − a] UnitStep[x − b], x]`
recurses. It declines when `G` does not close or is singular at `x0`
(`UnitStep[x]/x`), for a symbolic slope, and for a product of impulses. A product
with a *sum* factor carrying jumps (`g(x)(UnitStep[x−a] − UnitStep[x−b])`, a
step-pulse variation-of-parameters integrand) is expanded and closed term by term.

A **definite integral with a `DiracDelta[α x + β]` factor** uses the sifting
property (ahead of every other method): `Integrate[DiracDelta[α x+β] h(x),
{x,lo,hi}] -> (h /. x->x0)/|α| · B`, `x0 = −β/α`, where `B` is a
`HeavisideTheta[hi−x0]` step for a symbolic upper limit (the causal convention —
the full step even when `x0=lo`) and `1 / 0 / ½` (interior / outside / at an
endpoint) for numeric limits.  A sum integrand (`1 + δ`, `t + δ`, `δ + cos`) is
split by linearity, sifting each impulse and re-integrating the remainder.  A
nonlinear argument uses the composition rule `Σ_r h(r)/|g'(r)| · B(r)` over the
roots of `g` in `[lo, hi]` (found by `Reduce`, so `DiracDelta[Sin[x]]` on
`[-1, 1]` sifts at `0` alone): `Integrate[DiracDelta[x^2 - 4], {x, -3, 3}] = 1/2`.
A delta free of `x` is a constant factor (`Integrate[DiracDelta[x] DiracDelta[y],
{x, -1, 1}] = DiracDelta[y]`), and `DiracDelta[x, y]` is split into
`DiracDelta[x] DiracDelta[y]`.  When the sifting declines with an impulse in `x`
still present — a multiple root (`DiracDelta[x^2]`), two impulses in `x`, an
undecided endpoint — the integral stays unevaluated (the other methods would read
the inert delta as 0 almost everywhere).  An empty interval integrates to `0`.  `DiracDelta` is otherwise inert, so these
never change an existing result — they are the sole source of a value for such
inputs (used by `DSolve`'s Green's-function solutions of impulse-forced ODEs).

- **Polynomials in `x`** — term-by-term integration via
  `Integrate`IntegratePolynomial`: `a x^n -> a x^(n+1)/(n+1)` for
  `n != -1`, `a/x -> a Log[x]`.
- **Improper rational functions** — split into polynomial part +
  proper rational via `PolynomialQuotientRemainder`.
- **Repeated roots** — Mack's linear Hermite reduction
  (`Integrate`HermiteReduce`) extracts the rational part `g` such
  that `f = D[g, x] + h` with `Denominator[h]` squarefree
  (Bronstein, *Symbolic Integration I*, p. 44).
- **Derivative-recognition fast path** — when the residual `h` has
  the form `c * D'/D^k` with `c` free of `x` and `k >= 1`, emits the
  closed form `c Log[D]` (k=1) or `-c/((k-1) D^(k-1))` (k>=2).
- **Per-summand Apart loop** — Phase 5 splits the squarefree-
  denominator residual via `Apart` and dispatches each summand
  independently through the derivative-recognition / LRT /
  LogToReal stack, after `ExtractConstants` factors out scalar
  prefactors.  The integral closes only when every piece closes.
- **Lazard-Rioboo-Trager log part with bounded-Solve closure** —
  Phase 2 / 4 run `Integrate`IntRationalLogPart` on the squarefree-
  denominator residual; every resulting `(Q_i, S_i)` pair is then
  dispatched through `Integrate`LogToReal`.  Closure scope:
  - Linear factor `t - α`: contributes `α Log[S_i(α, x)]`.
  - Quadratic factor with positive discriminant: two real roots,
    two `Log` terms.
  - Quadratic factor with negative discriminant (the ArcTan family):
    complex conjugate pair `u ± I v`, contributes
    `u Log[A^2 + B^2] + v LogToAtan[A, B, x]` (Bronstein, *Symbolic
    Integration I*, p. 63 — Rioboo's complex-to-real conversion).
  - Higher-degree irreducible-over-Q factors fall through to
    `Integrate`NaiveLogPart` (Phase 8b/c) — never to a
    speculative-extension retry.  Algebraic-extension closure is
    deferred to `solve.c` / `ToRadicals`.
- **Phase 8b — NaiveLogPart RootSum fallback** —
  `Integrate`NaiveLogPart[f, x]` returns the held-symbolic
  `RootSum[Function[t, d(t)], Function[t, a(t) Log(x - t) / d'(t)]]`
  representation of the log part, mirroring the Lagrange / Bronstein
  closed form `int a/d dx = sum_α a(α) Log(x - α) / d'(α)`.  This is
  universal — every proper rational integrand admits this form, with
  derivatives flowing through the body via the `D[RootSum, x]` rule
  in `src/calculus/deriv.c`.  See `src/root.c` for the held `Root` and
  `RootSum` constructs.  `RootSum` is `{Protected}`, as in the reference
  (v0.7382; it was HoldAll): its arguments evaluate, `Function` holding its own
  body, so a `Function`-valued symbol is its `Function` — held, it reached `D`
  as a bare symbol and `D[RootSum[p, g], x]` was 0.  Direct port of
  `IntegrateRational.m:1116-1124`.  `RootSum[Function[t, d], Function[t, R(t)/(x - t)]]`
  now also evaluates to the closed rational form `A(x)/d(x)` for a *general*
  rational body — by the Rothstein–Trager reduction `A = R d' mod d` (guarded on
  `d` squarefree), not only when the numerator is pre-divided by `d'` — and a
  `Function`-valued symbol argument is resolved.  The closed form extends to any
  linear denominator `L(t) = c₁ t + c₀` (pole `ρ = −c₀/c₁`), so an `(x + t)`
  denominator closes too.  `N[RootSum[…]]` sums the body over the numericalized
  roots, so a `Log` logand or other non-rational body evaluates numerically
  (docs/notes/MATHILDA_DIVERGENCES.md A12).  A literal `Function` argument whose body is `Evaluate[...]` is evaluated
  (when RootSum was HoldAll the `Evaluate` was otherwise never honoured):
  `With[{v = a - b t}, RootSum[p, Function[Evaluate[# Log[v /. t -> #]]]]]` is
  `RootSum[p, Log[a - b #1] #1 &]`, and its derivative is a derivative rather
  than `Derivative[1][Evaluate][...]`.
- **Phase 8c — NaiveLogPart wired as universal LogToReal fallback** —
  the closure preference becomes
    1. `IntRationalLogPart -> LogToReal` (real elementary form),
    2. linear-Q closer (`Log + ArcTanh` combination),
    3. `NaiveLogPart` (held `RootSum` form),
  with step 3 universal so `try_lrt_close` never returns NULL for a
  well-formed proper rational input.
- **Phase 8d-bonus — radical-form root expansion** —
  the tail of `NaiveLogPart` runs `expand_simple_rootsum`: when
  `d(t)` is one of the polynomial shapes whose roots have an explicit
  radical-formula closed form (linear / quadratic / biquadratic), the
  `RootSum` is expanded in place to a `Plus` of `body` evaluated at
  each root via the quadratic formula and `Sqrt`.  Higher-degree
  factors stay in held `RootSum` form until `solve.c` is implemented.
- **Stability fixes surfaced by the corpus runs** — the two corpora
  exercised numeric and recursive paths the unit tests had never
  reached, and ran into two distinct child-process crash classes:
  - **Plus/Times BigInt-Rational** (`src/plus.c`, `src/times.c`):
    `add_numbers` and `multiply_numbers` had fast paths only for
    `Rational[Integer, Integer]` and returned `NULL` on
    `Rational[BigInt, ...]` operands (which arose from the
    intermediate resultant computations).  The callers in
    `builtin_plus` / `builtin_times` then dereferenced the NULL
    via `is_overflow()`.  Both helpers now fall through to a
    generic GMP rational add/multiply that recognises any
    combination of `Integer / BigInt / Rational[Integer-or-BigInt,
    Integer-or-BigInt]`, and the callers defensively re-stash the
    operand on a NULL return.  Locked in by
    `tests/test_bigint.c::test_plus_rational_with_bigint_parts`.
  - **`is_zero_poly` recursion bound** (`src/poly/poly.c`):
    `is_zero_poly`'s deep path recurses on each coefficient
    returned by `CoefficientList(expanded, vars[0])`, which
    normally strips one variable per descent.  When `vars[0]` is
    an algebraic constant like `Sqrt[5]` and the polynomial mixes
    several radicals (`Sqrt[5]`, `Sqrt[21]`, `Sqrt[105]`, …),
    `CoefficientList` does not actually strip the variable and
    the recursion sees the same expression again, overflowing the
    C stack.  Threading a `depth` argument and bailing out
    conservatively (returning `false`) at depth 32 keeps the
    function correct on every genuine polynomial while preventing
    SIGSEGV on opaque algebraic-coefficient inputs.

Combined effect on the `IntegrateRationalTests.m` corpus: the
remaining child crashes from earlier runs are eliminated, while
`diff_nonzero` stays at the documented baseline of 1.
- **Phase 6 LogToArcTanh post-processing** — pairs of
  `c Log[A] + c Log[B]` collapse to `c Log[A B]`; sign-paired
  `c Log[A] - c Log[B]` go to `c Log[A/B]` or
  `2 c ArcTanh[(A + B)/(B - A)]` when the simplified argument is
  rational in x.  Beautifies the output without affecting
  differentiation.
  - **Only where it is real.** `ArcTanh[g]` is real exactly for `|g| < 1`. An
    `ArcTanh[g]` in the final answer (in the user's variable, so also after a
    substitution such as `u = E^x`) whose argument is real with `|g| > 1` at
    every real probe goes back to a real form with the same derivative: the
    logarithms `(1/2) (Log[n + d] - Log[n - d])`, `g = n/d` (content and
    constants dropped, `Log[E^h] = h`). When those logarithms would carry an
    algebraic constant (`Log[3 + 2 Sqrt[2] + u^2]`), `ArcTanh[1/g]` is taken if the
    whole answer is strictly smaller with it. `Integrate[1/(1 + E^x), x]` is
    `x - Log[1 + E^x]` (was `-2 ArcTanh[1 + 2 E^x]`, complex for every real x),
    `Integrate[x/((x^2 + 1) (x^2 + 2)), x]` is `1/2 Log[1 + x^2] - 1/2 Log[2 + x^2]`
    (was `-ArcTanh[3 + 2 x^2]`), and `Integrate[(1 + E^x - E^x x)/(1 + E^x)^2, x]` is
    `x/(1 + E^x)`, the logarithms cancelling the rest of the answer.
    `ArcTanh[x]` for `1/(1 - x^2)` and `-2 ArcTanh[1 + 2 u]` for `1/(u^2 + u)`
    stay: each is real on an interval.
- **Complex coefficients** (v0.6508). Rioboo's `LogToReal` turns the log sum
  over a conjugate-closed set of residues into real `ArcTan`/`Log` terms. That
  is valid only when the coefficients are real.
  - **The bug.** With `I` among the integrand's coefficients, the
    conjugate-pair branch cancelled against itself.
    `Integrate[1/(x^2 + I), x]` was `0`. `1/(x^2 + I x + 1)`, `1/(x^3 + I)` and
    `(x + I)/(x^2 + 2 x + 2 + I)` gave nonzero but wrong answers, as did 53 of
    158 random Gaussian-coefficient integrands.
  - **The fix.** Such an integrand now takes the plain complex log sum: first
    the linear closer, then `NaiveLogPart`. `NaiveLogPart`'s root expansion now
    also accepts symbolic parameters for a complex linear or quadratic factor,
    so `1/(x^2 + I a)` keeps a closed form.
  - **Examples.** `Integrate[1/(x^2 + I), x]` is
    `-(2 ArcTanh[(2 x)/Sqrt[-4*I]])/Sqrt[-4*I]`.
  - **The transcendental callers** (v0.6593). They kept `LogToReal` on complex pairs
    until v0.6593, and it had the same defect there:
    `Integrate`TranscendentalLogPart[1, I + t^2, t, z, 2 t, {u}]` was `0`.
    LogToReal's precondition is that the residue factors are closed under complex
    conjugation. The trig callers (`t = E^(I x)`) satisfy it and keep LogToReal's
    real reconstruction. A factor with a non-real coefficient and no conjugate among
    the factors (`1 + 4 I z^2`) does not, and then the log part is the RootSum,
    written out for factors of degree 1 or 2 (v0.6599). v0.6593 declined on every
    non-real coefficient instead, which made
    `Integrate[Log[61/36 - 5/3 Cos[2 x]] Sin[x] Sin[9 x], {x, 0, Pi}]` run past 100 s
    (5 s before and after).
- **Algebraic constants in normal form** (v0.6506, `intsimp_reduce_algebraic_constants`).
  The log part computes with algebraic constants (`Sqrt[2]`, `2^(1/4)`, nested
  radicals) and nothing rationalises them, so the answers used to carry
  unreduced quotients. For example, `Integrate[1/(x^2 + 3 + 2 Sqrt[2]), x]` was
  `(4 ArcTan[(3 x + 2 Sqrt[2] x)/(7 + 5 Sqrt[2])])/(12 + 8 Sqrt[2]) + (4 Sqrt[2] ArcTan[(3 x + 2 Sqrt[2] x)/(7 + 5 Sqrt[2])])/(12 + 8 Sqrt[2])`
  (leaf count 82). It is now `(-1 + Sqrt[2]) ArcTan[(-1 + Sqrt[2]) x]` (18).
  The final pass, run before the sign normalisation, does three things:
  - It writes each `Log`/`ArcTan`/`ArcTanh` argument as a polynomial in x, or
    as a ratio with a monic denominator.
  - It puts every coefficient in normal form. In a quadratic field it uses
    `RootReduce`. Past degree 2 `RootReduce` answers a `Root` object, so the
    pass converts that back with `ToRadicals` and denests the quadratic surds:
    `1/(x^2 + 5 - 2 Sqrt[6])` gives `(Sqrt[2] + Sqrt[3]) ArcTan[(Sqrt[2] + Sqrt[3]) x]`.
  - It merges terms that share a kernel. The #133 answer is now
    `(1/2 + 1/Sqrt[2]) ArcTan[-1 + Sqrt[2] x] + (-1/2 + 1/Sqrt[2]) ArcTan[1 + Sqrt[2] x]`.

  Each rewrite is an exact identity. A coefficient is replaced only by a
  radical form (never a `Root`) that is no larger, and the answer is kept only
  if its leaf count does not grow. Answers with rational, symbolic or inexact
  coefficients are unchanged (`ArcTan[x/Sqrt[2]]/Sqrt[2]`,
  `ArcTan[x/Sqrt[a]]/Sqrt[a]`). Cost: about 2% on a biquadratic-quartic sweep;
  `Simplify` would have doubled it.
- **Phase 7 ArcTan/ArcTanh sign normalisation and option parsing** —
  the final pass strips a leading minus sign from `ArcTan` and
  `ArcTanh` arguments (`ArcTan[-arg] -> -ArcTan[arg]`).  The package
  entry `Integrate`BronsteinRational[f, x, opts...]` accepts trailing
  `Rule` options:
  - `"PFD" -> True | False` (default True) — toggles the per-summand
    Apart loop;
  - `"LogToArcTan" -> True | False` (default True) — toggles the
    Phase 6 post-processing;
  - `"Radicals" -> True | False` (default False) — reserved for
    future `ToRadicals` integration;
  - `Extension -> alpha` — reserved for future use; currently
    advisory.
  Options are stripped before dispatch — Phase 7 keeps them advisory
  while the algorithmic path uses the Mathematica defaults.
- **Post-method normalisation of radical antiderivatives
  (`intsimp_finalize`)** — closed antiderivatives carrying a
  `Power[f(x), p/q]` of the integration variable pass through one final
  cleanup at the `builtin_integrate` chokepoint
  (`src/calculus/intsimp.c`); non-radical and partially-closed results
  are left exactly as the method produced them. For radical results:
  x-free reciprocal/product powers over a positive base are flattened
  (`(1/a)^(2/3) -> a^(-2/3)`, branch-safe because only x-free,
  positive-base subexpressions are `PowerExpand`-ed); the algebraic part
  is recombined with its `Numerator` / `Denominator` `Expand`-ed so
  integer-power compounds collapse in x
  (`6 a^4 - 12 a^3 (a+b x) + 6 a^2 (a+b x)^2 -> 6 a^2 b^2 x^2`, gated to
  fire only when it strictly shrinks); and inverse-trig arguments are
  distributed and sign-normalised, and summands sharing one x-dependent
  kernel are merged over their symbolic coefficients (`Cancel[Together[...]]`,
  kept only when no larger), so a combination that cancels is removed:
  `Integrate[(x + r c - r)/Sqrt[-((x + r c) (x + r c - 2 r))], x]` is
  `-Sqrt[-((c r + x) (-2 r + c r + x))]`, where it carried
  `-((2 r - 2 c r)/2) ArcTan[g] - (-r + c r) ArcTan[g]`. This is why
  `Integrate[1/(x^3 (a+b x)^(1/3)), x]` returns the compact
  `(4 (a+b x)^(5/3) - 7 a (a+b x)^(2/3))/(6 a^2 x^2) + ...` form.
  Before that, for every closed result (radical or not), an exponential
  whose exponent has summands `c Log[b]` (b depending on x, c free of x) is
  split: `E^(a + c Log[b]) -> E^a b^c`, an identity for all complex values
  because `b^c` is defined as `E^(c Log[b])`. Held bodies (a `RootSum`'s
  `Function`) are not entered. So `Integrate[x^(k-1) E^(x^k), x]` is
  `E^(x^k)/k`; ParallelMixedTower, working in a transformed variable, had
  answered `E^(x^k + (-1 + k) Log[x] - k Log[x]) x/k`.

Inputs whose denominator is real-irreducible-over-Q with degree > 4
or non-biquadratic degree 4 close in held `RootSum` form rather than
unevaluated — see Phase 8b / 8c above.  Phase 8a-bonus emits
`Integrate::inexact` and bubbles back unevaluated when the integrand
contains a real-valued constant that cannot be coerced to an exact
rational by `Rationalize` (e.g. `N[Pi]`); `4.5` and `3.125`-style
exact-rational floats are silently coerced and processed.

**Kernel cancellation (issue #172).** Before the cascade, an integrand with
a transcendental kernel in a denominator is written with each of its kernels
(maximal `x`-dependent subterms not built by `+`, `*` or an integer power:
`Erf[u]`, `E^u`, `Log[u]`, `Sqrt[u]`, ...) as an independent symbol and put
over a common denominator with `Together`.  When that drops a kernel, and the
back-substituted form has strictly fewer kernels than the original, the
reduced integrand is integrated instead: the integrand lies in a smaller field,
and every tower-based stage is cheaper there.
`1.5/(E^(0.5 y^2) (1.88 Erf[r y] - 1.88 Erf[r (y - 1.5)])) (0.3 Erf[r y] - 0.3 Erf[r (y - 1.5)])`
with `r = 0.7071067811865476` is `45/188 E^(-y^2/2)`, an `Erf`.  Over the
larger field the rationalised `r^2` (not `1/2`) made the Risch tower write two
`Erf` derivatives as `t^2982076586042449` and `t^2982076586042450` of one
generator, and the process aborted.

**Inexact integrand handling**:
```mathematica
In[?]:= Integrate[1/(4.5 x^4 - 3.125), x]
        (* Rationalize coerces 4.5 -> 9/2, 3.125 -> 25/8, then
           closes via the standard pipeline. *)

In[?]:= Integrate[1/(4.5 x^4 - N[Pi]), x]
        Integrate::inexact: Integrand contains inexact numbers...
Out[?]= Integrate[1/(-3.14159 + 4.5 x^4), x]  (* unevaluated *)
```

**Comprehensive corpus runner** (Phase 8d/8e):
`tests/test_intrat_corpus.c` loads any `IntegrateRational` test
corpus file at runtime via Mathilda's own `Get[]`, runs every
`{integrand, var, ...}` entry through the rational integrator using
fork-per-case isolation, and classifies the result via differential
check.  Two CTest entries are wired:
- `intrat_corpus_tests` — RUBI corpus `IntegrateRationalTests.m`
  (113 reference cases with optimal antiderivatives).
- `intrat_inline_corpus_tests` — `IntegrateRationalInlineCases.m`
  generated from the inline `(*IntegrateRational[...]*)` test cells
  in `IntegrateRational.m` via `tools/extract_inline_cases.py`
  (96 cases).

Per-case strict 10 s wall-clock cap (child SIGALRMs at 10 s; the
parent SIGKILLs at the same deadline).  The corpus runner is the
public progress dashboard for the rational integrator: each phase
that lands new closure machinery moves cases out of TIMEOUT /
RootSum into `diff_zero` (closed in real elementary form, with
`D[result, x] - integrand` reducing to 0).  The
`CORPUS_DIFF_NONZERO_BASELINE` constant in the test source is the
high-water mark of known-broken cases — improvements drive it
monotonically down.

**Features**:
- `Protected`, `Listable`.
- Eleven-stage dispatch cascade (`DerivativeDivides`, `LinearRadicals`,
  `QuadraticRadicals` and `LinearRatioRadicals` added 2026-06-06; `Weierstrass`
  added 2026-06-09; `ChebychevAlgebraic` and `GoursatAlgebraic` added 2026-06-29; `GoursatAlgebraic`
  replaced by `GeneralisedGoursat` 2026-11-28):
  `Integrate[f, x]` (Method -> Automatic, default) tries each subroutine in
  order and returns the first non-`NULL` result:

  **Execution order (as of v0.191):** the Goursat stage (item 7
  below; `GeneralisedGoursat` since 2026-11-28) now runs **last**, after `ParallelMixedTower` (item 13) — Goursat is
  the deterministic specialist for pseudo-elliptic `F/R^p`, so every general
  method is given first crack at any integrand it also handles.  To keep that
  reorder cheap, the three *search* stages that otherwise grind for tens of
  seconds on such an integrand before declining — `try_linearity`'s
  product-over-sum split, `DerivativeDivides`'s Eliminate/Solve branch-search,
  and `ParallelMixedTower`'s tower search — are skipped when `f` carries a
  fractional power of a degree-≥3 polynomial in `x` (the pseudo-elliptic shape),
  so it reaches the Goursat stage promptly (e.g.
  `(x-1)/((x+2) Sqrt[x^3-1])` and `(x^4+2x^3-4)/(x^2 Sqrt[(x^2-1)(x^2-4)])` went
  from an effective hang / 45 s to ~0.07 s).  Only the outermost radicals
  count, and only a flat one (its radicand free of radicals in `x`): the inner
  radicand of a nested radical is not the integrand's curve, so
  `(x^3 + Sqrt[x^6 - 1])^(1/3)` (the conic `y^2 = X^2 - 1` in `X = x^3`) is not
  gated and reaches `ParallelMixedTower`, which closes it (twelve DDI nested
  integrands were left unevaluated before).  Derivative-divides still runs its
  cheap **direct-quotient** fold on those (so `x^2/(x^3-1)^(1/3)` is unaffected),
  and the explicit `Method -> "ParallelMixedTower"` is not gated.  The item
  numbers below group methods by kind and are unchanged.
  `DerivativeDivides` also runs only its direct-quotient pass when the
  square-root radicals together define an elliptic (or higher-genus) curve
  although no single radicand is a cubic: the product of the radicands'
  numerators and denominators has an odd-multiplicity part of degree ≥ 3.
  On `Sqrt[z/((z - 1)(z - 2))]` the Eliminate/Solve pass tried the shift
  kernels `z − 1`, `z − 2`, `1/(z − 1)`, `1/(z − 2)`; each only rewrote the
  same elliptic integrand in `u`, and each Solve branch paid a full cascade
  descent, 13–16 s in all that `TimeConstraint` did not bound. The indefinite
  integral now declines in about 0.3 s, and the definite Roach 2008 #29,
  `Integrate[Sqrt[z/((z - 1)(z - 2))], {z, 2, 3}]`, closes in about 1 s
  (18 s before, 55–90 s under load) through the elliptic stage. The other
  two gated stages (linearity's split, ParallelMixedTower) keep the polynomial
  test.

  **Symbolic-exponent power times an exponential (as of v0.253).** A dedicated
  recogniser sits just after the Fresnel row, ahead of every general stage:

      Integrate[x^p E^(a x^m), x]  ==  -(1/m) x^(p+1) w^(-s) Gamma[s, w],  w = -a x^m,  s = (p+1)/m

  gated to a **symbolic** exponent `p` (`m` a positive integer, `a` free of `x`) and
  emitted only behind an exact differentiate-back certificate.  It exists because the
  general stages do not merely decline on this shape, they *search*:
  `Integrate[x^n E^(-x), x]` cost a measured 12.9 s to come back unevaluated, and
  `Integrate[x^n E^(-x^2), x]` 12.4 s; both are now ~0.03 s, and
  `DSolve[y'' - y == x^n, y, x]` — whose variation-of-parameters particular is exactly
  that pair of integrals — went from an 8 s abort to a closed form in 0.09 s.  A
  **numeric** exponent is deliberately left to the stages below, which give the
  elementary answer for a non-negative integer `p` and the cleaner `Erf` form
  otherwise.  The form is branch-exact (v0.6956): the prefactor `x^(p+1) w^(-s)` has
  derivative exactly 0 and `w^(-s) w^(s-1) == w^(-1)` for every `w`, so it
  differentiates back on every branch, certified by `Simplify` and then
  `PossibleZeroQ`.  Until v0.6956 the prefactor was `(-a)^(-s)`, which is correct only
  under `(-a x^m)^k == (-a)^k x^(m k)`, false for principal powers, and a
  `PowerExpand` certificate pass accepted it: `Integrate[x^k E^(-a x), x]` was
  `-a^(-1-k) Gamma[1+k, a x]`, whose derivative at `a = -1, x = -2, k = 1/2` is
  `-Sqrt[2] I` against `Sqrt[2] I`.  It is now `-x^(1+k) (a x)^(-1-k) Gamma[1+k, a x]`.

  **Symbolic powers of transcendental functions skip the ParallelMixed stages
  (v0.6956).** In the Automatic cascade, `ParallelMixedTower` and
  `ParallelMixedSpecial` decline at once on an integrand containing `g(x)^p` with `p`
  symbolic (free of `x`, not a number) and `g` transcendental in `x` (`Sin[l x]^n`,
  `Log[l x]^k`, `ArcSin[b x]^-k`). Such a power lies in no finitely generated
  differential field the stages search, so they could only exhaust their budgets:
  10 s on `Sin[l x]^n`, 45 s on `ArcSin[b x]^-k`, each a decline. Now 0.04–0.2 s.
  The elementary closes of such powers (`Sin[x]^n Cos[x]`, `Log[x]^n/x`) are
  `DerivativeDivides'`, earlier in the cascade. An explicit `Method ->` still runs
  the stage.

  **A power times `Exp`/`Sin`/`Cos`/`Sinh`/`Cosh` of `c x^q` (v0.6588).** The same
  stage now covers `K x^p T(c x^q)` for any exact nonzero rational `q` and `p` exact or
  symbolic, through

      Integrate[x^p E^(a x^q), x]  ==  -(1/q) x^(p+1) w^(-s) Gamma[s, w],  w = -a x^q,  s = (p+1)/q

  with `Sin`, `Cos`, `Sinh` and `Cosh` written as the two exponentials `E^(±I c x^q)` or
  `E^(±c x^q)`. This form holds on **every** branch, so no `PowerExpand` pass is
  needed: the prefactor `x^(p+1) w^(-s)` has derivative zero (`w' = q w/x`), and the two
  powers of the same `w` cancel. The diff-back is `Simplify`, then `PossibleZeroQ`. The
  stage declines when `2s` is an integer, where the answer is elementary, an
  exponential integral, or an `Erf`/`Fresnel` form that the later stages spell as
  expected. `Integrate[Sin[x^(3/2)], x]` used to go through the Meijer G tail (3.6–4.4
  s, a `HypergeometricPFQ`, close to that stage's 5 s budget). It is now
  `-I/2 (-2 x Gamma[2/3, -I x^(3/2)]/(3 (-I x^(3/2))^(2/3)) + 2 x Gamma[2/3, I x^(3/2)]/(3 (I x^(3/2))^(2/3)))`
  in 0.07 s, FriCAS's form. The same applies to `Sin[x^3]` (0.06 s, was 3.6 s),
  `Cos[x^(5/2)]`, `E^(-2 x^(5/3))`, `Sin[x]/x^(1/3)` and `x^n Sin[x^3]`.

  **A special-function factor by parts (v0.6650).** A `SpecialByParts` stage runs right
  after `LogByParts`. It handles `c S K` with exactly one factor `S` in `ExpIntegralEi`,
  `Erf`, `Erfi`, `Erfc`, `LogIntegral` (an x-dependent argument) and `K` free of special
  functions:

      Integrate[S K, x]  ==  S V - Integrate[V S', x],   V = Integrate[K, x] elementary

  `S'` is elementary, so `V S'` is too, and the cascade often closes it with another special
  function: `Integrate[E^x ExpIntegralEi[x], x] = E^x ExpIntegralEi[x] - ExpIntegralEi[2 x]`,
  `Integrate[Log[x] LogIntegral[x], x] = (x Log[x] - x) LogIntegral[x] - x^2/2 +
  ExpIntegralEi[2 Log[x]]`. Both sub-integrals run with the heavy tail stages suppressed;
  the answer is accepted only on `PossibleZeroQ[D[F, x] - f]`.

  **Exponential spelling and `Log` by parts with `V = x` (v0.6691).** Stage "15c
  ExpRewrite" runs after `SpecialByParts` and has two routes:
  - A hyperbolic integrand is integrated once as `Expand[Together[TrigToExp[f]]]`.
    `x^2 Tanh[x^2]/(1 + Tanh[x^2])` is `x^2/2 - x^2 E^(-2 x^2)/2`, which gives an `Erf`
    answer, and `Log[1 + x]/(1 + Coth[x])` gives an `ExpIntegralEi` answer.
  - `c Log[g]`, with g carrying a trig or hyperbolic kernel, is integrated by parts as
    `c (x Log[g] - Integrate[x g'/g, x])`. `Log[Tan[x]/x]` leaves `x Csc[x] Sec[x] - 1`,
    which the polylogarithm ladder closes.

  Each inner integral has a budget (`Integrate`$ExpRewriteBudget`, 1 s), and the answer is
  accepted only once it is verified against `f`.

  **Linearity and special answers (v0.6691).** When `Linearity`'s term-by-term sum brings in
  a special function the integrand lacks, the pieces were non-elementary, but their sum may
  still be elementary. `D[-x E^(2 x + x^2)]` came back with four Erf/Erfi terms. The whole
  integrand then goes once to the Risch decision: `RischTranscendental`, or `Bronstein` when
  there is a radical. A verified answer with no special head replaces the special one.
  The stages that answer only the user's own integrand (the exponential-tower
  polylogarithm engines, `PolyLogLadder`'s exponential route) treat a `Linearity`
  summand as the user's integrand: they gate on the user's variable
  (`integrate_in_user_variable`), not on the nesting depth, so a sum of special and
  elementary pieces closes term by term (`x E^x/(E^x-1) + 1/x`, `+ E^(-x^2)`,
  `+ Sin[x]`, `E^x/x + x E^x/(E^x-1)`, `x^2/(E^x-1) + 1/x`).

  **`Log` times a trig/hyperbolic kernel (as of v0.343).** A `LogByParts` stage sits
  after the cheap elementary stages (`DerivativeDivides` / `RischTranscendental` /
  `CRCTable`) and before the `ParallelMixedTower` / `ParallelMixedSpecial` tail:

      Integrate[Log[g] K, x]  ==  Log[g] V - Integrate[V (g'/g), x],   V = Integrate[K, x]

  for an integrand `c Log[g(x)] K(x)` with exactly one `Log` factor, `K` free of `Log`
  and carrying a trig/hyperbolic kernel of `x`.  On this family `V` is an elementary trig
  antiderivative and `V (g'/g) = (trig)/x` closes to `SinIntegral`/`CosIntegral`.  It
  exists because a `Log·trig` integrand is outside every cheap stage and the special
  stage *searches*: `Integrate[Log[x] Sin[x], x]` cost ~4.7 s to close (the sibling
  `x^3 Sin[x] Log[x]^2` ~12 s), so `DSolve[y'' + 4y == Log[x], y, x]` — whose VoP
  particular is exactly `Integrate[Log[x] Sin[2x], x]` and `Integrate[Log[x] Cos[2x], x]`
  — took ~9.4 s; both integrals are now ~0.09 s and the ODE 0.35 s, the answer unchanged.
  The cascade's "first non-`NULL` wins" rule means the stage only ever sees integrands the
  cheap stages declined (nothing already-fast is perturbed), and its recursive
  sub-integrals suppress the heavy tail (`g_integrate_no_special`) so a `Log·trig` case
  whose by-parts residual is itself non-elementary declines promptly rather than searching
  `ParallelMixedSpecial` twice.  Emitted only behind an exact `Simplify` differentiate-back
  certificate (`Sinc[z]` from `D[SinIntegral[z]]` rewritten to `Sin[z]/z` first).

  **Execution order (as of v0.238):** `ParallelMixedSpecial` (item 14) is now the
  **last** stage, after Goursat.  It is the only stage that may answer with a
  *non-elementary* function — `ExpIntegralEi`, `Erf`, the elliptic family — and an
  elementary antiderivative is always the better answer, so every stage that can
  produce one (Goursat's pseudo-elliptic reductions included) is given first
  crack.  Being a general search, it also costs least where it is reached only by
  integrands nothing cheaper could close.  Unlike `ParallelMixedTower` it is
  **not** gated off the pseudo-elliptic shape: that gate keeps the
  elementary-only stage away from a genus>0 `F/R^p` curve, on which it grinds and
  closes nothing, and an elliptic pencil is exactly what this stage *does* close
  (`1/Sqrt[x^3-x]` → `-Sqrt[2] EllipticF[ArcSin[Sqrt[2]/Sqrt[1+x]], 1/2]`).  The
  cascade calls only its complete-answer surface, so plain `Integrate[f, x]` can
  never return a partial `answer + Inactive[Integrate][remainder, x]`.
  **Cubic Legendre form (v0.6526).** On a cubic `y^2 = lc (g - e1)(g - e2)(g - e3)`,
  the stage writes `∫ dg/y = -2/(Sqrt[e1 - e3] Sqrt[lc]) F(phi | m)` with
  `Sin[phi]^2 = (e1 - e3)/(g - e3)`; `EllipticE` and `EllipticPi` share the same
  `phi` and `m`. Which root plays `e3` decides whether the principal branches
  combine to `+f` everywhere. With the real root of `1 + x^3` as `e1`, the
  derivative was `-f` for `x < 1/2`, and the verification samples all lay beyond
  that point. `CubicData` now tries the root orderings and keeps the first whose
  sign is one constant at every real probe, preferring a constant on the whole
  line and otherwise on `q > 0`. That constant `±1` multiplies every elliptic term.
  With no such ordering the stage leaves the integral unevaluated. So
  `Integrate[1/Sqrt[1 + x^3], x]` is
  `-2 EllipticF[ArcSin[Sqrt[(1 - (-1)^(2/3))/(1 + x)]], (1 + I Sqrt[3])/2]/Sqrt[1 - (-1)^(2/3)]`,
  an antiderivative on the whole of `x > -1`.
  **Real modulus for one real root (2026-12-21).** A real cubic with one real
  root `e` and a complex pair now takes the classical real reduction first
  (`RealCubicData`). Write `q = lc (g - e) Q2(g)`, `s = Sign[lc]`,
  `u = s (g - e)`, `A = Sqrt[Q2(e)]`, and `b'` for `s` times the real part of the
  pair minus `e`. Then `∫ dg/Sqrt[q] = s F(2 ArcTan[Sqrt[u/A]] | (A + b')/(2 A))/(Sqrt[|lc|] Sqrt[A])`
  (`cos phi = (A - u)/(A + u)`), and `∫ g dg/Sqrt[q]` adds `EllipticE` of the
  same `phi | m` and `2 Sqrt[q]/(|lc| (A + u))`. The modulus lies in `(0, 1)`,
  and `phi` runs continuously from 0 to `Pi` over the whole real domain. The
  branch factor `Sqrt[|lc|] Sqrt[u] (A + u) Sqrt[Q2/(A + u)^2]/Sqrt[q]` is 1 on
  the real domain. It is dropped when it is one constant at every probe, and
  otherwise kept so the form stays an antiderivative on the whole plane. The
  form is used only when it differentiates back to `g^i/Sqrt[q]` (`x` complex).
  `Integrate[1/Sqrt[1 + x^3], x, Method -> "ParallelMixedSpecial"]` is now
  `3^(-1/4) Sqrt[1 + x] (1 + Sqrt[3] + x) Sqrt[(1 - x + x^2)/(1 + Sqrt[3] + x)^2] EllipticF[2 ArcTan[Sqrt[(1 + x)/Sqrt[3]]], (2 + Sqrt[3])/4]/Sqrt[1 + x^3]`
  (81 leaves, previously 120 with modulus `(1 - I Sqrt[3])/2`). The terms of a
  special answer are then collected by elliptic integral (`EllCollect`).
  `ThirdInt` (Legendre Pi) and three real roots keep the Legendre form above.
  **Presentation of `ParallelMixedTower` answers (2026-12-21).** A verified
  answer with one square root `Sqrt[q]` and no transcendental function other
  than `Log`/`ArcTan`/`ArcTanh` is rewritten in `x` and `y = Sqrt[q]`
  (`pmtRadicalPresent`). The algebraic part is reduced modulo `y^2 = q`. Each log
  argument is reduced the same way and its `y`-free denominator split off. A pair
  `c Log[u] - c Log[v]` with `u conj(v)` of norm a constant times `N(v)^2` becomes
  `c ArcTanh[D y/C]`, halved to the undoubled argument when the constant is a
  square. `Trager`RealArcTanhForm` then orients it. The rewrite is kept only when it
  verifies (`x` complex), is real at every real sample where the old form was,
  and is smaller or real at more samples. The conic route's rational functions of
  `w = (-1 + Sqrt[1 + x^2])/x` are gone: `(x^2 - 2)/(x^2 + 1)^(5/2)` gives
  `-x (2 + x^2)/(1 + x^2)^(3/2)`, and `1/(Sqrt[1 + x^2] (2 + x^2))` gives
  `ArcTanh[x/(Sqrt[2] Sqrt[1 + x^2])]/Sqrt[2]`.
  `(x^4 - 1)/((x^4 + 1) Sqrt[x^4 + x^2 + 1])` gives
  `-ArcTanh[x/Sqrt[1 + x^2 + x^4]]`, where the old answer had imaginary part
  `-Pi/2` on the whole real line. The logarithmic part of the pair form is merged
  `PowerExpand`-free (`pmtLogMerge`). A `c Log[k P1^n1 ...]` (positive rational
  `k`) whose factors all occur as standalone `Log[Pi]` becomes `c Σ ni Log[Pi]`,
  so `-1/3 Log[x] - 1/6 Log[1/3 x^2]` is `-2/3 Log[x]`.
  The pair form does the same for the conic route itself (`pmtConicPresent`), so
  answers with other generators over the conic, which the surface rewrite skips,
  are also free of `w`. Every rational piece is reduced modulo `y^2 = q`, and the
  `Log`/`ArcTan`/`ArcTanh` terms with the same coefficient are merged when that
  is smaller. A unit-like logarithm (`a^2 - b^2 q = k d^2`) becomes an `ArcTanh`,
  so `(1 + x E^y)/y` gives `E^Sqrt[1 + x^2] + Log[x + Sqrt[1 + x^2]]`. The result
  is kept only when it differs from the `w` form by a constant in every generator.
  1. `Integrate\`Undefined[f, x]` — when `f` contains an undefined-function
     derivative (e.g. `f'[x]`); see below.
  2. `Integrate\`BronsteinRational[f, x]` — when `PolynomialQ[f, x] ||
     rationalQ[f, x]`.
  3. `Integrate\`LinearRadicals[f, x]` — rational functions of `x` and radicals
     `(a x + b)^(m/n)` of one shared linear argument; rationalised by
     `u = (a x + b)^(1/n)`.
  4. `Integrate\`QuadraticRadicals[f, x]` — rational functions of `x` and square
     roots `(a x^2 + b x + c)^(m/2)` of one shared quadratic argument;
     rationalised by a single real-valued Euler substitution.
  5. `Integrate\`LinearRatioRadicals[f, x]` — rational functions of `x` and
     radicals `((a x + b)/(c x + d))^(m/n)` of one shared linear-fractional
     argument; rationalised by `u = ((a x + b)/(c x + d))^(1/n)`.
  6. `Integrate\`ChebychevAlgebraic[f, x]` — Chebychev binomial differentials
     `x^p (a x^r + b)^q` (`p, q, r` rational, `a, b` free of `x`).  Elementary
     iff one of `q`, `(p+1)/r`, `q+(p+1)/r` is an integer (Chebychev's theorem),
     with substitutions `x = u^N` (Type I), `u^s = a x^r + b` (Type II), or
     `u = x^r` then `t^s = (a u + b)/u` (Type III) that rationalise `f`.
     For `r > 0`, Type III integrates in `w = 1/t = x^(r/s) (a x^r + b)^(-1/s)`
     instead: `t` has a pole at `x = 0`, so `ArcTan[t]` jumped there where `f` is
     smooth (`(x^4 + 1)^(-1/4)` gave `-ArcTan[(1 + x^4)^(1/4)/x]/2 + ...`), while
     `w` is finite at 0 and has its poles only at the branch points, so the answer
     is continuous where `f` is real: `Integrate[(x^4 + 1)^(-1/4), x]` is
     `ArcTan[x/(1 + x^4)^(1/4)]/2 + ArcTanh[x/(1 + x^4)^(1/4)]/2` (unreleased).
     Recognition is a single structural scan, so it runs ahead of
     `DerivativeDivides`'s Eliminate/Solve search.  A base that is a binomial
     only after expansion -- `x^s (a x^r + b)`, a monomial shared by both terms
     (`Sqrt[2 c x^(5/2) + 4 d x^3]`) or constants times `x^s` times a binomial
     -- is normalised to `x^(p + s q) (a x^r + b)^q` times the locally constant
     `base^q/(x^(s q) (a x^r + b)^q)` (kept, so the answer is right for `x < 0`
     and off the real line too).  In the Automatic cascade this generalised
     recognition runs in a second slot after `DerivativeDivides`.  Non-elementary binomials
     return `NULL` from this method.  In the Automatic cascade (v0.6763) they skip
     `DerivativeDivides`, and `ParallelMixedSpecial` gets 0.3 s on them instead of 10 s:
     neither closes a pure binomial, and the elliptic pencils the special stage does
     close take under 0.2 s.  In the Roach stage's slot they get their antiderivative
     directly,
     `x^(p+1)/(p+1) (a x^r + b)^q (1 + a x^r/b)^(-q) 2F1(-q, mu; mu + 1; -a x^r/b)`
     with `mu = (p+1)/r`.  The middle factor is locally constant and is written
     `b^q` when `b > 0`.  The answer is valid on every branch.  `FunctionExpand`
     is tried on the 2F1, at most 3 s and once, not from inside its own probes.
     It supplies a named form when one exists (`EllipticF` for `1/Sqrt[1 + x^4]`).
     `Integrate[x^3/Sqrt[2 + x^6], x]` is
     `x^4 Hypergeometric2F1[1/2, 2/3, 5/3, -x^6/2]/(4 Sqrt[2])` in 0.1 s.
     Both candidates are computed in the special-function slot, and the
     smaller (`LeafCount`; the 2F1 on a tie) is the answer, so the choice does
     not depend on whether `ParallelMixedSpecial` finishes inside its 0.3 s
     budget: `1/Sqrt[1 - x^4]` gives `EllipticF[ArcSin[x], -1]`, and
     `1/Sqrt[1 + x^3]` gives `x Hypergeometric2F1[1/2, 1/3, 4/3, -x^3]` rather
     than the 120-leaf `EllipticF` form with `(-1)^(1/3)` moduli.  Before, the
     first candidate to arrive won, and the cubic pencils took 0.26-0.45 CPU s
     against that budget, so the answer changed with machine load.
  7. Pseudo-elliptic `F(x) R(x)^q` (`q` of reduced denominator 2, 3 or 4): from
     2026-06-29 to 2026-11-28 the C `Integrate\`GoursatAlgebraic`
     (`src/calculus/integrate_goursat.c`, Mobius eigendescent over the roots of
     `R`), deleted once `GeneralisedGoursat` (item 7b) closed every integrand it
     closed. `Method -> "GoursatAlgebraic"` is no longer accepted. Its test
     suite, `tests/test_integrate_goursat.c` (with the graded ladder of
     [`GOURSAT_EXERCISES.md`](../../../GOURSAT_EXERCISES.md)), now runs against
     `GeneralisedGoursat` and the cascade.
  7b. `Integrate\`GeneralisedGoursat[f, x]` (`Method -> "GeneralisedGoursat"`, added
     2026-11-27) — the root-free rewrite of item 7, written in Mathilda in
     `src/internal/goursat/` as a function-for-function port of the sympy
     reference `goursat.py` of the cube-root Goursat paper (2026-11-26). Since
     2026-11-28 it is also the Automatic cascade's pseudo-elliptic stage (item 14):
     gated on a radical `R^(k/n)`, `n in {2, 3, 4}`, of a polynomial of degree at
     least 3 (`n = 2`) or 2, bounded by `Integrate\`$GeneralisedGoursatCascadeBudget`
     (default 10 s), and taking an elementary answer only (a non-elementary
     certificate is a decline there, so `ParallelMixedSpecial` may still give the
     elliptic answer).
     `f` must lie in `Q(x, R^(1/n))` (coefficients may be algebraic numbers) for one
     squarefree radicand `R` of genus 1: `n = 2` with `deg R in {3, 4}`, `n = 3`
     with `deg R in {2, 3}`, or `n = 4` with `R = a (x - e)^4 + b`. The integrand is
     split into eigencomponents `G0 + Sum Gj y^j` (`y = R^(1/n)`), and each
     `F dt/y^k` is reduced:
     1. **Hermite reduction** on `y^n = R`: `F = A'R + (1 - k/n) A R' + P + N/D`,
        one linear solve; the reduced form is unique, so it vanishes iff the
        differential is exact.
     2. **Symmetry reduction**, never computing the roots of `R`:
        - `p = 1/2`: Goursat's order-3 substitution when `I(R) = 0`, then the three
          involutions `S_theta`, indexed by the roots of the resolvent cubic (for
          a cubic `R`, by its roots), each anti-invariant part descending to a
          conic `v^2 = Q(X)`, `X = t + S(t)`, integrated through a rational
          parameter that is a rational function of `t` and `y`. Goursat's
          criterion `F0 = (F + Sum F o S)/4` is a trace over the cubic
          (companion matrix). Over an **irreducible** resolvent cubic (which
          `goursat.py` leaves unevaluated) the criterion is still decided over `Q`
          by the trace, and the explicit reduction is attempted over the cubic
          field: the piece over `Q(Root[res, 1])` by the generic RootSum route,
          returned as `RootSum[res, piece(#)/2 &]` (or as the three conjugate
          pieces) only when it verifies exactly and numerically, within 10 s.
          Otherwise the elementary part stays an unevaluated integral, as in
          `goursat.py`, and Integrate declines. (The rational integrator's
          closed forms over `Q(Root[f, k])` are not used: they can hold for one
          embedding of the root only, which `PossibleZeroQ` does not detect.)
          Every rational integrand `rho(m)` of a reduction (`ratInt`) has two
          verified routes, the rational integrator (explicit residues) and the
          RootSum over the rational norm of the denominator (residues kept
          over the coefficient field `K`).  The order is decided by the field,
          not by which finishes inside the 4 s budget: the integrator first
          only when every irreducible factor of the denominator over `K` has
          degree at most 2 (explicit logarithms in `K(Sqrt[delta])`) and no
          `Root` generator is present; otherwise the RootSum first, since a
          degree-`d` factor's explicit residues need its splitting field, in
          which the back-substitution, the normal forms of the log arguments
          and the verifier then all compute (stress_11 cbrt-second-level #14:
          120 s TIMEOUT or 10 s depending on machine load, now 1 s).
        - `p = 1/3, 2/3`: the decomposition over `Q(x0)`, `x0 = G/R`, through the
          Hessian `H` and Jacobian `G`: the two components along the roots of
          `H` (in `Q(Sqrt[-3 disc])`) through `u = y/(t - gamma)`, the odd part
          of the obstruction through `w = H/y^2`.
        - `p = 1/4, 3/4`: two of the four components of `F = Sum phi_j(z^4) z^j`
          through `u = y` and `u = y/z`.
     3. Hermite reduction of the residual and its **kind**: zero (elementary);
        no residues (second kind: a proof of non-elementarity); residues (third
        kind: undecided).
     4. **Second level** for a third-kind residual: for `p = 1/2` it is a
        function of `H/R` and again a square-root integral (multiplication by 2,
        at most two levels); for `p = 1/3, 2/3` it is `Phi(w) dw/Sqrt[4 w^3 -
        27 disc]`, a square-root integral on a `j = 0` curve.
     The answer is written in `t` and the single radical `y`, and is **verified
     exactly** before it is returned (`goursat/Verify.m`): formal differentiation
     with `y' = R'/(n y^(n-1))`, every term reduced to its coefficient vector in
     `Q(t)[y]/(y^n - R)`, a RootSum differentiated by Newton power sums (and a
     nested one by a companion-matrix trace) rather than collapsed.
     **Presentation (v0.7061).** The verified answer (and
     the partial answer of a certificate) then goes through a verified
     presentation pass (`goursat/Present.m`). A `RootSum` whose polynomial, or an
     irreducible factor of it over `Q`, has degree at most 2 in `#^k` with numeric
     coefficients (quadratics, binomials `a #^n + b`, biquadratics, trinomials
     `a #^(2k) + b #^k + c`) and roots in `#^k` that are real or purely imaginary
     is written as the explicit sum over its roots (`rho^(1/k)` times a root of
     unity in radicals, constants denested). The complex logarithms are then put in
     real form and the logarithms combined, with conjugate pairs written as
     `ArcTanh`, by the radical engine's own pass (`Trager\`Private\`realForm`,
     `presentLogsRaw`, `trager/LogToArcTan.m`). A candidate replaces the answer
     only when the package's verifier accepts it again (the formal derivative on
     `y^n = R`, decided by `PossibleZeroQ`). It must also be fully real (no
     `RootSum`, no `I`) at no more than three times the `LeafCount`, or have
     fewer `RootSum`s and no new complex constant at no more than twice, or else
     be strictly smaller. A root that stays a large nested radical keeps its
     family a `RootSum`, and an integrand with `I` is left as it is.
     **Parameters and Trager (v0.7067).** The explicit
     roots and the ranking now live in `algebraic/RootSumPresent.m`, shared with the
     radical engine (`presentLogs`, so `Method -> "Trager"` answers too). Over
     `Q(params)` a binomial `#^k - C` or a quadratic is expanded with ONE formal
     radical of `C` (or of the discriminant): `{C^(1/k) zeta^j}` is the root set for
     every value of the parameters, so no sign is assumed and there is no case split
     (a parametric biquadratic or trinomial still needs one and stays a `RootSum`).
     When writing the radical roots out gives no fully real form, each is taken
     as a real symbol `s` (`s^d = rho^(d/k)`, its powers reduced) through the real
     form and the combination pass, and written back at the end (a parametric root
     is always such a symbol); half angles give the roots of unity of order 16 (`Cos[Pi/8]` in
     radicals). A fully real form may be `d/2 + 1` times the `LeafCount`
     of a degree-`d` family when `d >= 8` (3 times otherwise). So
     `Integrate[1/((x^4 + b)^2 (x^4 + a)^(1/4)), x]` is
     `(x (a + x^4)^(3/4))/((4 a b - 4 b^2)(b + x^4)) - (3 a - 4 b) (b - a)^(3/4)
     (ArcTan[c x/(a + x^4)^(1/4)] + ArcTanh[c x/(a + x^4)^(1/4)])/(8 (a - b)^2 b^(7/4))`,
     `c = (b - a)^(1/4)/b^(1/4)`. The pass runs after
     the reduction's budget, under 4 CPU seconds of its own
     (`src/calculus/integrate.c`, `gg_run`), so it can never cost an answer. So
     `Integrate\`GeneralisedGoursat[x/((x^2 - 3) Sqrt[x^3 + 3 x]), x]` is
     `(ArcTan[c x/Sqrt[3 x + x^3]] - ArcTanh[c x/Sqrt[3 x + x^3]])/(2 Sqrt[2] 3^(3/4))`,
     `c = Sqrt[2] 3^(1/4) = 12^(1/4)`, where it was
     `RootSum[-12 + #1^4 &, #1 Log[Sqrt[3 x + x^3]/x - #1]/24 &]`.
     `GeneralisedGoursat\`Private\`presentQ[] := False` restores the former form.
     **Real and continuous (unreleased).** The user's rule: a larger result is fine
     if it avoids a root sum and is real and continuous. A verified fully real form
     now replaces a `RootSum` whatever its size (only time and memory bound the
     candidates), and the `ArcTan`s of every presented answer (Trager's and
     GeneralisedGoursat's) go through a continuity repair on the real domain of the
     integrand: `ArcTan[P/Q]` jumps by `Pi` where `Q` changes sign, so each such
     summand is replaced by the form of the same derivative with the fewest jumps
     (Rioboo's sum of `ArcTan`s of polynomials and the half angle on a uniformising
     parameter `t` -- `t = b^(1/n)` for a linear radicand, `t = x/b^(1/n)` or
     `b^(1/n)/x` for `b = c x^n + d` -- which cannot jump where `t` is real
     (fix C04, unreleased); rotations `ArcTan[(P - k Q)/(Q + k P)]`, Rioboo in `x`
     or a radical, half angles over the radical tower; the two-argument
     `ArcTan[q, p]`, which jumps only where `p` changes sign with `q < 0`; two
     summands merged by the addition formula), the jumps located on a sample of the
     real line (a diagnostic only; the repair is verified again by `PossibleZeroQ`).
     The repair is bounded (3 CPU seconds per answer), so not every jump is
     repaired: a summand whose curve `Q + I P` winds around `0` on the real domain
     has no continuous form among these. **Pinned cuts (unreleased).** For such a
     summand `c ArcTan[P/Q]` the last resort unwraps `theta = Arg[Q + I P]` on the
     sample (exact between neighbouring critical points, where `Q + I P` stays in one
     quadrant) and either rotates the cut into a direction `theta` never takes
     (`c ArcTan[A Q - B P, B Q + A P]`, `A`, `B` rational), or, when every direction
     is taken, places the cut at a rational point `q` whose level `theta(q)` is
     taken once: `c ArcTan[Re[rho h], Im[rho h]] - 2 Pi c UnitStep[q - x]` (or
     `UnitStep[x - q]`), `rho = -Conjugate[h(q)]`, a Jeffrey–Rich piecewise-constant
     correction at a rational point rather than at an algebraic crossing point. So
     `Integrate[(x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4), x, Method -> "Trager"]` (genus 1;
     its logand is anti-invariant under `y -> -y` and `x -> -x`, so it lies in no
     genus-0 subfield and no parameter-Rioboo applies) is continuous on `|x| >= 1`
     with steps at `x = -7, 2`, where it jumped at eight points, and
     `1/((3 x^4 - 4) (x^2 + 1)^(1/4))` and its family with steps at `0, +-3/4`, where
     they jumped at twelve. The rewrite is kept only when it verifies
     (`PossibleZeroQ`), `RealJumps` finds no jump left, and its steps carry their
     **step certificate** (`RootSumPresent\`StepCertificate`; unreleased, review R3
     D03). `PossibleZeroQ[D[F, x] - f]` cannot see a step -- `D[UnitStep[x - q]]` is
     0 off `q`, so it passes every coefficient and either side of every step -- so
     each step is proved on its own: at its point `q` the jumps of all the summands
     of `F` are computed exactly (`2 Pi s` for an `ArcTan[u, v]` on its cut, `u(q) < 0`
     and `v(q) = 0` proved and `s` the sign of the first odd-order derivative of `v`
     at `q`; `Sign[a]` for `UnitStep[a x + b]`; `0` for every other summand, proved
     continuous at `q`), and their sum with the `x`-free coefficients must be exactly
     `0` (`Internal\`CertifiedSign`: ball arithmetic, an algebraic zero by its minimal
     polynomial). Trager's own verifier (`antiderivativeQ`) requires it of every
     answer with a step. The certificate is local to the step points; that the cut
     is crossed nowhere else stays the numeric `RealJumps`
     (`RootSumPresent\`Private\`$PinnedCuts = False` skips the pinned cuts). An answer still left
     with jumps says so in
     the trace (`Trager\`$VerboseLevel = 1`: `JUMPS LEFT UNREPAIRED: n ... at x = ...`;
     until fix C04 it read "no jump to repair"). So
     `Integrate[x^(1/3)/(1 + x), x, Method -> "Trager"]` is
     `3 x^(1/3) - Sqrt[3] ArcTan[(2 x^(1/3) - 1)/Sqrt[3]] - Log[...]/2`, continuous
     for `x > 0`, where the half angle `Sqrt[3]/2 ArcTan[Sqrt[3] (2 x^(1/3) - 1)/(2 x^(2/3) - 2 x^(1/3) - 1)]`
     jumped by `Pi Sqrt[3]/2` at `x = 2.549` (the repair had run Rioboo over
     `x^(1/3)`, `x^(2/3)` and `x` as three independent symbols, and every piece kept a
     pole). The sample
     is refined at each argument's exact critical points -- the real roots of the
     norms of its numerator and denominator over its radicals, and of its radicands,
     each bracketed by sample points -- so a pole and a zero between two grid points
     no longer cancel (`ArcTan[(1 - 10^4 x^2)/(x Sqrt[1 + x^4])]` at `x = 0`), and a
     jump is found where `Re` of the argument changes sign and is measured, so an
     argument evaluated with an imaginary rounding error near its pole (principal
     cube roots of negatives, `1/(x^(1/3) (1 + x)^(2/3))` on `x < -1`) is no longer
     skipped (adversarial fixes B, unreleased). Roots also
     come from quartics in `#^k` (k <= 2) that split over a real quadratic field.
     So `Integrate[(x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4), x, Method -> "Trager"]` is
     real over `(2 Sqrt[3] - 3)^(1/4)` and `(2 Sqrt[3] + 3)^(1/4)` (leaf 952; a
     `RootSum` over `#^8 + 216 #^4 - 3888` before) -- real but not continuous: it
     jumps by `0.080` at `x = +-1.0066, +-1.946, +-8.750` and by `0.059` at
     `+-1.0008`. Its arguments lie in no subfield `Q(x^i y^j)`, one of its three
     `ArcTan`s winds around `0` on `x > 1.075`, and the repair, which given more
     than its budget reaches 2 jumps, leaves all 8 within it (open; the trace
     reports them). And
     `Integrate[(3 - x^2)/((1 - x^2) (x^4 - 6 x^2 + 1)^(1/4)), x, Method -> "Trager"]`
     is `ArcTan[4 x y/(y^4 + (1 + x^2) y^2)] + Log[...]/2` (`y` the radical),
     continuous where the former `ArcTan[8 x y/(...)]/2` jumped at `x = +-0.330, +-2.478`.
     A summand `I k Log[u]` (`k` real) whose argument `u = A + I B` has constant
     modulus (`A^2 + B^2` constant, the radicals real atoms; on a plane curve,
     modulo the curve) is real, and is written `-k ArcTan[B/A]`, then repaired like
     any other (fix C13, unreleased): the general-curve and orbit constructions never
     pass through the real form, so `Integrate[Together[D[ArcTan[Sqrt[x^2 + 1] Sqrt[x^2 + 2]], x]], x, Method -> "Trager"]`
     was `(-I/2) Log[(1 + 3 x^2 + x^4 - 2 I Sqrt[1 + x^2] Sqrt[2 + x^2])/(3 + 3 x^2 + x^4)]`
     and is now `-ArcTan[2 Sqrt[1 + x^2] Sqrt[2 + x^2]/(1 + 3 x^2 + x^4)]/2`, and
     `Trager\`TragerIntegrateCurve[Together[-D[c, x]/D[c, y]/(1 + y^2)], {c, y}, x]`
     (`D[ArcTan[y], x]` on `c = 0`) is an `ArcTan` on `y^2 = x^3 + 1`,
     `y^3 = x^2 + 1`, `y^3 + x y = x^2 + 1`, `y^3 + y = x`.
     **Logarithms over an imaginary quadratic field (unreleased).** An involution
     or uniformiser over `Q(I Sqrt[2])` or `Q(I Sqrt[3])` makes the reduction write
     `c Log[A + I B]` outside any `RootSum`. The presentation put in real form only
     what it expanded out of a `RootSum`, so such an answer stayed complex:
     `Integrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x, Method -> "GeneralisedGoursat"]`
     (two of its three involutions are over `Q(I Sqrt[2])`) had 596 leaves with `I`
     and `Sqrt[2]`. `goursat/Present.m` now adds two candidates, verified like the
     others:
     - **C**, the formal real part of the summands outside the `RootSum`s
       (`Trager\`Private\`realForm`), then combined as before (`presentLogsRaw`);
     - **D**, each family of `Log` and `ArcTanh` terms with coefficients that are
       rational multiples of one another merged into one logarithm, the product of
       the arguments formed in `Q[x][y]/(y^n - R)` (`ggMergeLogFamilies`; the
       polynomial content of each partial product moved to a pool of rational
       logarithms, a negative power of `a + b y` written with its conjugate), then
       written canonically (`Trager\`Private\`canonicalLogands`, which finds the
       square `r h^2`). D is kept only when the imaginary part of the answer has no
       more jumps on the real domain of `f` than before (`clImJumps`).
     - **Canonical logands without gcd arithmetic (2026-12-29).** The tower normal
       form of a logand or an `ArcTan`/`ArcTanh` argument (`clTowerReduce`, behind
       `clReduce`) no longer runs Together and `PolynomialExtendedGCD` over
       `Q(x, atoms, y)`, with each constant atom (`2^(1/3)`, `7^(1/6)`, `Sqrt[3]`) an
       independent variable. The element is written `N/D` by fraction arithmetic
       alone. Its denominator is inverted by the adjugate of its multiplication
       matrix in `1, y, ..., y^(n-1)`: `D adj(D) = det M`, using polynomial products
       and reductions by monic relations only, with the atoms kept free. The
       content shared with the norm is then a common factor of polynomials,
       cancelled when a specialisation of the atoms shows one can exist. Only
       after that is the result reduced by the atom relations. Content that
       exists only modulo them is found by Euclid in `K[x]` (`clKContent`). The
       constant of `K` common to both is cancelled by making the denominator's
       leading coefficient rational. An ArcTan argument keeps its spelling when no
       candidate is smaller and it is canonical or a quotient of two elements of
       the function field (`clQuotientArgQ`). The rationalisation over the
       atoms (`clAtomRationalise`) is an adjugate too, capped at a field of degree 8.
       On the cube-root answer of `(3 + 4 x)/((-1 + x - 2 x^2)^(1/3) (-5 - 2 x +
       4 x^2))` the pass took 11.7 s, more than its 10 s budget, so every such
       answer paid the full budget for nothing. It now takes 1.2 s, and the
       GeneralisedGoursat integral went from 10.1 s to 3.3 s.
     - **Jump counts at machine-independent cost (2026-12-29).** `clImJumps`
       evaluated `F` exactly at each sample point, so the arithmetic of the
       radical constants was redone at every point. That took 3.6 s on a
       square-root answer. Now `F`'s constants are made numeric once and each point
       is evaluated at 40 and at 80 digits, with two safeguards that keep the exact
       count. First, the argument of every branch function (`Log`, `ArcTan`,
       `ArcTanh`, `ArcCoth`, a non-integer power of an `x`-term) is chopped when its
       imaginary part is below `10^-30` of its size (`clChopBranch`). An argument
       that is exactly real therefore stays on the side of its cut it takes
       exactly. Second, a point where the two precisions disagree (cancellation
       has used up the digits) is evaluated exactly. The count is that of the
       exact evaluation, and the cost dropped to 0.57 s.
     The x/Sqrt example is now `Log[10001 + 3124 x^2 - 1408 x^3 + 54 x^4 - 128 x^5 +
     20 x^6 + x^8 + y (781 - 528 x + 27 x^2 - 80 x^3 + 15 x^4 + x^6)]/8` (76 leaves,
     `y` the radical), the answer of `Method -> "Trager"`. The four `ArcTanh` of its
     involutions, with coefficients 1/2, 1/4, 1/8 and 1/8, are one logarithm of a unit.
     The combination pass merged `ArcTanh` terms only at equal coefficients, and it
     multiplied logands with the radical as a free symbol, so the product never
     reduced. The second-level cube root `(x^6 - 2 x^3 + 4)/((x^3 - 4) (x^3 - 2)^(2/3)
     (x^3 - 1))` is real (254 leaves: one `ArcTan`, two `ArcTanh`), where it had 397
     leaves and complex logands. An answer whose complex constants sit inside a
     `RootSum` body (a residue field of degree 6 to 18 over `Q(I Sqrt[3])`, the
     second-level and symmetric cube roots of the stress corpora) stays complex.
     Returns:
     - an antiderivative, when the integral is elementary;
     - `partial + Inactive[Integrate][residual, x]` when the remaining integral is
       certified non-elementary (the method symbol returns
       `{"not elementary", partial, residual}`). The residual is not handed to the
       rest of the cascade: an explicit Method runs that method alone, so
       `Integrate[1/(x^3 Sqrt[x^3 - 1]), x, Method -> "GeneralisedGoursat"]` is
       `Sqrt[-1 + x^3]/(2 x^2) + Inactive[Integrate][1/(4 Sqrt[-1 + x^3]), x]` in
       10 ms (until 2026-11-28 the residual went back through the cascade and came
       back as an `EllipticF` term, 0.37 s);
     - unevaluated when undecided, out of shape, or with no elementary part.
     **Parity with GoursatAlgebraic (2026-11-27).** The reduction runs over
     `Q(params)` (the third-kind family `(2 - (k+1) t)/((1 - (k+1) t) (t (1 -
     t)(1 - k t))^(1/3))` closes for symbolic `k` and verifies by
     `PossibleZeroQ` with `k` symbolic, as do the order-3, Klein and
     pseudo-elliptic shapes with parameters). The Integrate stage **defers** the
     rational integrations: a piece is recorded and stands as a placeholder
     until the verdict is known, so an undecided reduction integrates nothing
     (`(2 + x)/((1 + x + x^2) (2 + x^3)^(1/3))`: 24-28 s -> 0.5 s; `(1 -
     x^3)^(1/3)/(2 + x)`: 7-9 s -> 0.1 s, both `$Failed`). A decided answer is
     verified **before** the pieces are integrated, by the chain rule: each
     piece's derivative is `rho(m) m'(t)` (its antiderivative is returned only
     once `P'(m) = rho(m)` is verified), so the derivative of the answer is an
     algebraic function of `(t, y)` put to `PossibleZeroQ`; a piece whose
     integrand is the Galois conjugate of one already integrated (the two
     Hessian-root components) takes the conjugate antiderivative, checked. Over
     `Q(params)` the second level is first run at two parameter values, and when
     both are undecided the parametric chain (whose integrands grow at every
     level) is not attempted: the reduction ends undecided.
     `Integrate\`$GeneralisedGoursatBudget` (default 30 s, `Infinity` for none)
     bounds the method symbol; `GeneralisedGoursat\`$GoursatDebug = True` prints
     each stage's wall time. The package also exports its building blocks
     (`GoursatReduce`, `GoursatIntegrateAlgebraic`, `GoursatVerify`,
     `GoursatHermite`, `GoursatClassify`, `GoursatF0`, `GoursatInvolutions`,
     `GoursatCubicCovariants`, `GoursatQuarticCovariants`, `GoursatDescend`,
     `GoursatCoords`, `GoursatNormalize`, `GoursatRationalIntegrate`).
     `GoursatReduce`'s `"Log"` records write each reduced rational integrand
     `"rho"` in a public symbol (`GeneralisedGoursat\`m` for a conic, `\`u` or
     `\`w` for the cube and fourth roots). When the second level ran the result
     also has `"Level2" -> <|"X", "Y", "R2", "Variables", "Integrand",
     "Reduction"|>`: for a square root `X = H/R`, `Y = T/(R y)` with
     `Y^2 = R2(X)` (variables `GeneralisedGoursat\`X1`, `\`Y1`; `\`X2`, `\`Y2` one
     level deeper), for a cube root `w = H y/R`, `Y = G/R` on
     `Y^2 = 4 w^3 - 27 disc(R)` (`\`W`, `\`V`); `"Reduction"` is the reduction of
     `Integrand dX/Y` on that curve. No symbol of a `Private` context appears in
     the result (`tests/test_goursat_reduce_data.c`).
     Tests: `tests/test_integrate_generalised_goursat.c` (unit) and the nightly
     `tests/test_generalised_goursat_stress.c`, which runs the 1,183 integrals of
     `tests/data/generalised_goursat/` (exported from the research directory by
     `tools/goursat/export_corpora.py`). `tools/goursat/compare.py` writes
     `tests/data/generalised_goursat/REPORT.md`, the comparison with the sympy
     reference and with item 7.
     - **Fresnel stage** (Automatic cascade, after the algebraic-radical
       stages — where Goursat sat before its v0.191 move to the end): a
       Gaussian-phase trig integrand `K Sin[a x^2 + b x + c]` or `K Cos[...]`
       (`a != 0`, `K` free of `x`) closes to `FresnelS`/`FresnelC` by completing
       the square — the trigonometric sibling of the `K E^(a x^2+b x+c) -> Erf`
       recognizer, deterministic and diff-back verified
       (`src/calculus/integrate_fresnel.c`): `Integrate[Sin[x^2],x] =
       Sqrt[Pi/2] FresnelS[Sqrt[2/Pi] x]`, `Integrate[Cos[x^2],x] =
       Sqrt[Pi/2] FresnelC[Sqrt[2/Pi] x]`, and completing-square cases like
       `Sin[x^2+x+1]`.
       Since v0.6662 the stage works in any variable: its answer template
       spelled the variable as the literal symbol `x`, so it declined everything
       else (`Integrate[Cos[t^2], t]` was `Integrate::nonelem`). It also
       reduces two power shapes to that kernel by parts:
       - `K x^p Trig[a x + c]` with half-integer `p`, through `x = u^2`
         (`Sqrt[t] Sin[t]`, `t^(3/2) Cos[3 t]`, `Sin[t]/Sqrt[t]`,
         `Cos[2 t + 1]/t^(3/2)`);
       - `K x^(2m) Trig[a x^2 + c]` (`t^4 Cos[3 t^2 + 1]`, `Sin[t^2]/t^2`).

       These used to fall through to ParallelMixedSpecial, which spent ~11 s
       declining each one before a later stage closed it in an `Erfi` form. They
       now close in milliseconds, diff-back verified.
  8. `Integrate\`Weierstrass[f, x]` — rational functions of the trig kernels
     `Sin/Cos/Tan/Cot/Sec/Csc[x]` (or hyperbolic `Sinh/Cosh/.../Csch[x]`) with a
     kernel in a denominator; continuous `Tan[x/2]` / `Tanh[x/2]` substitution
     (Jeffrey & Rich 1994).  Its entry first applies the **reduction formula** to a
     pure power `c Sec[x]^n` / `c Csc[x]^n` (`n ≥ 3`):
     `∫Secⁿ = Secⁿ⁻² Tan/(n−1) + (n−2)/(n−1) ∫Secⁿ⁻²` (Csc analogue) — the one
     trig-power family that previously spun past any budget in `DerivativeDivides`
     (`Integrate[Sec[x]^4, x] → 2/3 Tan[x] + 1/3 Sec[x]^2 Tan[x]`, instant).  Runs ahead of `DerivativeDivides`: it is
     domain-specific, deterministic, correct by construction, and yields a real,
     continuous antiderivative rather than a complex-logarithm form.
  9. `Integrate\`DerivativeDivides[f, x]` — substitution `u(x)`; in the
     cascade the quiet, branch-correct **direct quotient** strategy only.
  10. *(Removed in v0.163.)* `Integrate\`RischNorman` (Bronstein's parallel-Risch
     pmint heuristic) and `Integrate\`RischNormanBlake` (its generalisation to a
     **simple radical extension** `L = K(y)`, `y^m = q(x)`, after S. Blake,
     *Parallel Integration over Simple Radical Extensions*) were removed;
     `Integrate\`ParallelMixedTower` below subsumes both — the transcendental case
     and the simple radical, in a mixed tower (Blake, *Part II*).
  11. `Integrate\`RischTranscendental[f, x]` — the **recursive** transcendental
     Risch algorithm; adds
     closed forms the earlier stages missed.  Correct by construction (no
     differentiation check).  Handles logarithmic polynomials and the
     special-function cases below (Erf, ExpIntegralEi, LogIntegral, PolyLog).
     Its single-extension cases (fractional Rothstein-Trager log-part, Hermite,
     hyperexponential) are decision procedures over the field `C(x)(t)` for the
     kernel `t = Log[u]` or `E^u`, so each first checks — via `rt_is_ratl_in_xt`
     — that the kernelized integrand is genuinely rational in x and t; an
     integrand with a transcendental coefficient of x (`Sin[x]/Log[x]`,
     `Sin[x]/(1+E^x)`, `Gamma[x]/Log[x]`) lies outside that field and is
     **declined**, never mis-certified (this previously produced a wrong `0`).
     Its Risch differential equation is solved by Bronstein's rational one-step
     (SPDE) reduction (polynomial-gcd time, no undetermined-coefficient
     blow-up), closing high-degree `R(x) e^x` forms and — via the
     exponential special-denominator Laurent ansatz and an exact
     tower-variable verification — nested exp/log towers such as
     `∫((e^x−x²+2x)/(x²(x+e^x)²)) e^((x²−1)/x + 1/(x+e^x)) dx = e^(−x+1/(e^x+x)+(x²−1)/x)`
     and `∫(1/(x log(1+e^x)) − …) dx = log(x)/log(1+e^x)`.  Also closes
     polynomial × `Log` with an irreducible-quadratic argument (a new `ArcTan`
     in the answer, e.g. `∫(x⁵−1) log(x²−x+1) dx`), Q-linearly **dependent**
     logarithms (`∫(log(x/(1+x))+log(1+x))/x = log(x)²/2`), mixed **tangent + log**
     towers (`∫12x⁴+5x⁴ log(x¹²cos x)−x⁵ tan x = x⁵ log(x¹²cos x)`), and deeper
     nested exponentials — including a constant-plus-rational inner exponent
     (`∫… = x e^(x e^(1+1/x))`) and a nested exp inside a circular kernel
     (`∫e^(e^x)(1+x e^x) cos(x e^(e^x)) = sin(x e^(e^x))`).  A **single-kernel**
     integrand that the flat single-extension cases decline is then integrated by
     the same one-extension field recursion that serves deeper towers, verified
     exactly in the tower variables. This covers a proper part in `t` plus a
     `k`-part whose integral is a **new logarithm over k**, which used to stay
     unevaluated although `Risch\`ElementaryIntegralQ` said `True`:
     `∫ 1/(1+x) + 1/(x(1+log x)) dx = log(1+x) + log(1+log x)`, and
     `∫ 1/(1+x) + e^x/(1+e^x) dx`. An exponential one also surfaces its partial
     log part: `∫ (1+x+2e^x)/((1+e^x)(x+e^x)) dx = x − log(1+e^x) + ∫ dx/(x+e^x)`.  Arithmetic warnings
     from transient internal singular expressions are muted (as in Mathematica).
     When the integrand carries an inverse-trig factor it is exponentialised to
     complex logs; the real reconstruction renders the arctangent part in the
     clean **one-argument** `ArcTan` (not the two-argument `Arg`/`atan2` form
     `ArcTan[1, u]`), so `∫x^(5/2) ArcTan[√x] = (−6x+3x²−2x³+6 log(1+x)+12 x^(7/2) ArcTan[√x])/42`
     and `∫ArcTan[x] = x ArcTan[x] − ½ log(1+x²)`.
  12. `Integrate\`CRCTable[f, x]` — CRC integral table lookup (lazy-loaded
     from `src/internal/CRCMathTablesIntegrals.m` on first call).  Integer-power
     reduction rules cover all six circular and six hyperbolic functions
     (`Sin/Cos/Tan/Cot/Sec/Csc` and `Sinh/…/Csch`, argument `a x`), their
     products (`Sinh^m Cosh^n`), canonical-head reciprocal products
     (`Csc^m Sec^n`, `Csch^m Sech^n`), mixed tangent/secant powers
     (`Tan^m Sec^n`, `Cot^m Csc^n` and hyperbolic analogues — the canonical form
     of `Sin^m/Cos^n` quotients), `E^(a x)` times circular or hyperbolic
     powers (the hyperbolic case guards the `a = n b` resonance), and
     polynomial × hyperbolic (`x^n Sinh/Cosh`, `x Sinh^m`, `x/Sinh^n = x Csch^n`).
  13. `Integrate\`ParallelMixedTower[f, x]` — the parallel
     (Risch-Norman) integrator over a **simple radical in a mixed transcendental
     tower** (S. Blake, *Parallel Integration over Simple Radical Extensions II:
     Mixed Towers*), a Wolfram-language package
     (`src/internal/mixed/ParallelMixed.m`, lazy-loaded on first use).  Integrands
     built from rational operations, one square root `y^m = q`, pure roots that
     flatten (Lemma 3.2), and `Log`/`Exp`/`Tan` of field elements — the radical may
     sit anywhere in the tower (the "mixed" case), and generators above it may
     differentiate through `y`.  A special denominator prime is split into its
     linear factors over the algebraic closure when a single logand does not
     close the integral (SplitSpecials, Theorem 6.1) — e.g. `Sqrt[Tan[x]]`, whose
     `1 + u^4` (with `u = Sqrt[Tan[x]]`) needs distinct coefficients on its four
     factors over `Q(i, Sqrt[2])`.  Every returned antiderivative passes a hard
     verify-or-decline gate — `PossibleZeroQ[D[F, x] - u f, Assumptions -> x ∈
     Complexes]` for a global unit `u ∈ {1, -1, I, -I}` (described below), so x
     is sampled off the real line too — and a mis-realised result declines
     rather than escaping as a wrong answer.  The package's public functions
     and its introspection (`ParallelMixed`ParallelMixedData`) are described in
     [The ParallelMixed` library](#the-parallelmixed-library) below.  As of v0.192 a nested radical whose
     radicand is a genus-0 conic in the tower generators (e.g. `Sqrt[x + Sqrt[x]]`,
     whose radicand is `Sqrt[x]·(1 + Sqrt[x])`) is kept **fused** as the simple
     radical rather than split into a product of independent radicals
     (`Sqrt[a b] = Sqrt[a] Sqrt[b]` holds only for `a, b > 0`), so the
     antiderivative is faithful at negative and complex arguments too, not merely
     on the integrand's real domain; the branch-unsafe split is still used where it
     is genuinely needed to lower the genus of a higher-degree radicand.  A root
     nested on the tower's conic `y^2 = q` (v0.6097: `Sqrt[x^2 + x Sqrt[x^2 - 1]]`,
     `Sqrt[Sqrt[a^2 x^2 + b] + a x]`) parametrises the conic **first** (Euler's
     substitution), so the nested root becomes the single radical over `Q(w)`;
     splitting a generator factor off its base first had flattened `x = u^2` and
     turned the conic into a quartic.  The Euler step takes the square root of a
     parametric leading or constant coefficient (`Sqrt[a^2] -> a`,
     `Sqrt[(a + b)^2] -> a + b`; only `alpha^2 = a2` matters, not a sign).
     Several flat radicands the tower cannot fold into one radical (v0.6099) are
     split into Kummer pieces `g M` (`M` a radical monomial, one per class modulo
     `C(x)^*`), each integrated through one radical `P` with `M = kappa P`
     (`kappa` a locally constant root of unity) and written back through `M`; a
     piece proven non-elementary certifies the whole integrand.  Since v0.6103
     the split lives in `src/internal/mixed/KummerRadicals.m`, shared with
     `Method -> "Trager"` (which integrated one radical only and declined a
     compositum): each piece goes to Trager first -- complete for one radical over
     Q, it certifies m >= 3 pieces this method cannot -- and the split runs before
     the tower (Euler towers over a compositum could reach a genus-3 curve where
     the split leaves `(x^2 - 1) Sqrt[1 + x^2]`); the pieces return to this method
     when the tower cannot be built.  Two different monomials in one Kummer class
     are separate pieces, and a non-elementary piece there is no certificate.
     **Conics over Q(params)** (v0.6106): a conic radicand with parameters in
     its coefficients (`Sqrt[a x^2 + b x + c]`) is parametrised before any
     analysis over the curve, through a point `{g0, Sqrt[q(g0)]}` over
     `Q(params)(Sqrt[q(g0)])` when no rational point exists; the single
     generator `w` is rescaled to `d/dw` (Lemma 3.4, now also with no curve), so
     the integral is a rational one in `w`, done with the radicals of the
     parameters as indeterminates (quadratic pole primes only are solved for
     their roots, radicands factored; higher-degree primes and residue values
     like `Sqrt[-b c^2]/(2 b c^2)` go through the residue field, with the gcd
     over `K(s)`, `s^2 = v`, taken by `ExtGCD`).  Only an answer verified by
     `PossibleZeroQ` is returned; no certificate is issued over `Q(params)`.
     **Norm-search logands over Q(params)** (v0.6110): the units u = a + b y
     with N(u) = c p^k may have coefficients and norm constant in
     `Q(params)` (before, only a numeric c was kept). Every radical of a
     parameter is written in one convention, `PowerExpand` on the factored
     radicand (the one the y-values of places already used):
     `Sqrt[-2 a b] -> I Sqrt[2] Sqrt[a] Sqrt[b]`. Then constants that come out
     of separate `Solve` calls lie in one field `Q(params)(Sqrt[a], Sqrt[b], ...)`,
     and a relation between them is an identity there rather than true in only
     part of parameter space. The vanishing order of a unit at an unramified
     place is read from its norm, without the sheet sign against the principal
     root. Shapes (k, db) are searched lazily, stopping at the first unit that
     realises the residues. `(a x^2 - b)/((a x^2 + b) Sqrt[a^2 x^4 + b^2])` is
     answered in 1 s:
     `I/(2 Sqrt[2] Sqrt[a] Sqrt[b]) (Log[-I Sqrt[2] Sqrt[a] Sqrt[b] x - y] - Log[-I Sqrt[2] Sqrt[a] Sqrt[b] x + y])`.
     When one radical of the integrand normalises to several
     (`Sqrt[x (a^2 x^2 + b^2)] -> Sqrt[x] Sqrt[a^2 x^2 + b^2]`), each gets its own
     own-radical candidate with the others principal. The keys are taken on
     radicands in the original variables, so a radicand that a later flattening
     rewrites still finds its own root:
     `(a x - b)/((a x + b) Sqrt[a^2 x^3 + b^2 x])` comes back through
     `Sqrt[a^2 x^3 + b^2 x]/Sqrt[x]`.
     **Monomial and two-point Kummer substitutions** (v0.6112), for a root of
     degree >= 3 with rational radicands; each is literal both ways, so no
     branch is chosen:
     - x = u^k when a power x^(p/k) sits inside a radicand (x^(p/k) -> u^p is
       exact for principal powers);
     - the two-point Kummer parameter. When f = R(x) P with
       P^q = c (x - al)^n1 (x - be)^n2 prod (x - ga)^(q m), n1 + n2 = q r and
       gcd(n1, q) = 1 (two branch points, genus 0), psi = Q^u M^v (Bezout
       u n1 + v q = 1) satisfies psi^q = c^u M exactly, so x and P are
       rational in psi. One finite branch point is the same with the other at
       infinity (M = x - al): 1/(u^5 (a + b u)^(2/3)) is rational in psi. An
       image that u = w^j reduces is reduced and offered this parameter before
       it is handed on. The rational image goes to `BronsteinRational` first;
     - x = 1/w, then u = w^k. A radicand B(1/w) = w^s B0(w) is written
       w^(s e) B0^e, and the back map reads B0^(1/q) as the literal radical
       times w^(-s/q).

     Answers come back through the integrand's own radicals. Examples:
     `(a/x + b)^(1/3) (c/x + d)^(2/3)`, `x^(4/5) (a/x^(4/5) + b)^(5/4)`,
     `(a Sqrt[x] + b)^(2/3)/(c Sqrt[x] + d)^(2/3)`, `(a x^4 + b x^3)^(1/4)`,
     `x^4/(a x^4 + b)^(5/4)`, `x^(4/3)/(a Sqrt[x] + b)^(2/3)`.
     **Substitution pre-pass** (v0.6105): a radical of a transcendental kernel
     changes the variable -- `u = Sin x` with `y = Cos x` as the algebraic
     generator (`Sqrt[Sin[x]] -> Sqrt[u]/Sqrt[1 - u^2]`), `u = E^x` for
     hyperbolic and exponential radicals, `x = u^k` for `Tan[Sqrt[x]]`, `x = E^u`
     for radicals of `Log[x]`, `x = Tan[u]` (exponential form) for radicals of
     `ArcTan[x]` -- and a root nested over a conic in `X = x^k`
     (`(x^3 + Sqrt[x^6 - 1])^(1/3)`) is parametrised by that conic's Euler
     parameter `w`, with `x = X(w)^(1/k)` a flat radical over `Q(w)`.  Each
     substitution is a differential-field isomorphism, so a certificate for the
     image (Trager first when it is algebraic) certifies the integrand; an answer
     maps back (`y -> Cos[x]`, never `Sqrt[1 - Sin[x]^2]`) and is verified in `x`.  When the
     principal surface fails the gate, the surface written through the
     integrand's **own radicals** is tried (v0.6102: every back rule -- the
     simple radical, each flattened root, a conic's radical behind an Euler
     step -- whose radicand came from one integrand radical `c = A b^(1/k)` is
     read as `c/A`, which is `b^(1/k)` on the integrand's branch everywhere; a
     radical behind an Euler step is recorded in its original form, since its
     image `Sqrt[R(w)]` can sit exactly on the cut over a real interval).  A
     non-elementary case or a
     not-yet-ported case declines cleanly (never a wrong answer).  Time budgets
     (v0.6087): in the Automatic cascade three wall-clock backstops apply --
     `ParallelMixed`$ParallelMixedTimeBudget` (45 s, the solve; past it
     `{"failed", "time budget exceeded"}`), `$ParallelMixedVerifyBudget` (15 s,
     the `PossibleZeroQ` verification; past it the answer is declined) and `$RewriteBudget` (30 s, the real-form rewrite
     of the logarithms) -- so the stage can never hang an interactive
     `Integrate`.  An explicit `Method -> "ParallelMixedTower"` (or
     `Integrate\`ParallelMixedTower[f, x]`) Blocks all three to `Infinity`: the
     method runs until it decides, and any limit is the caller's own
     `TimeConstrained`.  Every explicit answer is therefore verified to completion
     (an exhausted verify budget used to accept the antiderivative as the
     principal branch unverified).  **Every answer is an antiderivative for
     all complex x** (v0.6093), decided by `PossibleZeroQ[D[F, x] - u f]` alone
     for one global unit `u ∈ {1, -1, I, -I}` (the other root of `y^2 = q`, or
     `Sqrt[q] = I Sqrt[-q]`); a surface whose sign flips between regions is
     declined (it used to be accepted, after numeric sampling, as "the
     principal-branch answer, valid on each real component"), and so is a
     verification that exhausts its budget.  There is no option to skip or weaken
     the check (`ParallelIntegrateMixed` no longer declares the never-read
     `"Verify"` option).  Acceptance is on positive evidence only
     (v0.6089): a verified unit factor, dependence on x, no `Hold`, and no escaped
     Module local (a `Temporary` symbol other than a `Function`'s bound variable or
     the integration variable, which the u = x^k pre-pass names with `Unique`; v0.6098).
     A `$RecursionLimit` overflow inside the method, which does not abort but
     degrades evaluation, gives `{"failed", "internal error: $RecursionLimit
     exceeded"}` -- never an answer or a certificate.
     Cascade-gated to skip pure rational functions (BronsteinRational's job)
     and, as of v0.191, pseudo-elliptic `F/R^p` integrands (a fractional power
     of a degree-≥3 polynomial), which are the following Goursat stage's
     exclusive domain and on which the tower search only grinds before declining.
  14. `Integrate\`GeneralisedGoursat[f, x]` (`GoursatAlgebraic` until
     2026-11-28) — runs **last** (moved here in v0.191; described as item 7b
     above), the deterministic pseudo-elliptic
     specialist that closes the `F/R^p` integrands the general stages leave.
  15. `GRTable` (v0.6493) — the Gradshteyn & Ryzhik table (see
     [Integrate`GRTable](#integrategrtable) below), after every other stage,
     the ParallelMixedSpecial and Roach Meijer G tails included: a reference
     table is the fallback, so an integrand any algorithm closes keeps that
     algorithm's form.
  If every stage gives up the call bubbles back unevaluated.
- `Method -> "<name>"` option (3rd argument) bypasses the cascade and
  dispatches strictly to a single subroutine, with no fallback. For
  `"Trager"`, `"TragerKauers"`, `"Groebner"`, `"Bertrand"`, `"Bronstein"`,
  `"GeneralisedGoursat"` and `"Roach"` the method also stays inside its own
  algorithm (v0.7023): a rational part is integrated by `"BronsteinRational"`
  alone, a polynomial part term by term, Bronstein's kernel substitutions skip
  their shortcut through the cascade, and Roach's integration by parts finds
  its antiderivative by Roach's indefinite method. The packages read
  ``Integrate`PinnedMethodQ[]`` (True while the innermost `Integrate` call was
  pinned); ``Integrate`PinnedCascadeCount[]`` counts the Automatic `Integrate`
  calls a pinned method makes. ``Integrate`InsideQ[]`` is True while any
  `Integrate` call (indefinite or definite) is being evaluated: a method's own
  entry point called outside it (`Trager`TragerIntegrate` at the prompt) is a
  pinned request of the method (attributes `Protected`). Other methods still hand sub-integrals to the
  Automatic cascade (DerivativeDivides' substituted integrand, the
  radical substitutions' rational integrand, Newton-Leibniz' antiderivative):
  - `"Automatic"` — default cascade above.
  - `"BronsteinRational"` — `Integrate\`BronsteinRational[f, x]`.  The list
    form selects the algorithms of Bronstein, *Symbolic Integration I*, ch. 2:
    `Method -> {"BronsteinRational", "Hermite" -> h, "LogPart" -> l, "RealForm" -> r}`
    (each sub-option optional, `Automatic` by default; the same rules are
    accepted as trailing options of `Integrate\`BronsteinRational`):
    - `"Hermite"`: `"Linear"` (Mack's linear version, §2.2), `"Quadratic"`
      (the original quadratic version, §2.2) or `"HorowitzOstrogradsky"`
      (§2.3, one linear system).  Native FLINT (`fmpq_poly`, `fmpq_mat`) for
      rational coefficients; parameters and algebraic numbers use the Expr
      implementation of the linear version whatever is chosen.
    - `"LogPart"`: `"LazardRiobooTrager"` (§2.5, subresultants),
      `"RothsteinTrager"` (§2.4: the resultant factored over Q, then
      gcd(D, A - a D') over each Q(a)) or `"Czichowski"` (§2.6: the reduced
      lex Gröbner basis of (D, A - t D'), x > t, on the in-tree FLINT
      engine).  RothsteinTrager is native for rational coefficients and falls
      back to LazardRiobooTrager otherwise.  Czichowski does not fall back: its
      theorem is stated over Q here, so a piece with a coefficient outside Q
      (a parameter, `Sqrt[2]`, `I`) emits `Integrate::czdec`, naming the piece
      and the reason, and the integral stays unevaluated.  The basis and the
      `{Q_i, S_i}` pairs themselves are `Integrate\`CzichowskiLogPart`.
    - `"RealForm"`: `"Rioboo"` (the real form for quadratic residue factors and
      the sparse/biquadratic/palindromic shapes, else a RootSum), `"LogToReal"`
      (Bronstein's general LogToReal, §2.8: the exact roots of every residue
      factor (FLINT `qqbar`), `a Log[S(a, x)]` for a real root and
      `u Log[A^2 + B^2] + v LogToAtan(A, B)` for `u + I v`, by Rioboo's
      continuous LogToAtan; a coefficient past a quadratic surd is written as a
      `Root` object) or `None` (no real form: `Sum RootSum[Q_i, # Log[S_i] &]`,
      every residue factor of degree >= 2 kept as a RootSum, a rational
      residue written `c Log[S(c, x)]`, and no pair of Logs folded into an
      `ArcTanh`).  `Automatic` is `"Rioboo"`: on benchmark 266 the
      general LogToReal (in radicals, kept only when smaller) never produced a
      smaller answer than the shape dispatch or the RootSum the reference
      keeps, and only cost time.  A real form exists only over a real
      coefficient field (residues closed under conjugation): with a non-real
      coefficient (`I`) every `"RealForm"` gives the complex log sum over the
      residues, written out when each residue factor has degree at most 2
      (a factor of higher degree keeps the RootSum over the denominator's
      roots, closed in radicals only for the quadratic/biquadratic shapes).
      The algebraic-constant pass writes a residue back in radicals only as a
      square-root tower: never by the cubic or quartic formulas (a constant
      already carrying such a root excepted), whose casus-irreducibilis forms
      are large and sit on branch cuts through cancelling imaginary parts.
    The `Automatic` choices were measured on all 36 combinations over
    benchmark 266 (`benchmarks/266-rational-integration/REPORT.md`,
    "Algorithm grid"): `"Hermite" -> "Linear"` (the three variants are within
    noise of each other); `"LogPart"`: RothsteinTrager over Q while every
    irreducible residue factor has degree at most 8, else Czichowski (4-5x
    faster than either alternative on the high-degree irreducible families),
    else LazardRiobooTrager (parameters, radicals, Root coefficients);
    `"RealForm" -> "Rioboo"`.  The explicit `"LogToReal"`
    declines (to `"Rioboo"`) for a residue factor of degree above 6 or with
    coefficients past 256 bits, where exact root arithmetic cannot be
    interrupted; Automatic's radical form is tried only up to degree 4.
    **Smallest field.** Under `"Rioboo"` / Automatic the residue pairs
    `(Q_i, S_i)` of a piece are closed one at a time: the shape dispatch, the
    linear closer, then Bronstein's LogToReal when every coefficient of the
    real form is rational or a quadratic surd (the roots of Q_i in radicals of
    degree at most 2: `(4 - 4 x + 4 x^2 - 4 x^3)/(x^4 - 2 x^3 + 6 x^2 + 10 x +
    5)`, a quartic split over Q(Sqrt[5]) with no dispatch shape, comes out in
    `Sqrt[5]` ArcTans and Logs), and otherwise the
    pair's own `RootSum[Q_i, # Log[S_i] &]`.  Cubic and quartic formulas
    (Cardano, Ferrari) and the trigonometric forms of cyclotomic roots are
    not used: `1/(x^3 + x + 1)` in Cardano radicals is 320 leaves against the
    RootSum's 29.  One pair left as a RootSum no longer sends
    the whole piece to the RootSum over the roots of its denominator:
    `Integrate[1/(x^7 + 1), x]` is `1/7 Log[1 + x] + 1/7 RootSum[1 + #1 + ... +
    #1^6 &, Log[x + #1] #1 &]`, and `(x^3 + 2)/(x^6 - 3 x^4 + 3 x^2 + 7)` keeps
    its `ArcTan[x]` beside a RootSum over its quartic residue factor (73
    leaves; 1065 of complex radicals before).  When the piece is one residue
    factor of the denominator's own degree the two fields coincide, and the
    shorter spelling is kept (`1/(x^3 + x + 1)` stays `RootSum[1 + #1 + #1^3 &,
    Log[x - #1]/(1 + 3 #1^2) &]`); a real elementary form of the denominator's
    RootSum (the palindromic quartic) is asked for first and preferred to a
    RootSum, at the cost that fallback always had.
    **Field-degree bound (Automatic).** The real form of a pair `(Q, S)`,
    `d = deg Q`, has its coefficients in `K(a, conj a, I)` (a real subfield),
    of degree at most `N = 2 d (d - 1)` over the coefficient field `K`, so in
    reduced radicals it is at most about `N` times the spelling of the pair's
    RootSum (measured: 3-9x on the explicit forms the dispatch is meant for,
    under `N = 24` for a quartic).  Under `"RealForm" -> Automatic` an explicit
    form of a pair (shape dispatch, LogToReal in radicals, or the
    denominator-root form for the whole piece) past that bound is nested-radical
    swell, not the answer in its field, and the pair keeps its RootSum: the D4
    residue factor `1 - 539136 z^2 + 74386833408 z^4` with a log argument cubic
    in the variable was written out at 142 733 characters (450x the RootSum)
    and then reduced by RootReduce in the splitting field for 65 s, to 757
    leaves; it is now its 54-leaf RootSum in 1.7 s.  Each pair is dispatched
    once.  An explicit `"RealForm" -> "Rioboo"` still writes the form out.
    An invalid sub-option value (`"Hermite" -> "Bogus"`) emits
    `Integrate::bdmtdopt`, naming the accepted values, and leaves the call
    unevaluated, in the `Method` list and as a trailing option of
    `Integrate\`BronsteinRational` alike.
    `Integrate[(x^4 - 3 x^2 + 6)/(x^6 - 5 x^4 + 5 x^2 + 4), x, Method ->
    {"BronsteinRational", "LogPart" -> "Czichowski", "RealForm" -> None}]` is
    `RootSum[1 + 4 #1^2 &, Log[-3 x + x^3 - 4 #1 + 2 x^2 #1] #1 &]`
    (Bronstein's example 2.6.1); with `"RealForm" -> "LogToReal"` it is
    Rioboo's continuous `ArcTan[x] + ArcTan[x^3] + ArcTan[(x - 3 x^3 + x^5)/2]`.
  - `"DerivativeDivides"` — `Integrate\`DerivativeDivides[f, x]` (direct **and**
    the more thorough Eliminate/Solve branch search).  The list form
    `Method -> {"DerivativeDivides", "Substitution" -> u}` **pins** the kernel
    `u(x)`: instead of collecting and trialing every `x`-dependent subexpression,
    only that one substitution is attempted (still both strategies, still strict
    — no fallback to other kernels if `u` does not close the integral). E.g.
    `Integrate[Sqrt[x]/(1 + Sqrt[x]), x, Method -> {"DerivativeDivides", "Substitution" -> Sqrt[x]}]`.
    For an exponential kernel `u = E^(c x + d)` the explicit method also
    substitutes `x = (Log[u] - d)/c` into what the direct quotient leaves, so
    the other powers of the same exponential become powers of `u`:
    `E^x Log[E^(2 x) - E^x - 1]` reduces to `Log[u^2 - u - 1]` and closes.  Only
    the explicit method does this; in the Automatic cascade the later stages
    already close those integrands, with smaller answers.  The inverse has to
    eliminate `x`, not rename it: a reduced integrand that still contains
    `Log[u]` (a bare `x` left over) declines the kernel, and so does an
    Eliminate branch that is the inverse of a `Log[c x + d]` kernel (`E^u` left
    over).  `x -> Log[u]` alone applies to every exponential integrand and
    simplifies none of them; `(1 + 5 x^2 + E^x (1 + 4 x + x^2))/(2 Sqrt[E^x + x])`
    stays unevaluated under the method.
    A power kernel `x^n` also offers its root kernels `x^d` (`d | n`), under
    which `x^n` is read exactly as `u^(n/d)`: `x/Sqrt[1 - x^4]` is the `u = x^2`
    substitution, `ArcSin[x^2]/2` (over `u = x^4` it came back as
    `ArcSin[Sqrt[x^4]]/2`, right only where `Re[x^2] >= 0`), and
    `x^3/(1 + x^8)` gives `ArcTan[x^4]/4`. A kernel that is not a subexpression
    is not searched: `Sin[x]^3` over `u = Cos[x]` needs the pinned
    `"Substitution" -> Cos[x]`.
  - `"LinearRadicals"` — `Integrate\`LinearRadicals[f, x]`.
  - `"QuadraticRadicals"` — `Integrate\`QuadraticRadicals[f, x]`.
  - `"LinearRatioRadicals"` — `Integrate\`LinearRatioRadicals[f, x]`.
  - `"ChebychevAlgebraic"` — `Integrate\`ChebychevAlgebraic[f, x]` (Chebychev
    binomial differential `x^p (a x^r + b)^q`).
  - `"GeneralisedGoursat"` — `Integrate\`GeneralisedGoursat[f, x]` (the root-free
    `.m` rewrite: Hermite reduction, covariant symmetry reductions, second level,
    exact verification, and a certified non-elementary partial answer with an
    inactive remainder; item 7b). It replaced `"GoursatAlgebraic"` on 2026-11-28.
    Its domain is `Q(x, R^(1/n))`: an integrand with any other function of `x`
    (`f[x]/(1 + x^2)`, `Sin[x]/Sqrt[x^3 + 1]`, `x^a/Sqrt[x^3 + 1]`) declines, as
    the structural `ratFunQ` gate in `goursat/Common.m` requires. Before the
    gate, `f[x]/(1 + x^2)` was integrated with `f` treated as a constant. An
    `x`-free call (`g[a]`) is a constant of the field.
  - `"GeneralisedGunther"` — `Integrate\`GeneralisedGunther[f, x]` (added
    2026-12-11, unreleased): Günther's method as an algorithm (S. Blake,
    *Günther's Method as an Algorithm: Integrating Superelliptic Differentials
    by Pullback from the Projective Line*, 2026), a `.m` port of its SymPy
    reference `gunther.py` in `src/internal/gunther/`
    (design notes: `docs/notes/GUNTHER_PLAN.md`). The domain is
    `K(x, R^(1/n))`: one radicand `R`, a polynomial or a rational function of
    `x` (`(P/Q)^(1/n) = (P Q^(n-1))^(1/n)/Q`), any `n >= 2`, over `Q`,
    `Q(params)`, or `Q(theta)` for one radical of a rational or `I`. Each
    eigencomponent `f R^(-m/n)` is integrated as a *reduced sum of Günther
    pullbacks* `u = A/(B y^j)`, `y^n = R`:
    1. a Hermite step (one linear system) leaves simple poles away from the
       branch places (a pole at infinity is moved by `x = c + 1/w`);
    2. the residues `lambda = (n p1)^n/(q1'^n r^m)`, computed modulo each
       factor of the denominator, group the poles into fibre candidates and fix
       `deg u = N d0` up to one integer `N`;
    3. the substitution is reconstructed with no nonlinear system: a Newton
       lift of `W0 = (n p1/(eps q1'))^mu r^nu` to `W^n = beta r` modulo
       `E = prod q^(N eps)` and one extended Euclidean (Padé) scheme of
       `(E, W/r_Z)`, for every set `Z` of roots of `r` where `u` vanishes;
    4. `N`: for `n >= 3` the Riemann–Hurwitz bound
       `N d0 <= (2 gamma - 2 + n s)/(n - 2)`; for `n = 2` the order of
       `[D - sigma D]`, read off as the least `N_p` realised over `GF(p)` at two
       good primes;
    5. the remainder `p1/q1 - Sum c_F` (traces over a residue field by a norm)
       must vanish; the answer is
       `G y^-m + Sum b/(n beta) Sum_{alpha^n = beta} alpha^m Log[g/y - alpha]`,
       written as one `RootSum[rho(#^n) &, ...]` per fibre.
    Polynomial arithmetic over `Q`, `Q[t]/(mu)` and `GF(p)` is FLINT's
    (`FLINT\`PolynomialQuotientRemainder`/`PolynomialFieldGCD`/
    `PolynomialExtendedGCD`, `FLINT\`Resultant`). Every answer is verified
    exactly, `PossibleZeroQ[D[F, x] - f]` with `x` complex, before it is
    returned, and then presented by the radical engine's shared pipeline
    (`GeneralisedGunther\`GuntherPresent` -> `Trager\`Private\`presentable` ->
    `RootSumPresent\``: real `ArcTan`/`ArcTanh`/`Log` terms, ArcTan jumps
    repaired, each rewrite verified again), under a CPU budget of its own (6 s)
    after the method's (`Integrate\`$GeneralisedGuntherBudget`, default 30 s,
    `Infinity` for none):
    `Integrate[(x - 1)/((x + 2) Sqrt[x^3 - 1]), x, Method -> "GeneralisedGunther"]`
    is `-2/3 ArcTan[(3 Sqrt[-1 + x^3])/(-1 + x)^2]` (Günther's own example,
    `u = (x - 1)^2/(2 Sqrt[x^3 - 1])`, `N = 3`). A failure to find a pullback
    is a decline (`Integrate` unevaluated, the method symbol `$Failed`): the
    method decides Günther-integrability, a proper subclass of the elementary
    integrals, and never reports non-elementarity
    (`Integrate[-(x^2 + 1)/((x^3 + 2) (x^3 + 1)^(1/3)), x, Method -> "GeneralisedGunther"]`,
    a sum of two pullbacks with shared poles, declines; GeneralisedGoursat
    integrates it). Also stage "08a+" of the Automatic cascade, just before Trager (see **GeneralisedGunther next** under "Trager and Bronstein in the Automatic cascade").
    The package entry points (load with `LoadModule["gunther/GeneralisedGunther.m"]`,
    or through the method symbol):
    - `GeneralisedGunther\`GuntherIntegrate[f, x]` — the verified antiderivative
      or `$Failed` (unpresented);
    - `GeneralisedGunther\`GuntherReduce[f, r, n, m, x]` (v0.7397: its variable is the
      public `GeneralisedGunther\`z`, and each fibre carries `"OrdersModP" -> {{p, N_p}, ...}`,
      the orders at the primes used) — Algorithm G on
      `f r^(-m/n)` as data: `"Status"` (`"pullback"`/`"no"`), `"Reason"`, the
      Hermite part `"G"`, the `"Fibres"` (`"g"`, `"beta"`, `"b"`, `"N"`, `"d"`,
      `"Z"`, `"MinimalPolynomial"` — over a residue field in the generator
      `GeneralisedGunther\`Private\`gz`), `"Mobius"`, `"Certified"` (the
      `N`-search was certified), `"j"`, the normalised `"r"`, `"m"` and the
      `"Antiderivative"`;
    - `GeneralisedGunther\`GuntherElliptic[f, r, x]` — genus one (`n = 2`, `r`
      a squarefree cubic over `Q`; Section 7): logarithms for the torsion
      fibres, `CarlsonRF` for a first-kind part, and the second- and third-kind
      parts as one `Inactive[Integrate]` term (the core has no `R_D`/`R_J`, and
      no derivative rule for `CarlsonRF`: the verifier uses
      `d/dx R_F(x - e1, x - e2, x - e3) = -1/(2 Prod Sqrt[x - e_i])`); an
      elementary integrand comes back with no special function;
    - `GeneralisedGunther\`GuntherPresent[f, F, x]`, `GuntherVerify[f, F, x]`,
      and `$GuntherDebug` (stage timings to stderr).
    Tests: `tests/test_integrate_generalised_gunther.c` (two suites, `GU_SUITE`);
    the 333-problem stress corpus of the paper's appendix,
    `tests/data/gunther_stress.jsonl` (`tools/gunther/export_corpus.py`), runs
    with `tools/gunther/gunther_stress.py`; benchmark 265 with
    `tools/gunther/bench265.py`.
  - `"LaurentPolynomialReduction"` — `Integrate\`LaurentPolynomialReduction[f, x]`
    (v0.7399): the Laurent polynomial substitution method as an algorithm
    (S. Blake, *The Laurent Polynomial Substitution Method as an Algorithm*,
    Algorithm L), a `.m` port of its
    SymPy reference `laurent_subst.py` in `src/internal/laurent/` (one file per
    section of the paper). The domain is `K(x, R^(1/k))`: one radicand `R`, a
    polynomial or a rational function of `x`, over `Q`, `Q(params)` or with
    algebraic constants. Each eigencomponent is normalised to `f r^(n/m)` (`r`
    an `m`-th-power-free polynomial; the radical is carried in the user's own
    `Power[R, 1/k]`, so every rewrite is an identity on every branch) and
    reduced to `Integral A(u) Q(u)^(n/m) du`, `deg Q` in `{1, 2}`, by a
    substitution `u = S(z)/z^k` that is a Laurent polynomial in a Moebius frame
    `z`. Nothing is searched for:
    1. the pole orders `(k, l)` of `u` at `z = 0, oo` are read off the orders
       `o_0, o_oo` of the integrand, `(o_0 + 1) : (o_oo + 1) = k : l`, or, when
       both are `-1`, off the ratio of two residues (Theorem 3.1); integrality
       tests reject almost every integrand with no reduction before any
       polynomial work;
    2. the substitution is `u = r/z^(wm)` for a linear `Q`, and for a
       quadratic one `S` is the polynomial part of one square root of `r`
       (at `oo` for `k < l`, of the reversal for `k > l`, the constant term
       separately for `k = l`, with the two solutions `+-Sqrt[beta]` of the
       exceptional case over `Q(Sqrt[beta])`; Theorem 4.2);
    3. `A` comes from two remainders modulo `N(X) - U E(X)` (Proposition 5.1),
       polynomials in `U` since `deg N > deg E`;
    4. the reduced integral is rational for `q = 1` (`u = v^m`) and for
       `m = 2` (an Euler substitution, at most one square root of a constant
       adjoined); for `m >= 3` and `q = 2` the odd part of `A` integrates
       through `u^2 = delta + v^m/c` and the even part is a residual on a curve
       of positive genus;
    5. the frames are `x`, `1/x`, `x - c`, `1/(x - c)` and
       `(x - c1)/(x - c2)` for `c` among the rational zeros and poles of the
       integrand (at most five centres, `0` included; Section 7), and the
       radicand as given is tried too when it has repeated factors
       (Remark 2.4).
    The rational integrals are BronsteinRational's. Every answer is verified
    exactly, `PossibleZeroQ[D[F, x] - f]`, and then presented by the radical
    engine's shared pipeline (`LaurentReduction\`LaurentPresent` ->
    `Trager\`Private\`presentable`) under its own CPU budget,
    `Integrate\`$LaurentPolynomialReductionPresentBudget` (default 1 s; `0`
    returns the answer as computed, `Infinity` removes the bound); the method's
    own budget is `Integrate\`$LaurentPolynomialReductionBudget` (default 30 s).
    `Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x, Method -> "LaurentPolynomialReduction"]`
    is `-ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]` (`u = x^2 + 1/x^2`,
    `A = 1/(2 u + 4)`); Günther's `(x - 1)/((x + 2) Sqrt[x^3 - 1])` reduces in
    the frame `1/(x - 1)`. When only the odd part integrates, the answer is
    `F + Inactive[Integrate][g, x]` with `f = D[F, x] + g` verified, and `g`
    the even part as a rational function times the radical (the
    GeneralisedGoursat convention: inactive, so the remainder is not handed to
    the Automatic cascade); with no odd part the method declines. A decline
    (`Integrate` unevaluated, the method symbol `$Failed`) says only that no
    tight Laurent reduction exists in the frames tried, never that the
    integral is non-elementary. Method only: not a stage of the Automatic
    cascade. On the two suites of arXiv:2004.04910 it integrates the same 190
    of 191 and 327 of 384 integrals as the reference. With verification
    included, its median times are 0.012 s and 0.008 s, against the
    reference's 0.154 s and 0.082 s on the same machine. Through `Integrate`,
    with the presentation as well, the medians are 0.12 s and 0.064 s, and no
    integral takes more than 1.2 s (the reference's maximum: 11.8 s and 1.7 s).
    The package entry points (load with `LoadModule["laurent/LaurentReduction.m"]`,
    or through the method symbol):
    - `LaurentReduction\`LaurentIntegrate[f, x]` — the verified antiderivative,
      `{"reduced", F, g}`, or `$Failed` (unpresented);
    - `LaurentReduction\`LaurentReduce[f, x, u]` — per eigencomponent, the
      reduction as data: `"Status"` (`"elementary"`, `"reduced"`, `"none"`),
      `"Frame"`, `"q"`, `"k"`, `"l"`, `"w"`, `"m"`, `"n"`, `"u"` and `"v"` (in
      `x` and the radical, `v^m = Q(u)`), `"Q"` and `"A"` (in the symbol `u`),
      `"Residual"`;
    - `LaurentReduction\`LaurentPresent[f, F, x]` and
      `LaurentReduction\`$VerboseLevel` (the stage trace).
    Tests: `tests/test_integrate_laurent.c`, which also runs both suites
    (`tests/data/laurent/`). The benchmark against the reference is
    `tools/laurent/run_suites.m` (`LR_MODE=integrate` for the full `Integrate`
    path) with `tools/laurent/compare.py`.
  - `"Weierstrass"` — `Integrate\`Weierstrass[f, x]` (no denominator gate: applies
    to any rational function of the trig/hyperbolic kernels of `x`, including
    polynomial trig).
    - *Automatic cascade only (no pinnable name):* immediately before Weierstrass,
      a **linear-argument substitution** stage (`src/calculus/integrate_linarg.c`)
      reduces a rational trig/hyperbolic integrand whose kernels all share one
      non-trivial linear argument `a·x + b` (`a` a non-zero number, `a ≠ 1` or
      `b ≠ 0`, with a kernel in a denominator) via `u = a·x + b` to the bare
      integral `(1/a)·(Integrate[f(u), u] /. u -> a·x+b)`. Since Weierstrass always
      substitutes `Tan[x/2]`, a scaled argument would otherwise be multiple-angle
      expanded into a high-degree `Tan[x/2]` rational; this keeps `Integrate[Sec[3x]^2,
      x] = Tan[3x]/3` clean. Declines on bare arguments and on polynomial trig (no
      denominator kernel), so other integrands are untouched.  "A kernel in a
      denominator" is the Weierstrass gate: a negative power of any base that
      depends on `x`, a bare kernel or a sum of kernels (`1/(5 - 3 Cos[2 x + 1])`,
      which before 2026-11-28 fell through to Weierstrass's `TrigExpand` retry
      and its `Cos[1]`, `Sin[1]` coefficients).
  - `"RischTranscendental"` — `Integrate\`RischTranscendental[f, x]`, the recursive
    transcendental Risch algorithm (`src/calculus/integrate_risch_transcendental.c`).
    A decision procedure over a differential transcendental tower.  (The parallel-Risch
    heuristics `"RischNorman"` and `"RischNormanBlake"` were removed in v0.163 —
    `"ParallelMixedTower"` subsumes both.)  Every answer is checked by
    differentiation (`PossibleZeroQ[D[F, x] - f]`) before the cascade accepts it, and
    `Risch`ElementaryIntegralQ` says `True` only for a verified antiderivative (v0.6589).
    It was believed correct by construction, but the 2026-11-16 review found the
    single-extension ansatz solving for the user's parameters. With parameters present,
    the ansatz identities are now solved as linear systems over Q(params)
    (`rt_solve_ansatz`, v0.6591/v0.6592): the coefficients in the tower variables, then
    `Solve` for the unknowns only. Each site names its unknowns, and every other symbol
    is a constant, including a parameter that appears only inside a tower kernel, such
    as `Log[a + u]`. The unknowns may therefore depend on the parameters, a `{}` means
    inconsistent for generic parameter values, and a solution that binds anything but an
    unknown is rejected. In decide mode a lower integral's new logarithm that equals a
    higher monomial is treated as foreign to the lower field (v0.6592), so
    `Log[u] Log[1 + u]`, `Log[a + u]/u` and `Log[a + u] Log[b + u]` are certified not
    elementary. A log part with algebraic residues of degree ≥ 3 is a RootSum,
    verified by `PossibleZeroQ` (v0.6593): `1/(u (1 + Log[u] + Log[u]^3))` takes
    0.01 s (it was a 27–68 s decline). `Risch`ElementaryIntegralQ` skips the Cherry
    special-function stage, whose answers are never elementary evidence. The flat
    ansatz fallbacks are skipped when the field decision proves the integrand not
    elementary (v0.6599): `TrigToExp[u^5 ArcTan[u]^3]` takes 0.1 s (it was 16–18 s).
    `Risch`RationalSpan` decides Q-linear relations over algebraic constants: a
    unique non-rational solution, `RootReduce`d, is a proof (v0.6599), so
    `E^(Sqrt[2] u) + E^(2 u)/u` and `E^u u^Sqrt[2]/(1 + u)` are certified.
    Since v0.7478 (issue #288) the decision is exact over every constant field the
    known transcendence theorems reach. Algebraic constants are split over a
    primitive element θ (`ToNumberField`): the identity's numerator, reduced modulo
    the minimal polynomial of θ, must vanish coordinate-wise, a system over Q (the
    `iota` split of Q(i) is the case θ = i). A set of transcendental constants that
    is algebraically independent becomes a set of indeterminates: `Pi`, `E^a` and
    `Log[a]` for algebraic `a` on their own, `E^a1, ..., E^ak` with Q-independent
    `a_j` (Lindemann-Weierstrass), and `Pi` with `E^(q Pi Sqrt[d])` (Nesterenko).
    Anything else is undecided (`Pi` with `E` is an open problem). The field
    decision takes the same route: an integrand's independent transcendental
    constants become generic parameters, unless it has a logarithmic kernel or a
    non-`E` exponential, which could make the same constant inside the tower. The
    tower Risch DE runs an exact mode over Q(i)(θ): every canonical form is the
    unique reduced fraction `Sum c_j(vars) θ^j / D(vars)`, written back in a basis
    of products of the atoms, with exact Euclidean division and gcd, and
    `FactorList` over Q(i)(θ). So `E^-Sin[x] Cos[Pi x]^2`, `Sin[x^2] E^-Cos[x]`,
    `E^-Sin[x] Cos[Sqrt[2] x]`, `E^-Sin[x] Cos[Sqrt[2] x] Cos[Sqrt[3] x]` and
    `E^-Sin[x] Cos[2^(1/3) x]` are certified not elementary, and their elementary
    neighbours (`D[E^-Sin[x] Cos[Sqrt[2] x], x]`) are decided `True`.  Cases:
      - rational: delegated to `Integrate\`BronsteinRational`;
      - logarithmic polynomial `P(x, Log[u])`: the recursive primitive-
        polynomial coefficient matching, with a limited-integration oracle that
        folds a would-be new logarithm back into the tower (e.g.
        `Integrate[Log[2 x + 3], x]`, `Integrate[Log[x]/x, x]`);
      - exponential (Laurent) polynomial `sum_i p_i(x) E^(i u)`, `u` polynomial
        in `x`, `i` positive or negative: the powers of `E^u` decouple and each
        `i != 0` term solves the Risch differential equation
        `q_i' + i u' q_i = p_i` by a polynomial ansatz
        (`Integrate[x E^x, x] = (x-1) E^x`, `Integrate[x E^(x^2), x] = E^(x^2)/2`,
        `Integrate[(E^x+E^(-x))/2, x] = Sinh[x]`);
      - Hermite reduction for a repeated pole of `theta = Log[u]` or
        `theta = E^u` (the latter when `D` is coprime to `theta`):
        `Q = H(theta)/Hden(theta) + sum_j c_j Log(g_j)` with
        `Hden = gcd(D, dD/dtheta)`, solved by `SolveAlways` over `theta` and `x`
        (`Integrate[1/(x (1+Log[x])^2), x] = -1/(1+Log[x])`,
        `Integrate[E^x/(1+E^x)^2, x] = -1/(1+E^x)`);
      - a coupled hyperexponential case (a unified ansatz
        `Q = sum_i w_i(x) E^(i u) + H(E^u)/Hden(E^u) + sum_j c_j Log(g_j)` solved
        by `SolveAlways` over `theta` and `x`) that closes mixed
        polynomial-plus-log exponentials such as
        `Integrate[1/(1 + E^x), x] = x - Log[1 + E^x]`, and — with the Hermite
        term `H/Hden` fused in (the `theta`-coprime denominator split into its
        repeated part `Hden = gcd(Dtil, dDtil/dtheta)` and squarefree radical) —
        the repeated / `theta = 0` exponential poles
        `Integrate[1/(1 + E^x)^2, x] = x + 1/(1 + E^x) - Log[1 + E^x]`,
        `Integrate[1/(E^x (1 + E^x)^2), x]`, `Integrate[1/(1 + E^x)^3, x]`;
      - a multi-kernel **sum-of-exponentials** case: an integrand that
        exponentializes to a sum `sum_k p_k(x) E^(W_k)` of NON-commensurate
        exponentials `E^(W_k)` (e.g. the `(1 ± I) x` pair from `E^x Sin[x]`)
        decouples — each term integrates by its own Risch DE
        `q_k' + W_k' q_k = p_k` — closing `Integrate[E^x Sin[x], x]`,
        `Integrate[x E^x Sin[x], x]`, `Integrate[E^(2x) Cos[3x], x]`, ... (via
        the complex exponentials the answer is left in an I-laden `Cosh`/`Sinh`
        form, a `Simplify` opportunity; the diff-back is exactly `0`);
      - nested **logarithmic** and **exponential tower** cases: a rational
        function of a chain of nested logarithms (`Log[x]`, `Log[Log[x]]`, ...) or
        nested exponentials (`E^x`, `E^(E^x)`, ...) is integrated over the tower
        derivation `D = d/dx + sum_i Dt_i d/dt_i` by one unified `SolveAlways`
        ansatz over all tower variables, closing
        `Integrate[1/(x Log[x] Log[Log[x]]), x] = Log[Log[Log[x]]]`,
        `Integrate[Log[Log[x]]/(x Log[x]), x] = Log[Log[x]]^2/2`,
        `Integrate[E^x E^(E^x), x] = E^(E^x)`, ...  The tower cases are
        bounded-ansatz searches and so are diff-back verified (a non-elementary
        integrand declines rather than returning a spurious form); a whole-tower
        rationality gate and a single-kernel nesting gate keep the other cases
        from ever certifying a wrong nested answer;
      - the **genuine one-extension-at-a-time recursion** (Bronstein ch. 5),
        which the flat tower ansatz above cannot express: it builds
        the ordered differential tower (structure-theorem triangularity check) and
        peels one kernel at a time, integrating the polynomial/Laurent part in the
        top kernel *coefficient by coefficient* — each coefficient integral is an
        integration in the LOWER field (the recursion), bottoming out in `C(x)`.
        This closes **mixed exp/log towers** and **rational lower-field
        coefficients** the single-kind flat cases decline, e.g.
        `Integrate[E^x/x + E^x Log[x], x] = E^x Log[x]`,
        `Integrate[Log[1+E^x] + x E^x/(1+E^x), x] = x Log[1+E^x]`,
        `Integrate[1/(x^2 Log[x]) - Log[Log[x]]/x^2, x] = Log[Log[x]]/x`; diff-back
        verified, so non-elementary mixed integrands (`E^x Log[x]`) decline.  A
        **proper rational part** at a logarithmic top level (a genuine `t_n`-pole)
        is integrated by tower **Hermite reduction + Rothstein–Trager**
        (`H(t)/Hden + sum_j c_j Log(g_j)`, `Hden = gcd(den, d den/dt_n)`, constant
        residues), closing `Integrate[1/(x Log[x] (1+Log[Log[x]])^2), x] =
        -1/(1+Log[Log[x]])` and `Integrate[1/(x(1+Log[x])) + E^x, x] = E^x +
        Log[1+Log[x]]` (a non-constant residue declines).  For an **exponential**
        top level the Laurent and log parts couple, so a proper `t_n`-pole is closed
        by a unified coupled-hyperexponential ansatz over the tower derivation, e.g.
        `Integrate[(2 Log[x]/x) E^(Log[x]^2)/(1+E^(Log[x]^2)), x] =
        Log[1+E^(Log[x]^2)]`.  The exponential Laurent step solves a **field Risch
        differential equation** `q_i' + i w_n' q_i = p_i` in the lower field for each
        power; a `q_i` that is rational there — with an arbitrary denominator, by the
        RDE denominator theorem `q_i = h/Denominator[p_i]` with `h` a bounded
        polynomial — is found, closing
        `Integrate[(2/x - 1/(x Log[x]^2)) E^(Log[x]^2), x] = E^(Log[x]^2)/Log[x]`
        (`q = 1/Log[x]`) and
        `Integrate[(2 Log[x]/(x(1+Log[x])) - 1/(x(1+Log[x])^2)) E^(Log[x]^2), x] =
        E^(Log[x]^2)/(1+Log[x])` (`q = 1/(1+Log[x])`, non-monomial denominator).
        A structural pre-pass re-splits an **evaluator-merged exponential monomial**
        `E^(a+b) -> E^a E^b` (the evaluator folds `E^x E^(E^x)` into `E^(x+E^x)`,
        whose exponent carries the foreign kernel `E^x` and breaks tower
        independence), restoring the independent basis `{E^x, E^(E^x)}` and closing
        `Integrate[E^x E^(E^x)/(1+E^(E^x)), x] = Log[1+E^(E^x)]` (the non-elementary
        `E^(E^x)/(1+E^(E^x))` still declines);
      - a trig/hyperbolic front-end (`TrigToExp` -> exponential machinery ->
        `ExpToTrig`) that closes `Sin`, `Cos`, `Sinh`, `Cosh`, `Sin[x]^2`,
        `Sin[x] Cos[x]`, `Tan`, `Tanh`, ...; through the complex substitution
        `Tan`/`Tanh` come out in a correct but I-laden form (e.g.
        `I x - Log[1 + E^(2 I x)] = -Log[Cos[x]]`) that no current simplifier
        reduces to real closed form (a `Simplify` improvement opportunity).
        A structural pre-pass `rt_powers_to_exp` re-exposes a **transcendental
        general power** `b^e` (base `b != e`, non-rational exponent) as a raw
        base-e kernel `E^(e Log b)` — the evaluator collapses `E^(c Log b) -> b^c`,
        so a trig/inverse-trig *of a logarithm* hides its exponential kernels as
        general powers (`Cos[x Log x] -> (x^(I x) + x^(-I x))/2`, kernels
        `E^(±I x Log x)`) and evades every `Exp`/`Power[E, .]`-keyed recognizer.
        Rewriting without going through the evaluator keeps the raw `Power[E, .]`
        spelling the tower collectors/substitution already match, with `Log b` a
        genuine logarithmic sub-kernel; the exponent is split so an
        evaluator-merged polynomial coefficient (`x^2 x^(I x) -> x^(2+I x)`) peels
        back to an algebraic power times the shared primitive kernel `x^(I x)`.
        This closes the elementary mixed log/exp-power towers
        `Integrate[Cos[Log x], x] = (x/2)(Cos[Log x] + Sin[Log x])`,
        `Integrate[Sin[Log x], x] = (x/2)(Sin[Log x] - Cos[Log x])`,
        `Integrate[x^I, x] = (1/2 - I/2) x^(1+I)`,
        `Integrate[x^x (1 + Log x), x] = x^x`, and
        `Integrate[3 x^2 Cos[x Log x] - x^3 (1 + Log x) Sin[x Log x], x] =
        x^3 Cos[x Log x]`; the non-elementary siblings (`Cos[x Log x]`, `x^x`)
        still decline;
      - `K E^(a x^2 + b x + c)` (`a != 0`) → `Erf`/`Erfi` (Gaussian fast-path).
        The rule needs a root `r` of `-a`, and either root gives an antiderivative.
        It takes `PowerExpand[Sqrt[-a]]` when that squares exactly to `-a` and
        brings in no `I`; otherwise it takes `Sqrt[-a]` (v0.7482, issue #293). So
        `Integrate[E^(-x^2/(2 d^2)), x] = d Sqrt[Pi/2] Erf[x/(Sqrt[2] d)]`, no
        longer in terms of `Sqrt[1/(2 d^2)]`, and the integral of the scaled
        Gaussian density over `{-s d, s d}` is `Erf[s/Sqrt[2]]` for every `d`;
      - `g E^f` with `f = p/q`, `q = s^2` a perfect square → up to two `Erfi`
        error-function terms (Cherry 1989 §3, completing-square), emitted in the
        same solve as the `ei` terms: `Integrate[(1/x+1/x^2)E^(1/x^2),x] =
        -ExpIntegralEi[1/x^2]/2 - Sqrt[Pi] Erfi[1/x]/2`, and (symbolic parameter)
        `Integrate[E^((x^4+a)/x^2),x] = (Sqrt[Pi]/4)(Erfi[(x^2+Sqrt[a])/x]/E^(2Sqrt[a])
        + E^(2Sqrt[a]) Erfi[(x^2-Sqrt[a])/x])`. A non-square `q` gives no erf term;
      - `g E^f` with `g, f` rational in `x` → `ExpIntegralEi` (Cherry 1989, base
        field) — the general rational exponential integral. The `ei` arguments
        `f + alpha_i` are generated by the resultant `Res_x(g1, p + alpha q)`
        (`f = p/q`, `g1` = the `q`-coprime part of `den(g)`) plus the `q`-side
        term `f` itself, and `y` + the constants solved as one linear system over
        the rational matching identity `g = y' + f' y + sum_i c_i f'/(f+alpha_i)`;
        emits `y E^f + sum_i c_i E^(-alpha_i) ExpIntegralEi[f+alpha_i]`. Closes
        e.g. `Integrate[E^(1/x),x] = x E^(1/x) - ExpIntegralEi[1/x]`,
        `Integrate[E^x/(x+1)^2,x] = ExpIntegralEi[x+1]/E - E^x/(x+1)`,
        `Integrate[(x^2+3)E^x/(x^2+3x+2),x] = E^x - 7 ExpIntegralEi[x+2]/E^2 +
        4 ExpIntegralEi[x+1]/E`, and nonlinear exponents
        `Integrate[E^(x^2)/x,x] = ExpIntegralEi[x^2]/2`. A narrow `(M E^(a x + b))/
        (c x + d)` fast-path handles the linear case in O(1). Higher-multiplicity
        poles close (the elementary part `y` carries the pole to multiplicity
        `m-1`), e.g. `Integrate[E^x/(x+1)^3,x] = ExpIntegralEi[x+1]/(2E) -
        E^x(x+2)/(2(x+1)^2)`. **Real algebraic** `ei`-argument constants are
        admitted (Cherry's algebraically-closed constant field): the resultant
        roots may be irrational reals and the coefficients are solved over the
        extension they generate — `Integrate[E^x/(x^2-2),x] =
        (E^Sqrt[2] ExpIntegralEi[x-Sqrt[2]] - E^(-Sqrt[2]) ExpIntegralEi[x+Sqrt[2]])
        /(2 Sqrt[2])` (Cherry p.894), also `E^x/(x^2-x-1)` (golden ratio) etc.
        A single irreducible-quadratic denominator with **complex** conjugate
        roots closes with a conjugate pair of `ExpIntegralEi` over the number field
        the roots generate — `Q(i)` **and** `Q(i sqrt d)`:
        `Integrate[E^x/(x^2+1),x] = (I/2)(ExpIntegralEi[x+I]/E^I - E^I
        ExpIntegralEi[x-I])`, `E^x/(x^2+x+1)` (over `Q(i sqrt3)`), `E^x/(x^2+3)`,
        `E^x/(x^2+2x+5)`, a numerator `(2x+1)E^x/(x^2+x+3)` (over `Q(i sqrt11)`),
        and the polynomial-part case **d12** `Integrate[(x^2+1)E^x/(x^2+x+1),x] =
        E^x + (complex-conjugate ei pair)`. The lone conjugate pair closes over ANY
        `Q(i sqrt d)` — a shifted center (`E^x/(x^2+2x+3)`, `E^x/(x^2+2x+7)`,
        `(3x+1)E^x/(x^2+2x+3)`) that the direct number-field `Solve` cannot crack is
        solved over Q by the `{1, chs}`-basis fallback. Complex poles mixed with a
        `P2`/reciprocal term (`E^(1/x)/(x^2+1)`) and degree-`≥3` constants
        (`E^x/(x^3-2)`) are deferred and decline cleanly. A constant exponent offset
        `E^(c + h(x))` (e.g. `E^(1/x+2) = E^2 E^(1/x)`) is factored out before matching.
        A **multi-term**
        exponential `Sum_i p_i E^(i w)` (rational in a single kernel `E^w`, several
        commensurate Laurent terms) that the single-shape matcher cannot peel is
        integrated term-by-term (Cherry Thm 5.4 case b) —
        `Integrate[(E^x+E^(2x))/(x-1),x] = E ExpIntegralEi[x-1] +
        E^2 ExpIntegralEi[2x-2]`, `E^x(E^x+1)/((x-1)(x-2))`;
      - **error-function integration of transcendental Liouvillian integrands**
        (Knowles 1992/93, the layer above Cherry): an integrand that may itself
        contain `Erf`/`Erfi` is closed in terms of elementary functions plus
        `Erf`/`Erfi` over the `RT_PRIM` Liouvillian-primitive tower. For each
        exponential monomial `e^w` the perfect-square gate (`-w = u^2 -> erf(u)`,
        `+w = u^2 -> erfi(u)`) generates the error-function arguments, and
        `v + Sum_i k_i erf(u_i)` is solved as one linear system over the constants
        (diff-back verified): `Integrate[E^(-x^2-Erf[x]^2),x] = (Pi/4) Erf[Erf[x]]`,
        `Integrate[Erf[x] E^(-x^2-Erf[x]^2),x] = -(Sqrt[Pi]/4) E^(-Erf[x]^2)`,
        `Integrate[2 E^(-x^2) Erf[x] - 3 E^(-1/x^2)/x^2,x] = (Sqrt[Pi]/2) Erf[x]^2 +
        (3 Sqrt[Pi]/2) Erf[1/x]`; `Integrate[x E^(-x^2-Erf[x]^2),x]` correctly
        declines (no erf-elementary antiderivative). The **radical (quasiquadratic)**
        case is also handled (Knowles Part I §6, Ex 8.1): when a top exponential
        hides an algebraic factor `E^(l/2 Log[g]) = g^(l/2)`, it is pulled out first,
        surfacing a half-integer power of a log tower variable; the erf argument is
        then a radical `1/Sqrt[Log g]`, solved in `s = Sqrt[Log g]` — e.g.
        `Integrate[E^(1/2 Log[Log[x]] - 1/Log[x])/(x Log[x]^2),x] =
        -Sqrt[Pi] Erf[1/Sqrt[Log[x]]]` (and its `Erfi` dual). Both **spellings**
        of that integrand reach the engine: the already-reduced
        `Integrate[E^(-1/Log[x])/(x Log[x]^(3/2)),x]` carries the half-integer
        power openly, and the `RischTranscendental` scope gate — which refuses
        every algebraic function of `x`, rightly, since the recursive Risch
        algorithm is not a decision procedure over an algebraic extension —
        admits it as a narrow exception: when *every* algebraic site is a
        fractional power of a transcendental **kernel**, each is rewritten
        `g^(p/q) = g^n E^(r Log g)` (the inverse of the collapse above) and the
        answer is returned only behind a diff-back check, because that rewritten
        tower hides the algebraic relation `(E^(r Log g))^q = g^p`. A genuine
        radical of `x` (`Sqrt[x]`, `Sqrt[1+x^2]`, `Cos[Sqrt[x]]`) is still
        refused and left to the algebraic routes, and the non-elementary
        decision half never runs on the admitted path. `x`-rational
        elementary-part coefficients remain a later increment;
      - `c w^(p-1) w'/Log[w]` → `c ExpIntegralEi[p Log[w]]` (single-li fast path;
        `c LogIntegral[w]` at `p = 1`) — subsumes `K/Log[x] → K LogIntegral[x]`, a
        scaled/affine argument (`1/Log[2x] → LogIntegral[2x]/2`) and a monomial
        numerator (`x/Log[x] → ExpIntegralEi[2 Log[x]]`);
      - general single-log tower `gamma` over `C(x, Log[w])` (w a polynomial) →
        `v(x,Log[w]) + Sum_k d_k li(w^k)` (Cherry 1986, MULTI-li via the
        degree-1 Sigma-decomposition over the generator `w`, matched in the tower):
        `Integrate[x^2/Log[x+1],x] = ExpIntegralEi[3 Log[1+x]] - 2 ExpIntegralEi[2 Log[1+x]]
        + LogIntegral[1+x]`, `Integrate[x/Log[x]^2,x] = 2 ExpIntegralEi[2 Log[x]] -
        x^2/Log[x]`, `Integrate[x^3/Log[x^2-1],x] = LogIntegral[x^2-1]/2 +
        ExpIntegralEi[2 Log[x^2-1]]/2`. Includes the **transcendental-constant
        rescaling** (a constant root `rho` of the `Log`-denominator →
        `e^rho ExpIntegralEi[Log[w] - rho]`): `Integrate[1/(Log[x]+3),x] =
        ExpIntegralEi[3 + Log[x]]/E^3`, `Integrate[(Log[x]^2+3)/(Log[x]^2+3Log[x]+2),x] =
        x + 4 ExpIntegralEi[1 + Log[x]]/E - 7 ExpIntegralEi[2 + Log[x]]/E^2`.
        **Branch form (v0.6601, review 5b):** `li(w^k)` is written `LogIntegral` only
        when the argument of `Ei` is literally `Log[w]` (`k = 1`, no shift). The former
        `LogIntegral[w^k]` and `LogIntegral[E^-rho w]` needed `Log[w^k] = k Log[w]`,
        which fails off the positive axis: `2 LogIntegral[x^2] - x^2/Log[x]` does not
        differentiate to `x/Log[x]^2` at `x = -7/5`. The `ExpIntegralEi` form has the
        same derivative everywhere. A kernel argument `g = Exp[D]`
        (`E^x (1 + x)/(x + Log[x])`) gives `ExpIntegralEi[x + Log[x]]`, not
        `LogIntegral[x E^x]`. Multi-log towers
        (reducible `w` needing a product decomposition) decline. The tower
        Sigma-decomposition is **Laurent**: a negative-degree (Laurent-polynomial)
        numerator over `Log[w]` admits negative li powers `w^k`, emitted as
        `ExpIntegralEi[k Log[w]]` (`= LogIntegral[w^k]`, the Wolfram form, which
        also avoids `LogIntegral` of an argument `<1`), and higher `Log` poles
        carry an elementary Laurent part `Sum_i b_i(x) Log[w]^i` with `b_i`
        themselves Laurent in `x`: `Integrate[1/(x^4 Log[x]),x] =
        ExpIntegralEi[-3 Log[x]]`, `Integrate[1/(x^4 Log[x]^2),x] =
        -3 ExpIntegralEi[-3 Log[x]] - 1/(x^3 Log[x])`,
        `Integrate[(x-1)^2/(x^4 Log[x]^3),x]` (three `ExpIntegralEi` terms plus a
        Laurent elementary part);
      - `c g'(x)/Log[g]` → `c LogIntegral[g]` for a **mixed exp/log kernel** `g`
        that is not a polynomial in `x` (so `Log[g]` appears as a SUM, not a
        `Log[...]` node, and the polynomial-`w` engines above cannot see it). The
        kernel is discovered from the denominator: for `f = N/D` (`Together`), the
        only elementary `g` with `f ∝ g'/Log[g]` has `Log[g] = D`, i.e. `g =
        Exp[D]`; the certificate `Together[f D / g']` must be a nonzero constant,
        and a `PowerExpand` diff-back reconfirms the branch identity. Closes
        `Integrate[(E^x (1+x))/(x + Log[x]), x] = LogIntegral[x E^x]` (here
        `Log[x E^x] = x + Log[x]`). Gated to a `D` containing a logarithm — a
        `Log`-free `D` is either `Ei`-reducible (`LogIntegral[Exp[u]] =
        ExpIntegralEi[u]`, owned by the `Ei` recognizer) or spurious, so it
        declines fast without normalizing over an `Exp[...]` generator;
      - `K Log[1 + p x]/x` → `PolyLog[2, -p x]` (dilogarithm fast path); and the
        general `R(x) Log[w]` → `Log-Log + PolyLog[2]` form (Cherry degree-2
        Sigma-decomposition, matched in the log tower with dilog arguments the
        interpolants `(x-r_i)/(r_j-r_i)` between the rational roots of the linear
        factors): `Integrate[Log[x]/(1+x),x] = Log[x] Log[1+x] + PolyLog[2,-x]`,
        `Integrate[Log[x]/(1-x),x] = PolyLog[2,1-x]`, `Log[x]/(x^2-1)`,
        `Log[2x+1]/(x+1)`. **Transcendental-constant root spacing** (spacing `!= 1`)
        now closes too — a dilog whose derivative leaves a `Log` of a positive
        constant contributes a real `Log-Log` term:
        `Integrate[Log[2+x]/x,x] = Log[2] Log[x] - PolyLog[2,-x/2]`,
        `Log[2x+3]/(x-1)`. **Exact log kernels.** The match uses no branch
        identity: every distinct logarithm is its own kernel, keyed by
        `Factor[Together[z]]` with only a positive rational content split off
        (the helper `risch_logkernel.c`, shared with the exp-tower engine
        below), so the answer is an antiderivative over C. The PowerExpand
        normalisation this replaced (`Log[x^2] -> 2 Log[x]`) matched
        `Log[x^2]/(1+x)` to an answer wrong for `x < 0`, which the verifier then
        declined, leaving the integral unevaluated; when the classical ansatz
        has no analytic solution, a by-parts level (`Log[w] Log[x-r_k]`,
        `Log[w]`), then the products `Log[w_i] Log[w_j]`, then candidates
        needing a new kernel, are tried in turn:
        `Integrate[Log[x^2]/(1+x),x] = Log[x^2] Log[1+x] + 2 PolyLog[2,-x]`,
        `Integrate[Log[1/x]/(1+x),x] = Log[1/x] Log[1+x] - PolyLog[2,-x]`,
        `Integrate[Log[(1+x)/x]/(1+x),x] = -Log[1+x]^2/2 + Log[1+x] Log[(1+x)/x]
        - PolyLog[2,-x]`, `Log[x^3]/(1-x)`, `Log[x^2]/(x^2-1)`,
        `Log[-x]/(1+x) -> -PolyLog[2,1+x]`. The roots come from the numerator and
        denominator of each log argument. The answer is accepted only by
        `rt_answer_verified_analytic` (the cascade's verifier without its
        principal-branch PowerExpand pass). Products of logs still decline;
      - **exponential-tower dilogarithm** (Cherry, the exp-tower mirror of the
        `R(x) Log[w]` case above): an integrand that is a rational-in-`E^(c x)`
        combination of the weight-1 logs `{x} ∪ {Log[E^(cx)-ρ_k]}` → `PolyLog[2,
        exp]`. With `θ=E^(cx)` and `x=Log[θ]/c` the "root at 0" tower-log, the
        answer is matched natively in the tower (an ansatz of `PolyLog[2, Möbius(θ)]`,
        `x Log[θ-ρ_k]`, `Log-Log`, and `x^2` terms; coefficients from a linear solve
        over `{θ, x, kernels}`). Every distinct logarithm is its own kernel, keyed
        by its canonical argument `Factor[Together[z]]` with only a positive
        rational content split off: no branch identity (`Log[θ] = c x`, the
        PowerExpand split of a quotient) is used, so the answer is an
        antiderivative over C, not only on the real line. When the classical
        ansatz has no such solution, levels adding each dilogarithm's own log
        `Log[1-g]` (as `x Log[1-g]`, `Log[1-g]`), the integrand's logs by parts,
        and their products are tried in turn; the answer is accepted only by the
        analytic half of the cascade's verifier (`rt_answer_verified_analytic`).
        It fires on the user's integrand in the user's variable, including each
        summand of a user's sum that `Linearity` splits off
        (`Integrate[x E^x/(E^x-1) + 1/x, x] = x^2/2 + x Log[1-E^-x] + Log[x] -
        PolyLog[2,E^-x]`, formerly unevaluated: the engine was gated to the
        outermost Integrate frame), but not under a change of variable (a
        substitution integrates in a fresh variable). Covers both the rational-times-`x` forms and the
        outer-log forms:
        `Integrate[x/(E^x-1),x] = x Log[1-E^-x] - PolyLog[2, E^-x]`,
        `Integrate[x/(1+E^x),x]`,
        `Integrate[x E^x/(E^x-1),x] = x^2/2 + x Log[1-E^-x] - PolyLog[2,E^-x]`
        (formerly `-x^2/2 + x Log[E^x-1] - PolyLog[2,E^-x]`, whose derivative is
        off by `2 Pi I` for `|Im x| > Pi`; the complex-sampling verifier of v0.6840
        rejected it and the integral came back unevaluated), `Integrate[Log[1-E^x],x] =
        -PolyLog[2,E^x]`, `Integrate[Log[E^x+E^(2x)],x]`,
        `Integrate[x/(E^(2x)-1),x]` (rate `c=2`), `Integrate[Log[1+E^x],x] =
        -PolyLog[2,-E^x]`, `Integrate[Log[1+E^-x],x]`, and mixtures. Weight-`≥2`
        integrands (`x Log[1+E^x]`, `x^2/(E^x-1)` → `PolyLog[3]`), incommensurate
        exponentials, and algebraic roots decline cleanly. The engine is reached
        automatically from `Integrate` and directly via the debug surface
        `Integrate\`Cherry\`DilogExp[f, x]`;
      - **exponential-tower polylogarithm ladder** (the general-weight,
        algebraic-root generalisation of the exp-tower dilogarithm): an integrand
        `P(x)/Q(E^(c x))` — rational in `θ=E^(c x)`, polynomial in `x` — is
        partial-fractioned over the (rational OR algebraic) roots `ρ` of `Q`, and
        each simple pole `x^n/(θ-ρ)` is closed by the exact Cherry ladder
        `INT x^n/(θ-ρ) = Σ_{k=0}^{n} -(1/ρ)(n!/(n-k)!)/c^{k+1} x^{n-k}
        PolyLog[k+1, ρ/θ]` (from `d/dx PolyLog[k, ρ/θ] = -c PolyLog[k-1, ρ/θ]`,
        `PolyLog[1,z] = -Log[1-z]`), so an `x^n` numerator yields polylogarithms up
        to weight `n+1`: `Integrate[x^2/(E^x-1),x] = x^2 Log[1-E^-x] -
        2 x PolyLog[2,E^-x] - 2 PolyLog[3,E^-x]`,
        `Integrate[x^4/(E^(5x)-1),x] = ... - (24/3125) PolyLog[5, E^-5x]`
        (rate `c=5`), and the **algebraic-root** family
        `Integrate[x/(E^(2x)+E^x-1),x]`, `Integrate[x^2/(E^(2x)+E^x-1),x]` over
        `Q(Sqrt[5])`. Correct by construction (telescoping IBP), diff-back
        verified over C (`rt_answer_verified_analytic`); like the dilogarithm
        engine it also fires on a `Linearity` summand in the user's variable. Scope: single commensurable kernel,
        `Q` a proper fraction in `θ` with simple nonzero roots; improper fractions,
        `θ=0` (Laurent) poles, and repeated roots decline. Reached automatically
        from `Integrate` (ahead of the weight-2 dilog form) and directly via
        `Integrate\`Cherry\`PolyLogExp[f, x]`;
      - fractional (Rothstein–Trager) log-part: a proper rational function of
        `theta` with squarefree denominator `prod g_i` gives `sum_i c_i Log(g_i)`,
        the constant residues `c_i` solved from `num = sum_i c_i D(g_i)(d/g_i)`
        via `SolveAlways` over `theta` and `x` (`Integrate[1/(x(1+Log[x])),x] =
        Log[1+Log[x]]`, `Integrate[E^x/(1+E^x),x] = Log[1+E^x]`); the residues are
        verified constant (an `x`-dependent `SolveAlways` pseudo-solution is
        rejected so `1/Log[c x+d]` is never mis-closed with a polynomial-coefficient
        logarithm);
      - **pure resultant Lazard–Rioboo–Trager** log-part (when the `SolveAlways`
        path above declines): an irreducible-over-Q denominator factor in `theta`
        with **algebraic (non-rational) residues** is closed by the exact resultant
        `Res_t(a - z D(d), d)` (residues) + Rioboo `LogToReal` (real `Log + ArcTan`
        form), delegated to the internal `Integrate`TranscendentalLogPart` (reuses
        the rational-LRT machinery with the monomial derivation), closing
        `Integrate[1/(x(Log[x]^2+1)),x] = ArcTan[Log[x]]`,
        `Integrate[E^x/(E^(2x)+1),x] = ArcTan[E^x]`, mixed
        `Integrate[(1+Log[x])/(x(Log[x]^2+1)),x] = ArcTan[Log[x]] + Log[1+Log[x]^2]/2`
        and higher-degree denominators; diff-back verified, so non-elementary
        siblings (`1/(Log[x]^2+1)`, `1/(x^2(Log[x]^2+1))`) decline; this same
        resultant LRT is **lifted into the tower recursion** at a logarithmic top,
        so a nested-log proper part with algebraic residues closes too —
        `Integrate[1/(x Log[x] (Log[Log[x]]^2+1)),x] = ArcTan[Log[Log[x]]]` — with
        the residues gated free of *every* lower-field variable (`{x, Log[x], …}`),
        and `1/(Log[x](Log[Log[x]]^2+1))` (x-dependent residues) declining;
    Rational-argument exponents such as `E^(1/x)` are handled (`Integrate[-E^(1/x)/
    x^2, x] = E^(1/x)`) via the `q = h/Denominator[p]` RDE ansatz.  **Multiplicatively
    commensurate merged kernels** are reduced in the tower builder — a collected
    exponential whose exponent is an integer multiple of a class primitive
    (`E^(2 E^x) = (E^(E^x))^2`) becomes a power of the primitive's tower variable
    instead of a spurious extra extension — so towers with `E^(k u)` close and the
    exp-top algebraic-residue LRT is unblocked
    (`Integrate[E^x E^(E^x)/(1+E^(2 E^x)), x] = ArcTan[E^(E^x)]`,
    `Integrate[E^x E^(2 E^x)/(1+E^(E^x)), x] = E^(E^x) - Log[1+E^(E^x)]`).  The class
    primitive is **synthesized** (`p = w_0/lcm(ratio denominators)`) rather than
    required to be a member, so *non-integer* commensurate exponents close too:
    `Integrate[1/(E^(x/2)+E^(x/3)), x]` (primitive `E^(x/6)`) and the nested
    `Integrate[D[E^(E^x/2)/(1+E^(2 E^x/3)), x], x]` (primitive `E^(E^x/6)`); only a
    class whose members are not all rational multiples of one another declines.
    The **RDE-solver degree bounds** are
    Bronstein's exact `RdeBoundDegree` (leading-degree balance,
    `deg_v(q) = deg_v(p) − deg_v(f)` where the exponential dominates), with **no
    arbitrary cap**, so an exponential-Laurent coefficient of any degree closes
    (`Integrate[(6 Log[x]^5 + 2 Log[x]^7)/x E^(Log[x]^2), x] = Log[x]^6 E^(Log[x]^2)`,
    and deg-20 …).  The **flat-tower and proper-part Hermite ansätze are likewise
    cap-free**: exact top-kernel log/exp Laurent bounds and derived inner-exp windows,
    so all top degrees close (`Integrate[Log[Log[x]]^5/(x Log[x]), x] =
    Log[Log[x]]^6/6`, `Integrate[E^x E^(6 E^x)/(1+E^(E^x)), x]`).  The
    **leading-coefficient cancellation / resonance** sub-case of `RdeBoundDegree`
    completes the SPDE degree machinery — the bound is widened monotonically to
    `max(naive, m_res)` at the Bronstein resonance integer `m_res` (detected live for the
    exponential top), correct by the same certification-and-diff-back gate.  Only
    algebraic extensions (`Sqrt`, `RootSum`) remain unimplemented, so integrands needing
    them return unevaluated.
    - **Known deficiency (recorded 2026-11-16; follow-up phase in
      `src/internal/bronstein/BRONSTEIN_PLAN.md`, "Phase 2b").** It cannot certify a
      non-elementary polynomial in `ArcTan[u]` of degree ≥ 2. `ArcTan[u]^2`,
      `ArcTan[u]^3`, `u ArcTan[u]^3` and `u^5 ArcTan[u]^3` come back unevaluated, and
      `Risch`ElementaryIntegralQ` gives `::undec`. ParallelMixedTower certifies each in
      under 0.1 s. Elementary cases (`u ArcTan[u]^2`, `u^5 ArcTan[u]^2`) are answered.
      The same integrands in `TrigToExp` form (`Log[1 ± I u]` over Q(i)) are
      undecided too, and slow: 11.3 s for `u^5 ArcTan[u]^3`. The suspected cause is
      limited integration with a new logarithm (`Log[1 + u^2]`) in the primitive
      polynomial case, the one cancellation case Phase 2 left open; the review in
      `docs/notes/RISCH_TRANSCENDENTAL_REVIEW.md` will confirm it. The Bronstein method
      routes around it through ParallelMixedTower (v0.6588). Reproducer:
      `tasks/risch_arctan_nonelem/`.
  - `"CRCTable"` — `Integrate\`CRCTable[f, x]`.
  - `"GRTable"` (indefinite and definite, v0.6493) — the Gradshteyn & Ryzhik
    table alone (see [Integrate`GRTable](#integrategrtable)).  In both
    automatic cascades it is the LAST stage (definite: after the late Roach
    slot); not under `PrincipalValue`.  In the automatic cascade a
    `ConditionalExpression` from the table is a decline (its open condition
    is often a sibling formula's case split); pinned, it is returned.
  - `"MeijerConvolution"` (definite, (0, Infinity); v0.460; alone as `` Integrate`MeijerConvolution[f, {x, 0, Infinity}, Assumptions -> a] ``, v0.7402): `C x^alpha K1(x) K2(x)` with two kernels from `BesselJ`, `BesselY`, `BesselK`, `E^(-p x)`, `E^(-p x^2)`, `Cos`, `Sin` and `(a^2 + x^2)^-r` at arbitrary scales (`src/internal/MeijerConvolution.m`).
    - Each kernel is written as a Meijer G-function of x^2; exp, cos and sin of x get there through the duplication formula.
    - The x^alpha weight is absorbed into the first G, and the convolution theorem (Prudnikov-Brychkov-Marichev 2.24.1.1) gives a single MeijerG, which Mathilda's MeijerG evaluator reduces where it can (pFq, Bessel, Gamma).
    - A G-function of `b^2 x^2/4` is even in the scale `b`, so an odd kernel carries its phase: `BesselJ[nu, b x]` is `(b/Sqrt[b^2])^nu G`, `Sin[b x]` is `(b/Sqrt[b^2]) Sqrt[Pi] G`, valid for every `b != 0` (`J_{1/2}(-x) = I J_{1/2}(x)`, so the Laplace transform at `a = -1` is `0.45509 I`). `BesselY`, `BesselK` and `E^(-p x)` have no such continuation and carry the side condition `Re[b] > 0` (`Re[p] > 0`).
    - `BesselJ[nu, b x]^2` is one kernel, `Pi^(-1/2) G^{1,1}_{1,3}(b^2 x^2 | 1/2; nu, -nu, 0)`, and any other power of a kernel is that many kernels (`BesselK[0, x]^2`), so `Integrate[BesselK[0, x]^2, {x, 0, Infinity}]` (`Pi^2/4`), `x^3 BesselK[0, x]^2` (`1/3`) and `BesselJ[0, x]^2 E^-x` close.
    - Convergence is the shared certificate [Integrate`ConvergenceCertificate](#integrateconvergencecertificate), run on the whole integrand under the kernels' side conditions; a complex scale makes a Bessel or trig kernel grow like `E^(|Im b| x)` and appears in the condition (`Im[a] < Re[p] && ...`). An unproved condition is returned as a `ConditionalExpression`; a refuted one declines. No numeric quadrature is used.
    - The two arms of a Weber-Schafheitlin `Piecewise` are each reduced (FunctionExpand, Refine) under their own side `q < 1` / `q > 1`: `Integrate[BesselJ[0, a x] Sin[b x]/x, {x, 0, Infinity}, Assumptions -> a > 0 && b > 0]` is `Piecewise[{{ArcSin[b/a], b^2/a^2 < 1}, {Pi/2, b^2/a^2 > 1}}, Pi/2]`.
    - Example: `Integrate[BesselJ[nu, a x] E^(-p x), {x, 0, Infinity}, Assumptions -> a > 0 && p > 0 && nu > 0]` closes.
  - Kummer's Fourier series (definite, `{x, 0, 1}`, Automatic only): `LogGamma[x]`
    (or `Log[Gamma[x]]`, or the reflected `LogGamma[1 - x]`) times a trigonometric
    polynomial of period 1 (`Sin`/`Cos` of integer multiples of `2 Pi x`, their
    powers and products, constants), plus terms free of LogGamma, which go back
    to Integrate (`src/internal/KummerLogGamma.m`).  The moments of
    `LogGamma[x] = Log[2 Pi]/2 + Sum_n (Cos[2 Pi n x]/(2 n) + (EulerGamma + Log[2 Pi n]) Sin[2 Pi n x]/(Pi n))`
    give the value exactly: `Integrate[LogGamma[x] Sin[2 Pi x], {x, 0, 1}]` is
    `EulerGamma/(2 Pi) + Log[2 Pi]/(2 Pi)`, the `Cos[2 Pi k x]` moment `1/(4 k)`,
    and `Integrate[LogGamma[x], {x, 0, 1}]` Raabe's `Log[2 Pi]/2`.  Any other
    `x` dependence of the weight (a non-integer frequency, a polynomial) is a decline.
  - `"Roach"` (definite, any real interval, v0.6206; indefinite, v0.6223; alone as `` Integrate`Roach[f, x] `` / `` Integrate`Roach[f, {x, a, b}, Assumptions -> a] ``, v0.7402): Kelly Roach's Meijer G
    algorithm (*Meijer G Function Representations*, ISSAC '97 §5; *Solving
    Integrals with the Quantum Computer Algebra System*, 2008). Code in
    `src/internal/RoachIntegrate.m`.
    - **Interval.** The interval is mapped onto (0, ∞): `x → x + a`; the
      half-line `(−∞, b)` by `x → −x`; the whole line split at 0; and a finite
      `[a, b]` by `x → a + (b − a) y` with the indicator `θ(1 − y)`.
    - **Factors.** After linearity, each term `C x^s F1 F2` must have every
      factor a G function of `c x^q`, with q rational, or any q for a single G.
      The lookup table is PBM vol. 3 §8.4 and covers:
      - Exp, Sin/Cos/Sinh/Cosh, `(b + t)^-a`, `(1 − t)^(a−1) θ(1 − t)`,
        `Log[t]^n θ(1 − t)`, `Log[1 + t]`;
      - ArcTan, ArcCot, Ei, E_a, Si, Ci, Erf, Erfc, Γ(a, t), FresnelS/C;
      - Erfi, SinhIntegral and Struve L, as rotations of Erf, Si and Struve H:
        `Erfi(t) = −i Erf(i t)`, `Shi(t) = −i Si(i t)`,
        `L_a(t) = −i e^(−i a π/2) H_a(i t)`, each the entry's G at `−t²`;
      - J, Y, I, K, Struve H, J², EllipticK/E.

      A base `k0 + k1 x^q` is normalised to `k0 (1 + (k1/k0) x^q)` when
      `k0 > 0` under the assumptions.
    - **Branch of a G form** (2026-12-30). An entry is derived for `t > 0`,
      and one written at `t^k` (Sin, Erf, J_a at `t²/4`; Fresnel at `t⁴`) is
      `F` at the principal k-th root of `t^k`, not at `t = c0 x^q`. So the
      G form of `Sin[b x]` was `Sin[Abs[b] x]`, and
      `∫₀^∞ e^(−ax) Sin[bx] dx` came back `Abs[b]/(a² + b²)`.
      - When `F(t) = t^r E(t^k)` with `E` single-valued, the entry holds for
        every `c0` with the constant factor `c0^r/w0^r`, where `w0` is that
        root at `x = 1`: `b/Sqrt[b^2]` for an odd function, which gives
        `b/(a² + b²)`, and `Sin[a x]/x` → `(a π)/(2 Sqrt[a²])` under
        `GenerateConditions -> False`. This covers the odd entries (Sin, Sinh,
        ArcTan, ArcCot, Erf, Erfi, Si, Shi), J_a, I_a, Struve H, J², J_μ J_ν
        and Fresnel S/C.
      - An entry with no such form (Erfc, Ci, Y_a, K_a, Struve L, K²) holds only
        for `|Arg[c0]| < π/k`, which becomes a condition.
      - A non-integer power `(b + t)^(−a) = b^(−a) (1 + t/b)^(−a)` needs
        `b > 0` or `t > 0`.
      - Only the definite (Mellin) route applies these. The antiderivative
        route has its own branch handling (`Roach\`kernelRoot`).
    - **Theorems.** One G uses its Mellin transform. Two G use the
      convolution `∫₀^∞ G1(σx) G2(ωx) dx = σ⁻¹ G(ω/σ)` (Luke 5.6.2), with the
      arguments' powers brought to a common one by the Gauss multiplication
      formula. That formula, `G(z) = C' G'(zⁿ)`, holds only for
      `|Arg[z]| < π/n` (2026-12-30). The edge is excluded too, because there
      `zⁿ` sits on the cut of `G'`. The sector is a condition on the
      inflated factor's coefficient. Without it, `1/((x² + 1)(x − a))` at
      `Im[a] ≠ 0` was a wrong G of `a²` (0 at `a = 1 + I/2`, where the
      answer is `−π/(I + a)`); it now declines.
    - **Validity.** The validity conditions are PBM 2.24.1 in full: the
      35 cases with c1–c15, plus Luke's exponential-decay cases (the same set
      as functions.wolfram.com 07.34.21.0011). Each relational atom is decided
      under the assumptions: True drops it, False makes the term decline, and
      anything else is kept and returned as a `ConditionalExpression`.
    - **Growing exponential.** A factor `E^(w x^q)` with `w > 0` has its G at
      arg π, outside every PBM sector, but the product can still converge
      against a factor `G^{q1,0}_{p1,q1}(σ x^β)` that decays like
      `E^(−D x^k)`, with `k = β/(q1 − p1)` and `D = (q1 − p1) σ^(1/(q1 − p1))`.
      The term is taken when `k > q`, or when `k = q` and `w < D`. Its value
      is the convolution formula at arg π, which is the analytic continuation
      of the decaying case `w → −w` through the upper half plane. The PBM
      conditions are checked on that decaying case. The exponential must not
      need inflation. Example (Roach 2008 #24):
      `∫₀^∞ Ei(−x²) e^(a²x²) dx = −√π ArcSin[a]/a` for `0 < a < 1`, and the
      integral declines for `a > 1`.
    - **Unit argument.** A convolution that lands on `G^{m,n}_{p,p}(1)` in
      the log case is reduced by the residue sum of its trigonometric
      Mellin–Barnes integrand (see `MeijerG`, special-functions). Example
      (Roach 2008 #18):
      `∫₀^∞ ArcCot[x]/(1 + x) dx = Catalan + π Log[2]/4`. The same holds
      through the default `Integrate`.
    - **Fallbacks.**
      - `t = E^−x` for exponential integrands, which turns `x^k` into a
        `Log[t]^k θ(1 − t)` G function;
      - `t = Tan[x]` for trigonometric ones on `[0, b]` with `b ≤ π/2`, where
        every base is positive; the exponents `PowerExpand` leaves are then
        expanded, so a factor such as `(1 + t^2)^(−1 − a + (2 + 2a)/2)` is 1
        rather than a spurious second G (Roach 2008 #9 was rejected by the
        numeric check before);
      - integration by parts for an inverse-trigonometric factor;
      - a factor `Log[x]^k` taken as `d^k/ds^k` of `x^s`, so the term loses
        one G (v0.6207);
      - on (0, 1), `t^a (−Log t)^k/(1 ∓ t^m)` as `k! m^(−k−1) ζ(k+1, (a+1)/m)`,
        or the alternating sum (v0.6207).
    - **The G result** goes through `FunctionExpand`: the Slater expansion,
      then Roach's Formula algorithm.
    - **Numeric check.** Every answer is checked at a point of the
      assumptions and of its own condition: generic rationals, then complex
      values, then a FindInstance point. Since 2026-12-30 it is also checked
      at a second point, with one parameter's sign flipped or off the real
      line. A single point gave every parameter one sign, so an answer
      wrong for `b < 0` passed.
      - It passes at a point if it agrees with either the default
        `NIntegrate` or a split-interval one, each capped at 5 s. If neither
        gives a number, the check is inconclusive and does not reject.
      - An answer with no point of its assumptions declines. Before
        2026-12-30 such an answer was served unchecked, and `Im[a] > 0` has
        no real point.
      - `tools/roach_validate.m` (run by `./Mathilda -file`) samples the stage
        more widely. It runs 666 parametric integrals: the kernels of the
        G table times five weights, under five assumption sets, plus
        rational and Bessel cases. Each answer is checked at up to six random
        admissible real and complex points against `NIntegrate`. Before the
        fix it found 99 WRONG and 313 OK. After it, it finds 0 WRONG and
        400 OK; 260 decline.
      - The self-check draws its point for every symbol the assumptions name,
        including one the integral lacks. With mixed signs and quadrants it
        finds a point for `a > 0 && b < 0` or `0 < s < 1 && Im[b] > 0`. Such
        an answer used to have no point, and was served unchecked.
      - Agreement to 1e-5 with a machine quadrature passes. Oscillatory
        integrands such as `StruveH[0, b x]/(1 + x^2)` reach no better, and a
        wrong branch differs at O(1).
      - The second point catches `Simplify[Sqrt[b^2], Im[b] > 0]`, which
        returns `b`, wrong for `Re[b] < 0`. That bug lives in Simplify, not
        here: the stage declines the affected answers.
    - **Roach 2008, pp. 3–4:**
      - `∫₀^∞ e^(−αx) J₀(βx)² dx = 2 K(−4β²/α²)/(πα)`, which equals Roach's
        `2K(4β²/(α² + 4β²))/(π√(α² + 4β²))`;
      - `∫₀^∞ (Si(ax) − π/2) e^(−bx) dx = (ArcTan[a/b] − π/2)/b`;
      - `∫₀^∞ x e^(−nx)/(e^x + 1) dx = (ζ(2, (1+n)/2) − ζ(2, 1 + n/2))/4`.

      The elliptic integrals of the paper come from the `Integrate\`Elliptic`
      stage.
    - In the automatic cascade (v0.6209; moved last in v0.6213) the elliptic
      stage and then this one are the final fallback. They run after
      Newton-Leibniz, every table stage and DiffUnderInt, and this one has a
      10-second budget. They therefore only see integrals the other stages
      all declined. Under `PrincipalValue -> True` only this one runs, by
      the PV theorem below.
      In the cascade, a Roach answer conditioned on more than the assumptions
      is a decline (v0.6215). The PBM 2.24.1 conditions are only sufficient,
      so such a condition can exclude part of the assumed region; the pinned
      method still returns the `ConditionalExpression`.
    - Every answer is checked numerically (v0.6215) at a generic point of
      the assumptions: never an integer or half-integer, except that
      integer-assumed variables get generic integers. An answer that is not
      numeric at that point is rejected.
    - Through the default `Integrate`, Roach 2008 goes from 7 to 25 of 30
      integrals, to 27 with #18 and #24, and to 28 with #20.
    - **Cauchy principal value** (`PrincipalValue -> True`). For
      `0 < Re w < 1`, `PV ∫₀^∞ x^(w−1)/(1 − x) dx = π cot(πw)
      = π Γ(w) Γ(1 − w)/(Γ(1/2 + w) Γ(1/2 − w))`, the Mellin transform of
      `π G^{1,1}_{2,2}(x | 0, 1/2; 0, 1/2)`. Under PV the kernel `1/(1 − x)`
      is that G function (Roach, ISSAC '97 §5), and by Mellin–Parseval the
      one- and two-G theorems apply with it in place of an ordinary G. A
      factor `1/(1 + c x^q)` with `c < 0` under the assumptions is the kernel
      at `|c| x^q`, a pole at `x₀ = |c|^(−1/q)`; PV is invariant under that
      smooth monotone change of variable. The theorem holds when
      `∫₀^∞ f(x)/(1 + |c| x^q) dx` converges (the PBM 2.24.1 conditions with
      the ordinary `G^{1,1}_{1,1}` kernel, which gives a common Mellin strip)
      and the other G is analytic at `x₀` (a `p = q` G must not have its
      singular point `(−1)^(p−m−n)` there). A double pole has no Cauchy PV
      and declines. Integration by parts is not used under PV.
      - The two-G result lands on the argument `z = 1` of a `p = q` G, often a
        log case with no Slater sum. It is then summed as the Mellin–Barnes
        residues at the left poles (the right ones for `|z| > 1`): every
        `Γ(c + w)` is reflected at `w = −β₀ − K + ε`, the K-free trigonometric
        factor carries the pole, the Gamma part's ε-derivatives give PolyGamma
        in K, and `Sum` closes the series.
      - Every PV answer is checked against a symmetric-excision quadrature at a
        generic point of the assumptions: `∫₀^d (f(p + u) + f(p − u)) du`
        about each real pole p (the roots of the polynomial bases of the
        negative powers in f), the rest of the interval ordinary. An unknown
        pole set or a non-numeric quadrature rejects.
      - Examples: Roach 2008 #20,
        `Integrate[ArcTan[x]/(1 − x^2), {x, 0, ∞}, PrincipalValue -> True]`
        is `−Catalan`; `x^(s−1)/(1 − x)` gives `π Cot[π s]` (`0 < s < 1`),
        `x^(s−1)/(a − x)` gives `a^(s−1) π Cot[π s]`, and `Log[x]/(1 − x^2)`
        gives `−π²/4`.
      - The pinned `Method -> "Roach"` runs it under PV. In the automatic
        cascade it is the last PV stage, after residue, the Mellin PV and
        Newton-Leibniz, with the 10-second budget. Newton-Leibniz's
        `Integrate::idiv` is held until it has run and is printed only if
        nothing answered.
    - **Adamchik–Marichev (ISSAC '90) completion (v0.6223).** The paper's
      algorithm is: write each factor as a G function, check convergence,
      apply the two-G theorem (21), reduce the G. The definite part was
      already in place; this adds the rest.
      - **Formula (26): variable upper limit and antiderivatives.**
        `∫₀^y t^(α−1) G^{m,n}_{p,q}(wt | a; b) dt = y^α G^{m,n+1}_{p+1,q+1}(wy | 1−α, a; b₁..b_m, −α, b_{m+1}..b_q)`.
        For `x^s G(c x^q)`, `α = (s+1)/q`. An integer `q > 1` with
        `c = w^q` uses the four-argument `MeijerG[.., w y, 1/q]`, so the
        result expands in powers of `w y`.
        - A finite interval with a symbolic endpoint is `F(b) − F(a)`. It is
          valid when `Re(α + b_j) > 0` (j ≤ m) and either `p < q`, or `p = q`
          with `δ > 0` and `|arg w| < δπ`. Since the table's G forms hold on
          x > 0, it also needs `0 ≤ a ≤ b`.
          - Example: `Integrate[x^2 Erf[x], {x, 0, z}, Method -> "Roach"]` is
            `ConditionalExpression[z^4 2F2(2, 1/2; 3, 3/2; −z²)/(2√π), z ≥ 0]`.
          - This is the paper's eq. (27), `∫₀^z x^(−1/2) sin x dx`.
        - `Integrate[f, x, Method -> "Roach"]` (new) gives an antiderivative
          term by term. Each term is a power of x times at most one G factor
          (two factors of one argument are fused, e.g. `J_a J_b`); a pure
          power gives the power rule or `Log`. Convergence at 0 is not
          needed, because both sides of (26) are analytic in α. It declines
          when α + b_j is a nonpositive integer (a Gamma pole), when a
          MeijerG is left after FunctionExpand, or when differentiating the
          answer does not give back the integrand. That check is
          PossibleZeroQ, or the residual at two generic points with x > 0
          and one with x < 0; the x < 0 point rejects an x > 0-only form
          such as `Sqrt[x^2]`. Since v0.6588 the residual is also taken at
          every parameter candidate the assumptions allow (positive, negative,
          in (0, 1) and in (−1, 0)), with x at its generic value and three
          times it. A clear nonzero residual there rejects; a point where
          the answer has no value is inconclusive. The table's
          `(b + t)^−a = b^−a (1 + t/b)^−a` holds only for b ∉ (−∞, 0], and
          the antiderivative drops the condition the definite form keeps:
          `x^2 Sqrt[-1 + a + 2 x^4]` came out as an elliptic answer that is
          −f for a < 1 once `2 x^4 > 1 − a`. Indefinite `Integrate` does not
          yet pass its `Assumptions` to this stage, so such an answer is
          rejected even under `Assumptions -> a > 1`.
        - The answer must hold on the whole cut plane of the integrand, not
          only on x > 0, where the table is derived. An entry `F(t) = C G(c0 t^k)`
          is even in t (k = 2) or worse, while F need not be: `Erf(t) =
          G(t²)/√π` only for `Re t > 0`, and `BesselJ[1/3, 2 x^2]` is
          `(x²)^(1/3) E(x⁴)`, not the `(x⁴)^(1/6) E(x⁴)` of `G(x⁴)`. So the G of
          (26) is the four-argument `MeijerG[.., u, 1/k]` with `u = c0^(1/k) t`
          (`Roach\`kernelRoot`), whose residue series are powers of the
          kernel's own argument (k = 1 keeps the three-argument G of `c0 t`).
          `Sqrt[x] BesselJ[1/3, 2 x^2]` gave `x^(13/6) 2F2(.., −x⁴)` (wrong for
          `Re x < 0`), `Sin[x]/Sqrt[x]` an Erfi form wrong off `x > 0`, and
          `Sqrt[x] Gamma[1/3, x^2]` an `x^(13/6)` answer; all three now hold
          everywhere.
        - The result is finished under `x > 0`, then without it, then left as
          the unexpanded pFq, and the first that passes the check is returned:
          `Refine` under `x > 0` may write `Sqrt[x^2]` as `x`. The check
          rejects on a `False` from PossibleZeroQ (it used to fall back to the
          numeric residual, which skips `x < 0` when the integrand is complex
          there), and also takes the residual at `x = r e^(±iπ/3), r e^(±2iπ/3)`:
          PossibleZeroQ samples a lone symbol on the real line, and the
          off-axis points are where a wrong branch shows.
        - Under a Formula-algorithm integration probe
          (`g_integrate_no_hypergeometric`) a pFq answer declines before
          FunctionExpand: expanding it is the probe's own question
          (`Erfi[Sqrt[t]]/t` integrates to the 2F2 whose FunctionExpand asked).

            `x^(1+a+v) 1F2(...)/(2^(1+v) ((1+a+v)/2) Γ(1+v))`.
            `ArcTan[x]/x` gives `I/2 (PolyLog[2, −I x] − PolyLog[2, I x])`.
          - It is the last stage of the indefinite cascade, after
            ParallelMixedSpecial, with a 5-second budget.
      - **Table (eq. 17, PBM 8.4.23):**
        - `HypergeometricPFQ` / `0F1` / `1F1` / `2F1` use
          `pFq(a; b; t) = ΠΓ(b)/ΠΓ(a) G^{1,p}_{p,q+1}(−t | 1−a; 0, 1−b)`,
          for p ≤ q+1 and no nonpositive-integer parameter.
        - `HypergeometricU`:
          `U(a, b, t) = G^{2,1}_{1,2}(t | 1−a; 0, 1−b)/(Γ(a)Γ(a−b+1))`.
        - A `MeijerG` integrand is its own form.
        - Products of one argument, derived from their Mellin transforms:
          `J_μ J_ν = π^(−1/2) G^{1,2}_{2,4}(t² | 1/2, 0; (μ+ν)/2, (μ−ν)/2, −(μ+ν)/2, (ν−μ)/2)`
          and `K_μ K_ν = (√π/2) G^{4,0}_{2,4}(t² | 0, 1/2; ±μ/2 ± ν/2)`.
        - Every new entry was checked to 20 digits.
        - When a term has more than two factors, two of one argument are
          fused into one G (`E^−x J₀(x) J₁(x)`). The square of a factor with
          no single-G square entry is two G functions, so
          `Integrate[BesselK[0, x]^2, {x, 0, ∞}] = π²/4`.
        - Nested powers `(x^a)^b` are read as `x^(ab)`, so a MeijerG of
          `x^(3/2)`, which evaluates to a function of `(x^(3/2))^(1/3)`, is
          recognised.
      - **Early automatic slot.** Before Newton–Leibniz, Roach runs (10 s
        budget) on integrands it fully covers that contain a higher
        transcendental function (Bessel, Struve, Erf, Ei, Si/Ci, Fresnel,
        incomplete Gamma, elliptic K/E, pFq, U, MeijerG).
        - The screen `Roach\`coveredQ` is syntactic and cheap: at most two
          G factors per term.
        - The reason: Newton–Leibniz and DiffUnderInt run a nested cascade
          for every antiderivative attempt or parameter derivative, and they
          ground for more than 60 s on the paper's §5 demo
          `∫₀¹ x^(p−1)(1−x²)^(b−1) J_v(cx) dx`. That demo now takes 0.9 s
          and gives the paper's `c^v Γ(b) Γ((p+v)/2) 1F2((p+v)/2; (2b+p+v)/2, 1+v; −c²/4)/(2^(1+v) Γ(1+v) Γ((2b+p+v)/2))`;
          with `p = v + 2` it gives `2^(b−1) Γ(b) J_(b+v)(c)/c^b`.
        - Elementary integrands are never screened in, so they keep the
          Newton–Leibniz form.
      - The Roach corpus went from 44 to 54 CORRECT (0 WRONG).
      - Not implemented: the integral transforms the paper derives from the
        same machinery (Laplace, Fourier, Hankel, Mellin, Stieltjes,
        Hilbert), fractional integrals, and three-G integrals.
  - `"PolyLogLadder"` — the polylogarithm-ladder stage (`src/internal/PolyLogLadder.m`, v0.458; alone as `` Integrate`PolyLogLadder[f, x] ``, v0.7402). It covers two classes, both exact constructions accepted only after a differentiation check:
    - `R(x) Log[a x + b]^k`, where R is rational with poles anywhere (algebraic or complex roots of any multiplicity, denominator factors of degree <= 4), k is any power, there is one linear log kernel per term, and parameters may be symbolic. The partial fractions are taken in the kernel variable W = a x + b, so there is no splitting of a logarithm and no branch bookkeeping. The ladder is `INT Log[W]^k/(W - c) = Log[W]^k Log[1 - W/c] + k Sum (-1)^t (k-1)!/(k-1-t)! Log[W]^(k-1-t) PolyLog[t+2, W/c]`.
    - Beyond linear kernels: (a) `Log[P]` for a real polynomial P without real roots is split over its conjugate roots, `Log[P(x)] = Log[P(p)] + Sum Log[(x - r)/(p - r)]` (exact for real x), with the point p taken per partial-fraction term of R (the term's rational pole, else 0) so every kernel is 1 at the pole and no divergent logs need to cancel at an endpoint; (b) a Moebius kernel `Log[(al x + be)/(ga x + de)]` is integrated in u = the Moebius, and a real kernel (linear or Moebius, real coefficients) in u or 1/u (with `-Log`), whichever has |u| <= 1 at x = 37/100, so the ladder's PolyLog stays off its cut on [0, 1] (`Integrate[Log[1 + x] Log[2 + x]/(1 + x), {x, 0, 1}]` comes out real, in `PolyLog[n, 1/3]` and `PolyLog[n, 2/3]`); (c) a product of two linear kernels is polarised, `L_i L_j = (L_i^2 + L_j^2 - (L_i - L_j)^2)/2`, the last square a Moebius kernel u = w_i/w_j with `Log[u]` replaced by `L_i - L_j` (exact: the ladder uses only d/du Log[u] = 1/u). Examples: `Integrate[Log[1 + x^2]/(1 + x^2), {x, 0, 1}]` = `Pi Log[2]/2 - Catalan`, `Integrate[Log[1 - x] Log[1 + x]/x, {x, 0, 1}]` = `-5 Zeta[3]/8`, `Integrate[Log[1 + x + x^2]/x, {x, 0, 1}]` = `Pi^2/9`, `Integrate[Log[1 + x^2]^2/x, {x, 0, 1}]` = `Zeta[3]/8`, `Integrate[Log[(1 + x)/(1 - x)]/x, {x, 0, 1}]` = `Pi^2/4`. The endpoint values close in the definite-integral final pass (FunctionExpand's anharmonic Li_2 rule, conjugate Li_3 pairs, `Log[1 + I]` -> `Log[2]/2 + I Pi/4`).
    - A polynomial in x times a rational function of trig/hyperbolic functions of linear arguments with one base frequency. TrigToExp writes it in the single kernel T = E^(base x), partial fractions are taken in T, and the exponential ladder `INT x^n/(T - rho) = Sum -(1/rho) n!/(n-k)!/base^(k+1) x^(n-k) PolyLog[k+1, rho/T]` applies; repeated roots use rho-derivatives of it. Since v0.6650 the kernels may also be exponentials (at the user's integrand only, not inside another stage's reduction) `E^(a x + b)` with no trig head (`x E^(2 x)/(1 + E^x)`), and the arguments may be affine: when every argument is a multiple of one `x + s` (`Tanh[1 + x]`), the integral is taken in `y = x + s`; otherwise a constant term becomes a factor `E^b` of a power of T.
    - `P(x) Log[G]`, where P is a polynomial and G a rational function of trig/hyperbolic functions of linear arguments (v0.459). With T = E^(base x) and G = K T^e Prod (T - rho)^m, Log[G] = D + e base x + Sum m Log[1 - T/rho]. Here D = Log[K Prod (-rho)^m] + 2 Pi I n is an exact piecewise constant whose integer n is read at a sample point. Each `x^n Log[1 - T/rho]` is the exponential ladder. Examples: `Integrate[Log[Sin[x]], x] = (Log[1/2] + I Pi/2) x - I x^2/2 + I PolyLog[2, E^(I x)] + I PolyLog[2, -E^(I x)]`, and `Integrate[x Log[Sin[x]], {x, 0, Pi}] = -Pi^2 Log[2]/2`. Newton-Leibniz always cross-checks continuity for an antiderivative with PolyLog/Log of an exponential, because a branch jump of D inside the interval is caught there.
    - `R0(x) + Sum R_i(x) PolyLog[n_i, a_i(x)]`, R rational, `n_i` an integer >= 2, each `a_i` either Moebius `(al x + be)/(ga x + de)` or a monomial `c x^k` (`|k| >= 2`). Integration by parts lowers the order one step at a time (d/dt Li_n(w) = Li_(n-1)(w) w'/w) down to `Li_1(w) = -Log[1 - w]`, which the log ladder above finishes. A Moebius argument is substituted first (u = a(x); x(u) is Moebius, so the integrand stays rational in u and w'/w = 1/u). With partial fractions `Q = r/t + s/(t - 1) + Q~` and `P = INT Q~`, `INT Q Li_n(w) = (r/k) Li_(n+1)(w) + P Li_n(w) - k INT (P/t) Li_(n-1)(w) + s U_n`, which needs every other pole of Q to have zero residue (always so for a polynomial R and a Moebius argument). The unit pole closes for n <= 3 (`U_3 = Log[1 - t] Li_3(t) + Li_2(t)^2/2`); `INT Li_n(t)/(t - c)` for other c is not a classical polylogarithm and declines. The antiderivative is written with Log rather than ArcTanh, its kernels collected with factored coefficients, so the singular pieces at an endpoint cancel term by term. Examples: `Integrate[x^2 PolyLog[3, 1/(x + 1)], {x, 0, 1}]` = `1/4 Zeta[3] - 1/18 Pi^2 Log[2] + 1/9 Log[2]^3 - 4/9 Log[2]^2 + 35/27 Log[2] - 1/36 Pi^2 - 17/108` (ISSAC '97 problem 8, 0.03-0.2 s, also in its two substituted forms), `Integrate[x PolyLog[3, x], {x, 0, 1}]` = `3/16 - Pi^2/24 + Zeta[3]/2`, `Integrate[x^3 PolyLog[3, -x^2], x]`.
    - Examples: `Integrate[Log[x]/(1 + x^2), x]` and `Integrate[x^2 Csc[x], x]` close. `Integrate[Log[x]/(1 + x^2), {x, 0, 1}]` is `-Catalan` and `Integrate[x Csc[x], {x, 0, Pi/2}]` is `2 Catalan`.
    - In the automatic cascade it runs after `CRCTable`, before `LogByParts`.
  - `"Holonomic"` (indefinite; v0.461; alone as `` Integrate`Holonomic[f, x] ``, v0.7402): integrands built from Bessel `J`/`Y`/`I`/`K`, Airy and `Sin`/`Cos` kernels of linear argument (`src/internal/Holonomic.m`). There are two routes, both exact:
    - **Module ansatz.** Each kernel family spans a 2-dimensional space that d/dx maps into itself with Laurent-polynomial coefficients, using the basis {Z_nu, Z_(nu+1)}. Orders nu0 + k are rewritten by the three-term recurrence. So `x^alpha L(x)` times a monomial in the kernels lives in a finite-dimensional differential module. The stage seeks `F = x^alpha Sum c_(M,k) x^k M` and solves one linear system for the c's. The window at 0 comes from the exact indicial exponents; at Infinity it is a heuristic (deg f + 1, or D - alpha for an integer alpha, plus the module dimension): Infinity is an irregular singular point, where the indicial exponents bound each exponential sector but not how deeply a polynomial combination of kernel monomials can cancel, and that depth needs Barkatou's super-reduction, which is not implemented. The window limits what is found, never correctness: every answer is re-checked symbolically. The answer is then moved, one order at a time by the three-term recurrence, to the order window where it is smallest, so `Integrate[BesselJ[1, x], x]` is `-BesselJ[0, x]` (not `-(2 BesselJ[1, x])/x + BesselJ[2, x]` in the {J_1, J_2} basis of the integrand), `Integrate[BesselK[1, x], x]` is `-BesselK[0, x]` and `Integrate[x^2 BesselJ[1, x], x]` is `x^2 BesselJ[2, x]`. Examples: `Integrate[BesselJ[1, x]^4/x, x]` and `Integrate[x^2 BesselJ[1/3, x]^3, x]` close (Mathematica leaves both open), as do `Integrate[BesselJ[nu, x]^2/x^4, x]`, `Integrate[x^(1 + mu + nu) BesselJ[mu, x] BesselY[nu, x], x]`, `Integrate[BesselJ[nu, x] Sin[x]/x^(3/2), x]` and `Integrate[x AiryAi[x]^2, x]`.
    - **Wronskian route.** For two solutions y1, y2 with Wronskian W, `INT W g(y1, y2) dx = INT g(1, t) dt` with t = y2/y1, for any g homogeneous of degree -2. The pairs are AiryAi/AiryBi (W = b/Pi), BesselJ/BesselY (2/(Pi x)) and BesselI/BesselK (-1/x). Examples: `Integrate[1/AiryAi[x]^2, x] = Pi AiryBi[x]/AiryAi[x]`, `Integrate[1/(x BesselJ[nu, x]^2), x] = Pi BesselY[nu, x]/(2 BesselJ[nu, x])`, and `Integrate[AiryAi[x]^(-2 - n) AiryBi[x]^n, x]`.
    - Out of reach: `x BesselJ[1, x]`, which needs Struve H, and kernels with poles away from 0. Both decline.
    - In the automatic cascade it runs after `PolyLogLadder`, gated on a Bessel or Airy head.
  - `"BesselHypergeometric"` (indefinite; v0.544; alone as `` Integrate`BesselHypergeometric[f, x] ``, v0.7402): `c x^m Z1(b x^p) [Z2(b x^p)]` with `Z` in `BesselJ`/`BesselY`/`BesselI`/`BesselK`, any orders (numeric or symbolic), `m`, `b`, `p` free of x (`src/internal/BesselHyper.m`). It covers the integrals with no antiderivative in Bessel functions, which `Holonomic` (run first) cannot close. Every identity is derived, not tabled, and was checked numerically before it was coded:
    - **Series route.** One factor is `(w/2)^nu/Gamma(nu+1) 0F1(; nu+1; -w^2/4)`. For two factors, the Cauchy product's inner sum is `(mu+nu+k+1)_k` by Chu-Vandermonde, so `J_mu J_nu = (w/2)^(mu+nu)/(Gamma(mu+1) Gamma(nu+1)) 2F3((mu+nu+1)/2, (mu+nu+2)/2; mu+1, nu+1, mu+nu+1; -w^2)`. `I` is the same with `+w^2`. Term-by-term integration adds the parameter pair `alpha; alpha+1` with `alpha = (m+1+p lam)/(2p)`. If `alpha` is a non-positive integer, the zero-exponent term becomes a `Log[x]` and the tail is re-indexed into a shifted pFq. `Y`/`K` of non-integer order go through `Y = (J Cos - J_-nu)/Sin` and `K = Pi (I_-nu - I_nu)/(2 Sin)`.
    - **MeijerG route.** Integer or symbolic orders of `Y`/`K`, where the series route divides by `Sin[nu Pi]`, use Mellin-Barnes forms: single `Y`/`K`; `K_mu K_nu`; `I_mu K_nu`; `J_nu Y_nu`; `J_mu Y_nu` (one G minus a `J_mu J_nu` term); and `J_nu^2 + Y_nu^2 = 2 Cos[nu Pi]/Pi^(5/2) G^{3,1}_{1,3}`. The Gamma factors are chosen so the residue sum reproduces the power series. These are integrated under the contour: `INT t^(beta-1) G dt = t^beta G^{m,n+1}_{p+1,q+1}(t | 1-beta, a; b, -beta)`. The answer's G is the four-argument `MeijerG[.., Sqrt[kap] w, 1/2]` (`t = kap w^2`, `kap` = 1/4 or 1): the same integral with `t^(-s)` read as `(Sqrt[kap] w)^(-2 s)`, so its residue series are powers of `w` and the antiderivative holds on the whole cut plane of the integrand. The three-argument `G(kap w^2)` used before is even in `w` and held only for `Re w > 0` (`D[G1, x] - BesselY[nu, x]^2` was `0.534 + 0.051 I` at `nu = 1/3`, `x = -2 + I/2`, and `BesselK[0, 2 x^2]`'s `G(x^4)` failed off the sectors `|arg x| < Pi/4`).
    - **Integer order differences.** Here the Mellin strip can be empty (`J_0 Y_1`, `I_0 K_1`). The recurrences and the Wronskian rewrite the product in the diagonal products `D_nu`, `D_(nu+1)` and `D_nu'`, and the derivative terms are integrated by parts. `INT D_n dx/x` (integer `n >= 1`) telescopes by `(D_nu + s D_(nu+1))' = 2 nu/w D_nu - 2 s (nu+1)/w D_(nu+1)`.
    - Examples: `Integrate[BesselJ[1/3, x]^2, x] = 3 x^(5/3) HypergeometricPFQ[{5/6, 5/6}, {4/3, 5/3, 11/6}, -x^2]/(5 2^(2/3) Gamma[4/3]^2)`, `Integrate[BesselJ[0, x]^2, x] = x HypergeometricPFQ[{1/2, 1/2}, {1, 1, 3/2}, -x^2]`, `Integrate[BesselK[0, x], x] = x/4 MeijerG[{{1/2}, {}}, {{0, 0}, {-1/2}}, x/2, 1/2]`, `Integrate[BesselJ[1, x] BesselY[2, x], x]` (closes in Bessel products and `Log[x]`).
    - Declines: three or more factors; different arguments `J(a x) J(b x)` (an Appell F4 double series); mixed ordinary/modified families (`J I`, `J K`); and log-degenerate Mellin-Barnes cases that have nothing to telescope (`K_0^2/x`, symbolic `J_n Y_(n+1)`). Struve/Lommel rewriting of the pFq output is not attempted (`x BesselJ[1, x]` gives a `1F2`).
    - In the automatic cascade it runs right after `Holonomic`, gated on a Bessel head.
  - `"ParallelMixedTower"` — `Integrate\`ParallelMixedTower[f, x]` (parallel
    Risch-Norman over a simple radical in a mixed transcendental tower).
  - `"Trager"` — `Integrate\`Trager[f, x]`: Trager's algorithm (1984) for algebraic
    functions of x over Qbar: one radical `r(x)^(1/n)` (the core case), several or
    nested radicals and the real root `Surd`, through the general plane-curve engine,
    with algebraic-number constants and symbolic parameters (the exact scope and its
    open sites: "Scope: Trager's algorithm over Qbar(x)" below). Inside that scope it
    is a decision procedure: an elementary antiderivative is found if one exists, and
    otherwise `Integrate::nonelem` is issued with a proof. Written in Mathilda's own
    language (`src/internal/trager/`). Also a stage of the Automatic cascade (see
    "Trager and Bronstein in the Automatic cascade" below). See
    `### Integrate\`Trager` below.
  - `"Groebner"` — `Integrate\`Groebner[f, x]` (unreleased): the same pipeline with the
    logarithmic part of each component decided by the Groebner decision procedure on a
    one-point model of the curve (see `### Trager\`GroebnerLogPart` below): the C_ab
    model, else the ring of the functions with poles only at a rational place
    (`Trager\`OnePointModel`), or of its twist when it has no rational place found. It
    never falls back to Trager's construction: a constant field other than Q (which
    `Trager\`GroebnerLogPart` reduces by Galois descent, the pipeline does not), or a
    curve with no model, gives `{"failed", reason}` and `Integrate::tragerfail`, which
    names the method.
  - `"TragerKauers"` — `Integrate\`TragerKauers[f, x]`: the same pipeline with the
    logarithmic part found by Kauers' Groebner-basis heuristic (2008). It is faster
    on many inputs but incomplete: it declines where the heuristic does not close.
    Since the Groebner decision procedure (unreleased) a component with a one-point
    model is decided by it first (Kauers' per-factor ideals under the weighted order,
    then the Q-basis core); the lexicographic heuristic and Trager's construction run
    only when it declines. `Trager\`$LogPartEngineLog` records which engine answered.
    On a general plane curve over Q it runs under `KauersBudget` and hands a
    decline or an expired budget to Trager's construction (v0.7311; option
    `"GeneralKauersFallback"`, default True), as it already did over Q(params).
    Both Trager methods take the list form
    `Method -> {"Trager", "AlgebraicPart" -> ap}` (v0.7309): `"Trager"` (the
    default) finds the algebraic part on the integral basis, `"BronsteinLazy"` by
    Bronstein's lazy Hermite reduction (see "The algebraic part: the lazy Hermite
    reduction" under `### Integrate\`Trager`). Any other value is
    `Integrate::bdmtdopt` and the call stays unevaluated. The setting reaches the
    explicit stage only, never the Automatic cascade's own Trager calls.
  - `"Bronstein"` — `Integrate\`Bronstein[f, x]`: Bronstein's algorithm (1990) for
    mixed integrands with ONE radical on top of a Log/Exp tower. It is a decision
    procedure in its scope: an elementary antiderivative is found if one exists, and
    otherwise `Integrate::nonelem` is issued with a proof. Written in Mathilda's own
    language (`src/internal/bronstein/`). See `### Integrate\`Bronstein` below.
  - `"Bertrand"` — `Integrate\`Bertrand[f, x]`: Bertrand's algorithm (ISSAC '94) for
    hyperelliptic integrals, a rational function of x and ONE square root `Sqrt[b(x)]`,
    `b` in Q(x), whose curve has genus >= 1. It is a decision procedure in its scope
    (Risch-Trager specialised to `y^2 = f`, with Cantor's divisor arithmetic), and the
    Automatic cascade runs it just before Trager. Written in Mathilda's own language
    (`src/internal/bertrand/`). See `### Integrate\`Bertrand` below.
  - `"ParallelMixedSpecial"` — `Integrate\`ParallelMixedSpecial[f, x]` (the same
    over a mixed tower with **special-function kernels**, so the answer may carry
    `ExpIntegralEi`, `LogIntegral`, `Erf`/`Erfc`/`Erfi`, the incomplete
    `Gamma[s, z]`, `SinIntegral`/`CosIntegral`, or `EllipticF`/`EllipticE`/`EllipticPi`).  The worker answers with the pair
    `{answer, verified}`; a *verified* pair is unwrapped to the bare
    antiderivative, and anything else is a List, so `Head[r] === List` remains
    the caller's test for "no answer".  Two shapes are declines, not answers:
    an unverified pair `{answer, False}` becomes `{"failed", "the candidate
    antiderivative did not differentiate back to the integrand"}`, and an answer
    that still holds an `Inactive[Integrate]` (a kernel with no closed form; its
    derivative is its integrand, so it verifies vacuously) becomes `{"failed",
    ...}` -- on `Integrate`ParallelMixedSpecial`, on `Method -> "ParallelMixedSpecial"`
    and in the cascade alike.

    **Elliptic kernels.** First and second kind (`EllipticF`, `EllipticE`) on a
    cubic or a Legendre quartic `c0 (1 - g^2)(1 - k g^2)` pencil; the third kind
    (`EllipticPi`, a simple pole off the branch locus whose residue divisor Part II
    certifies non-torsion) on a cubic and on a Legendre quartic.  On the quartic the
    kernel `c(g)/(p(g) Sqrt[q])` is split with `p(-g)`: the even half is a sum of
    `EllipticPi[1/tau, ArcSin[g], k]/Sqrt[c0]` over the roots `tau` of `p(g)p(-g)` in
    `g^2`, the odd half is elementary (a quadratic radical after `t = g^2`).  The
    quartic is often the structure theorem's model of a cubic: `Sqrt[x^3 - x]` is
    read over `u = Sqrt[x]` as `Sqrt[u^4 - 1]`:

    ```
    In:  ParallelMixed`ParallelIntegrateSpecial[1/((x - 2) Sqrt[x^3 - x]), x]
    Out: -((Sqrt[1 - x] Sqrt[x] Sqrt[1 + x] EllipticPi[1/2, ArcSin[Sqrt[x]], -1])/Sqrt[-x + x^3])
    In:  ParallelMixed`ParallelIntegrateSpecial[1/((x - 3) Sqrt[1 - x^4]), x]
    Out: ArcTan[(-160 - 18 (-9 + x^2))/(8 Sqrt[5] Sqrt[1 - x^4])]/(8 Sqrt[5]) - EllipticPi[1/9, ArcSin[x], -1]/3
    ```

    (the factor `Sqrt[1 - x] Sqrt[x] Sqrt[1 + x]/Sqrt[x^3 - x]` is the locally
    constant branch factor that makes the Legendre form an antiderivative on the
    whole line).  Two CPU caps keep a decline prompt: Part II's non-torsion
    certificate on a third-kind pencil gets 5 s (`$ThirdKindPart2Budget`; it ran
    past the 45 s stage budget on `1/((1 + 3 x^2) Sqrt[(1 - x^2)(1 - 2 x^2)])`), and
    the Legendre presentation of one elliptic kernel gets 3 s
    (`$EllipticPresentBudget`; the Cardano roots of `1 + x + x^3` took more than
    45 s).  A third-kind answer with a single special term and a certified
    integrand skips the E4 elementary-part probes, which cannot replace a necessary
    term (half the cost of the cases that answer).

    **Public entry: `ParallelMixed`ParallelIntegrateSpecial[f, x, opts]`.**  The
    special-function stage with the user's contract: the antiderivative (verified
    and complete) or a status list (`{"not elementary", ...}`, `{"not in class", ...}`,
    `{"failed", reason, ...}`).  A C builtin, so it works in a fresh session: the
    first call loads `ParallelMixedSpecial.m` (and Part II).  Options:
    - `"Details" -> True`: an Association with `"Answer"`, `"Elementary"` (the
      elementary part), `"Terms"` (the special terms; `Answer == Elementary +
      Total[Terms]`, the parts read in the answer's own branch), `"Kernels"` (one
      Association per kernel: `"Kind"` -> `"Gamma"` with `"s"`, `"v"`, `"omega"`
      (the kernel is `omega`, the term `Gamma[s, -v]` up to a constant; s = 0 gives
      `ExpIntegralEi[v]`), `"Elliptic"` with `"Generator"`, `"Radicand"`, `"Power"`,
      or `"EllipticThirdKind"` with `"Generator"`, `"Radicand"`, `"Numerator"`,
      `"Pole"`; and in every case `"Coefficient"`, `"Kernel"` (the integrand
      element), `"Function"` (the special head(s)) and `"Term"`), `"Certificate"`
      (of non-elementarity), `"Independence"`, `"Necessity"` and `"Additive"`
      (True when only the additive split answered; the per-kernel keys are then
      `Missing`).  Every value is in x: no tower generator, no `Private` symbol, no
      timing.
    - `"Partial" -> True`: `I + Inactive[Integrate][r, x]` when no complete answer
      exists (`IntegrateSurfacePartial`); a "partial" answer that leaves the whole
      integrand inactive is still a decline.
    - `"Verbose" -> True`: the research trace (Print).

    ```
    In:  ParallelMixed`ParallelIntegrateSpecial[E^x Log[x], x, "Details" -> True]
    Out: <|"Answer" -> -ExpIntegralEi[x] + E^x Log[x], "Additive" -> False,
           "Elementary" -> E^x Log[x], "Terms" -> {-ExpIntegralEi[x]},
           "Kernels" -> {<|"Kind" -> "Gamma", "s" -> 0, "v" -> x, "omega" -> E^x/x,
              "Coefficient" -> -1, "Kernel" -> E^x/x, "Function" -> ExpIntegralEi,
              "Term" -> -ExpIntegralEi[x]|>},
           "Certificate" -> {"not elementary", "no solution at proved bounds with a
              complete logand set and a residue-free residual (Proposition 9.2(b))", {1, 2, 1}},
           "Independence" -> {True, {"a single special term: necessary by the certificate"}},
           "Necessity" -> "necessary: the integrand has no elementary integral; ..."|>
    ```

    An integral that a kernel substitution or a tower generator leaves inactive
    is now read back as an integral in x (`Inactive[Integrate][h(phi) phi', x]`),
    not with the generator's value as its variable (`Inactive[Integrate][..., Sqrt[x]]`
    before).

    **Measured on the 312-case stress corpus of the paper** (120 s cap, against
    the three reference ports, which all score 305 PASS / 7 HONEST):
    Mathilda **247 PASS, 51 HONEST, 11 WEAK, 3 FAIL**, with **no false
    certificate**. Seven groups are at parity. 39 of the 51 HONEST (46 in total, 7 of them HONEST in the reference too) are strict
    mode withholding an answer that is already correct and identical to
    Mathematica's — `Exp[-x^2]` → `-Sqrt[Pi] Erfc[x]/2`, `Exp[-x^3]` →
    `-Gamma[1/3, x^3]/3` — for want of a non-elementarity certificate, and all 11
    WEAK are the partial mode leaving exactly those sub-integrands in the
    remainder for the same reason. The cause is Part II's `q =!= None` guard on
    the holomorphic-remainder certificate (the T2/T10 false-certificate
    protection, absent from the research reference), so it is one root cause for
    50 of the 58 differing cases and it predates this stage. On the 247 cases it does
    close, Mathilda is the fastest of the four ports (0.070 s median against
    Mathematica's 0.110 s).
  - `"Undefined"` — `Integrate\`Undefined[f, x]`. A by-parts residual it
    cannot close stays in the answer as a partial result
    (`Integrate[x f'[x], x]` -> `x f[x] - Integrate[f[x], x]`; the residual is
    lower in the derivative tower and has already been through the cascade),
    and that ends the cascade like a closed answer. An answer containing a
    constant multiple of its own input integral is a decline: the cascade
    continues, and the pinned method stays unevaluated
    (`Integrate[f'[x] g'[x], x, Method -> "Undefined"]`).
  - `"Symmetry"` — origin-symmetry reduction for an interval `[-c, c]`, `c`
    finite or `Infinity` (`Integrate\`Symmetry[f, {x, -c, c}]`): an odd integrand
    integrates to `0`, an even one to `2 Integrate[f, {x, 0, c}]`. The parity is
    proved by `Simplify`. The odd value is claimed only for a convergent
    integral: the convergence certificate `integrate_absolutely_integrable`
    (shared with King; every singular point of `f` — the poles of `f`, of the
    `Tan`/`Cot`/`Sec`/`Csc` heads and of every inner argument, all decided —
    must have a local exponent `< 1`, `|x - p|^(9/10) f` bounded, and an infinite
    end must decay faster than `1/x`) proves it without any antiderivative, so
    `Integrate[x^3 Cos[x]/(1 + x^4), {x, -1, 1}] = 0` although the half has no
    closed form; failing the certificate, the half integral must close to a
    finite value. A divergent principal value is never reported as `0`. An
    interval that is one period of a trigonometric `f` (`f(x + b - a) == f(x)`
    proved, `b - a` a rational multiple of `Pi`) is first moved to the centred
    period `[-(b-a)/2, (b-a)/2]`: `Integrate[Sin[x]^5, {x, Pi/3, Pi/3 + 2 Pi}] = 0`.
    The even value `2 half` is tidied by `Simplify`, except when the half holds
    a nested radical (`Sqrt[2 + 2 Sqrt[2]]`): `Simplify` then builds an
    algebraic extension tower whose GCDs swell, and
    `Integrate[1/(x^4 - 2 x^2 + 2), {x, -5, 5}]` ran past 60 s although its half
    takes 0.2 s. Such a half is doubled by distributing the 2 and nothing more
    (0.1 s).
    Under Automatic it runs after Piecewise and Residue and before
    Newton-Leibniz.
  - `"Glasser"` — Glasser's Master Theorem over the whole line
    (`Integrate\`Glasser[f, {x, -Infinity, Infinity}]`); see **Glasser's Master
    Theorem** below. Under Automatic it runs after Piecewise and before Residue
    and Symmetry.
  - `"WallisSeries"` (issue #283) — the integral representations of the Bessel
    and Struve functions (DLMF 10.9, 10.32, 11.5; G&R 3.71x-3.93x): a
    trigonometric polynomial times `E^`, `Cos`, `Sin`, `Cosh` or `Sinh` of
    `a Sin[x] + b Cos[x]` (plus a constant, and an integer multiple of `x`
    inside `Cos`/`Sin`), over `{x, a, b}` with both endpoints integer multiples
    of `Pi/2` (`src/internal/WallisSeries.m`). The method:
    1. the kernel functions are written in exponentials
       `E^(c0 + I m x + α Sin[x] + β Cos[x]) P(Sin[x], Cos[x])`, and
       `E^(I m x) = (Cos[x] + I Sin[x])^m` joins the polynomial `P`;
    2. with both `α`, `β` non-zero, the reflection `x = θ0 - t` turns the
       argument into `R Sin[t]`, `R^2 = α^2 + β^2`; this keeps a whole number
       of periods, and over part of a period the stage declines;
    3. the interval is cut into quarter periods, each mapped onto
       `J(c; p, q) = ∫_0^(Pi/2) E^(c Sin[t]) Sin[t]^p Cos[t]^q dt` (quarters are
       grouped by residue mod 4, so a long interval costs nothing more);
    4. `J` is integrated term by term in its power series (Wallis integrals
       `Beta[(k+1)/2, (q+1)/2]/2`). Each parity half is a hypergeometric
       series in `c^2`, summed exactly from its term ratio:
       `J = B((p+1)/2, (q+1)/2)/2 1F2((p+1)/2; 1/2, (p+q+2)/2; c^2/4) +
       c B((p+2)/2, (q+1)/2)/2 1F2((p+2)/2; 3/2, (p+q+3)/2; c^2/4)`;
    5. each `1F2` is reduced by `FunctionExpand` (Roach's formula
       representations) to `BesselI`/`StruveL` (or `BesselJ`/`StruveH` for a
       circular kernel, from the argument `-w^2/4`) or elementary functions,
       and an `A K_0 + B K_1` answer is written `λ K_n` when the Lommel
       recurrence shows it is one.

    The answer is exact; no quadrature is consulted. Examples:
    `Integrate[Exp[Sin[x]], {x, 0, Pi}]` is `Pi (BesselI[0, 1] + StruveL[0, 1])`,
    `Integrate[Cos[n x - z Sin[x]], {x, 0, Pi}]` is `Pi BesselJ[n, z]` (n = 2, 3, ...),
    `Integrate[Exp[z Cos[x]] Cos[5 x], {x, 0, Pi}]` is `Pi BesselI[5, z]`,
    `Integrate[Sin[z Sin[x]], {x, 0, Pi}]` is `Pi StruveH[0, z]`,
    `Integrate[Exp[-z Cos[x]], {x, 0, Pi/2}]` is `Pi (BesselI[0, z] - StruveL[0, z])/2`,
    `Integrate[Exp[a Sin[x] + b Cos[x]], {x, 0, 2 Pi}]` is
    `2 Pi BesselI[0, Sqrt[a^2 + b^2]]`. It declines a non-polynomial
    trigonometric factor (`Tan[x]`, `1/x`), a kernel argument not linear in
    `Sin[x]`, `Cos[x]` (`Sin[x]^2`, `Sin[2 x]`), a non-integer frequency, an
    endpoint off the `Pi/2` grid, and `α`, `β` both non-zero over part of a
    period. A symbolic frequency `Cos[n x]` is outside the class. Under
    Automatic it runs after Glasser and before Residue (two structural tree
    walks reject every other integrand).
  - `"Beta"` — Euler-Beta reduction on `[0,1]`
    (`Integrate\`Beta[f, {x, 0, 1}]`): `x^(k-1) (1-x)^(l-1) → Beta[k, l]`, with
    `Log[x]^i Log[1-x]^j` weights giving the mixed parameter derivative of
    `Beta`. Gated on `Re[k] > -j && Re[l] > -i`: a `Log[1-x]^j` weight vanishes
    like `x^j` at 0 (and `Log[x]^i` like `(1-x)^i` at 1), widening the strip, and
    on the widened part the value is the removable limit of the derivative
    (`Integrate[Log[x] Log[1-x]/x, {x,0,1}]` → `Zeta[3]`,
    `Integrate[Log[1-x]/x, {x,0,1}]` → `-Pi^2/6`). `PolyGamma[n, k]` at positive
    integers in the value is written with `Zeta[n+1]`. The boundary
    substitution is a muted probe, so it raises no `Infinity::indet`.
    A polynomial prefactor `P(x)` of the kernel `x^(k-1) (1-x)^(l-1)` is
    expanded by linearity into `Sum p_j Beta[k + j, l]`, with the convergence
    condition of the lowest-order term (issue #269): the centred Beta moment
    `Integrate[(x - a/(a+b))^2 x^(a-1) (1-x)^(b-1)/Beta[a, b], {x, 0, 1}]` is
    `a b/((a+b)^2 (1+a+b))` in 0.03 s.
  - `"TrigPower"` — `Sin[x]^m Cos[x]^n` over a canonical trig interval
    (`Integrate\`TrigPower[f, {x, 0, c}]`): over `[0, Pi/2]` it is
    `Beta[(m+1)/2, (n+1)/2]/2`; over `[0, Pi]`/`[0, 2Pi]` the standard parity
    multipliers apply (an odd power integrates to `0`).  The parity rules hold
    only when every quarter-period piece converges, so the stage first runs
    the convergence certificate: `Integrate[Sin[x]^(-3/2) Cos[x], {x, 0, Pi}]`
    diverges (idiv, unevaluated), and `Integrate[Sin[x]^a Cos[x], {x, 0, Pi}]`
    is `ConditionalExpression[0, Re[a] > -1]`.
    Under Automatic, `Beta`, `TrigPower` and the Mellin/Ramanujan method
    (below) — all deterministic and correct-by-construction, gated by a cheap
    interval/shape test — run **before** Newton-Leibniz (confidence-first
    ordering, after residue/symmetry): a symbolic-exponent integrand they own
    (`x^(s-1) f`, `Sin^a Cos^b`) closes at once, instead of first driving FTC
    into a doomed elementary-antiderivative search. FTC still owns the
    integer-power and genuinely-elementary cases they decline on.
    Two further pre-FTC stages under `"Beta"` integrate nothing themselves:
    they rewrite a symbolic-exponent integrand into a shape the `[0,1]` Beta
    stages own (Beta, Half-Beta, Euler 2F1) and decline unless one of those
    closes it. The value is written with `Gamma` (`Beta[p, q] →
    Gamma[p] Gamma[q]/Gamma[p + q]`).
    - **`t = Tan[x]`** on `[0, b]`, `0 < b ≤ Pi/4`, then `t → Tan[b] t`.
      Every base the substitution produces (`t`, `1 + t^2`, `1 − t^2`) is
      positive there, so `PowerExpand` is exact, and the exponents are then
      expanded. Roach 2008 #9:
      `Integrate[Cos[x]^(-2a-2) Cos[2x]^a, {x, 0, Pi/4}, Assumptions -> a > 0]`
      → `Sqrt[Pi] Gamma[1 + a]/(2 Gamma[3/2 + a])` in 0.01 s. Before, the
      cascade spent 66 s in Newton-Leibniz (ParallelMixedTower ran to its 45 s
      backstop) and declined.
    - **By parts** on `[0, 1]` for `C x^p ArcSin[x]` or `C x^p ArcCos[x]`:
      the boundary term `C u(1)/(p + 1)` plus a Half-Beta remainder. It needs
      `Re[p] > −1`: when that follows from the assumptions the value is bare,
      when they refute it the stage declines, and otherwise the value is a
      `ConditionalExpression`. Roach 2008 #7:
      `Integrate[ArcSin[x] x^(2n-1), {x, 0, 1}, Assumptions -> n > 0]` →
      `(Pi − Sqrt[Pi] Gamma[1/2 + n]/Gamma[1 + n])/(4n)` in 0.05 s, where it
      used to take 55–180 s (Newton-Leibniz, then a 125 s DiffUnderInt
      descent, then Roach).
    The Beta convergence-strip gate also tries `Refine` when `Simplify`
    leaves the strip unreduced, so `Integrate[x^(2n)/Sqrt[1 - x^2], {x, 0, 1},
    Assumptions -> n > 0]` is `Beta[1/2 + n, 1/2]/2`, not a
    `ConditionalExpression` on `1/2 + n > 0`.
  - `"NewtonLeibniz"` — the real-axis definite-integral mechanism (implicit for
    the `{x, a, b}` form); see **Definite integration** below.
  - `"LineIntegral"` — the complex contour mechanism (implicit for the
    `{x, z0, …, zn}` form); see **Complex line integration** below.
  - `"DiffUnderInt"` (alias `"DifferentiationUnderIntegral"`) — definite
    integration by differentiation under the integral sign (Feynman's trick);
    `Integrate\`DiffUnderInt[f, {x, a, b}]`. Tried last in the definite cascade
    (after residue and Newton-Leibniz). See **Differentiation under the integral
    sign** below.
  - `"SinPowerMonomial"` — `Sin[r x]^k / x^m` on `[0, Infinity)` (the ssp
    family); `Integrate\`SinPowerMonomial[f, {x, 0, Infinity}]`.  The
    TrigReduce/Mellin sum is an analytic continuation in `s = 1 - m`, so the
    stage first proves convergence (at 0: `m < k + 1`; at Infinity: `m > 1`,
    or `m = 1` with odd `k`): `Sin[x]/x^3`, `Sin[x]^2/x^4`, `Sin[x]^3/x^5` and
    `Sin[x]^2/x` diverge (idiv, unevaluated).
  - `"OscillatoryPower"` — Fresnel-type `Cos[b x^n]` / `Sin[b x^n]` on
    `[0, Infinity)`; `Integrate\`OscillatoryPower[f, {x, 0, Infinity}]`.  An
    exponential kernel `E^(c x^n)` has its strip decided from `Re c` and
    `Im c`: decay (`Re c < 0`) needs `Re s > 0`, a pure oscillation
    (`Re c = 0`, `c != 0`) needs `0 < Re s < n`; a symbolic `c = I r` gives the
    condition `Element[r, Reals] && r != 0`.  `Integrate[Exp[I x^2], {x, 0,
    Infinity}]` is `(1/2 + I/2) Sqrt[Pi]/Sqrt[2]` with no condition (it was
    conditioned on `-I > 0`, with `Greater::nord`).
  - `"RationalLog"` — `R(x) Log[x]^n` on `[0, Infinity)` for a proper rational
    `R` whose poles lie on the negative real axis, each linear factor of any
    slope (`(alpha x + beta)^-p = alpha^-p (x + beta/alpha)^-p`, `beta/alpha >
    0`); `Integrate\`RationalLog[f, {x, 0, Infinity}]`.  Convergence is proved
    first: `R` must decay like `x^-2` (`Log[x]/(x + 1)` diverges).
  - `"RamanujanMasterTheorem"` (alias `"Mellin"`) — half-line `∫₀^∞ x^{s-1} f(x) dx`
    by the Mellin-transform / Ramanujan Master Theorem method;
    `Integrate\`RamanujanMasterTheorem[f, {x, 0, Infinity}]`. Under Automatic it
    runs before Newton-Leibniz (and before DiffUnderInt). See **Mellin / Ramanujan
    Master Theorem** below.
  - `"IntegralRepresentation"` — a half-line integrand that IS a classical
    integral representation of a special function;
    `Integrate\`IntegralRepresentation[f, {x, 0, Infinity}]`. Families:
    `E^(-p x) BesselJ[nu, q x]` → Laplace-Bessel
    `(Sqrt[q^2+p^2]-p)^nu/(q^nu Sqrt[q^2+p^2])` (`p>0`);
    `BesselJ[0, a x] {Cos,Sin}[b x]` → the Weber–Schafheitlin discontinuous
    integral, a branch chosen by the proved ordering — `Cos`: `1/Sqrt[a^2-b^2]`
    (`a>b>0`) or `0` (`b>a>0`); `Sin`: `0` (`a>b>0`) or `1/Sqrt[b^2-a^2]`
    (`b>a>0`); undecided / `a==b` (divergent) declines;
    `E^(-A Cosh[x]) Cosh[n x]` → `BesselK[n, A]` (`A>0`);
    `x^(nu-1) E^(-A x - B/x)` → `2 (B/A)^(nu/2) BesselK[nu, 2 Sqrt[A B]]`
    (`A,B>0`; `nu` a half-integer gives an elementary form, e.g.
    `E^(-A x - B/x)/Sqrt[x]` → `Sqrt[Pi/A] e^(-2 Sqrt[A B])`);
    `Cos[p x^3 + q x]` → `Pi (3p)^(-1/3) AiryAi[q (3p)^(-1/3)]` (`p>0`, `q` real);
    `x^(s-1) E^(-a x)/(1 - z E^(-c x))` → `c^(-s) Gamma[s] LerchPhi[z, s, a/c]`, and
    `Gamma[s] HurwitzZeta[s, a/c]` when `z = 1` (the Lerch/Hurwitz representation;
    `a,c>0` gated separately so the scaled `a/c>0` discharges, `Re s>1` when `z=1`
    else `Re s>0`) — e.g. `E^(-a x) x^(s-1)/(1-E^(-x))` → `Gamma[s] HurwitzZeta[s, a]`.
    Each gate is proved from Assumptions; correct-by-construction, no NIntegrate.
    Every family's value is also passed through the shared convergence
    certificate (the Laplace-Bessel identity holds only for `Re nu > -1`:
    `E^(-x) BesselJ[-7/5, x]` diverges at 0 and is left unevaluated; a symbolic
    `nu` gives `ConditionalExpression[..., Re[nu] > -1]`; a negative integer
    order is reflected, `J_{-n} = (-1)^n J_n`).  The three families the
    certificate cannot read (`E^(-A Cosh[x])`, the essential `E^(-B/x)` at 0,
    the Lerch denominator) rely on their own complete gates.
    Under Automatic it runs after Ramanujan, before Newton-Leibniz.  (The Euler
    finite-interval generalization `x^(a-1)(1-x)^(b-1)(alpha+beta x)^e` on `[0,1]`
    → `alpha^e Beta[a,b] Hypergeometric2F1[-e, a, a+b, -beta/alpha]` runs under the
    `"Beta"` mechanism — e.g. `x^(a-1)(1-x)^(b-1)/(x+c)^(a+b)` on `[0,1]`.)
  - `"Piecewise"` — a piecewise integrand built from `Abs`, `Sign`,
    `HeavisideTheta`, `UnitStep`, `Ramp`, `Min`, `Max`, or `Piecewise` whose arguments
    depend on `x` (`Integrate\`Piecewise[f, {x, a, b}]`); `UnitBox`/`HeavisidePi`,
    `UnitTriangle`/`HeavisideLambda` and `Clip` are first rewritten into those
    heads (`UnitStep[u + 1/2] - UnitStep[u - 1/2]`, `Ramp[1 - Abs[u]]`,
    `Max[lo, Min[u, hi]]`; equal except on a finite set), so
    `Integrate[UnitTriangle[x] Cos[x], {x, -2, 2}] = 2 - 2 Cos[1]`. A branch
    argument that itself holds branch heads (`Abs[Abs[x] - 1]`,
    `Sign[Abs[x - 1] - 1]`) is solved piece by piece: its own breakpoints split
    the interval, each piece resolves the inner heads to one branch, and only
    the roots of that branch inside its piece are kept, to any depth
    (`Integrate[Abs[Abs[x] - 1], {x, -2, 2}] = 2`). It collects the
    breakpoints where a branch switches (root of the `Abs`/`Sign`/step argument,
    `u == v` for `Min`/`Max`, a `Piecewise` condition boundary), keeps the ones
    strictly interior to `(a, b)` — decided assumption-aware with `Refine` — and
    sorts them; on each sub-interval the integrand reduces to its single active
    branch (chosen by a *proved* sign of each governing argument at an interior
    test point), integrates that with the ordinary cascade, and sums. A branch
    is taken only when its governing inequality is proved under the assumptions,
    so an undecidable breakpoint position or branch sign leaves the integral
    unevaluated. Under Automatic it runs early — right after the `DiracDelta`
    sifting, ahead of residue/FTC (none of which model a branch switch) — and
    declines cheaply (no branch-defining head) for every other integrand. E.g.
    `Integrate[Abs[x - a], {x, 0, 2a}, Assumptions -> a > 0] -> a^2`,
    `Integrate[Min[x, a], {x, 0, 2a}, Assumptions -> a > 0] -> 3 a^2/2`,
    `Integrate[HeavisideTheta[a - x], {x, 0, Infinity}, Assumptions -> a > 0] -> a`.
    `If[c, t, f]` is read as `Piecewise[{{t, c}}, f]` and `Mod[g, m]` (numeric
    `m`) as `g - m Floor[g/m]`, like `Boole`. The step heads `Floor`, `Ceiling`,
    `IntegerPart`, `FractionalPart` and `Round` jump where their argument `g`
    crosses an integer: for a linear `g` at each `x = (k - c0)/c1`, and for a
    non-linear `g` on a finite numeric range at the solutions of `g == k` for
    every integer `k` in the range of `g` (its values at the ends and at the
    zeros of `g'`; `g` must have no pole on the range, and at most 64 jumps), so
    `Integrate[Floor[x^2], {x, 0, 2}] = 5 - Sqrt[2] - Sqrt[3]`,
    `Integrate[Floor[1/x], {x, 1/4, 1}] = 13/12` and
    `Integrate[Mod[x, 1], {x, 0, 3}] = 3/2`.
    Two refinements extend its reach: a **perfect-square radical** is first
    normalized to its `Abs` form under a real integration variable
    (`Sqrt[1 - Cos[2x]] -> Sqrt[2] Abs[Sin x]`, so `∫₀^{2π} Sqrt[1-Cos[2x]] dx =
    4 Sqrt[2]`); and a breakpoint `Solve` returns as a **periodic family**
    (`ConditionalExpression[Pi + 2 C[1] Pi, …]`) is enumerated to its concrete
    members inside the interval, so `∫₀^{2π} Abs[Sin x] dx = 4` splits at the
    interior `x = π`. A sub-interval proved to lie in `x <= 0` is integrated under
    the reflection `x -> -x`, keeping a resolved `Abs` branch real
    (`∫_{-1}^{1} Sign[x] Abs[x]^a dx = 0`, not a complex `(-1)^(1+a)` artifact).
  - `"SeriesExpansion"` (alias `"SeriesTermByTerm"`) — a log-weighted rational
    integral `R(x) Log[x]^k` (`k >= 1`) on `[0,1]` with a root-of-unity
    denominator `1 ± x^d` (`Integrate\`SeriesExpansion[f, {x, 0, 1}]`). Expands the
    geometric series `1/(1 ∓ x^d) = Σ (±1)^n x^{dn}`, integrates term-by-term with
    the exact identity `∫₀¹ x^m Log[x]^k dx = (-1)^k k!/(m+1)^(k+1)`, and resums
    each residue class with `Sum[]` (→ `Catalan`, `DirichletBeta`, `Zeta`). The
    general coefficient is produced by exact cyclotomic divisibility, not inferred
    from samples, and the value is cross-checked against `NIntegrate`. It is the
    alternating sibling of the `"Beta"`-family `integrate_ratlog01_try` (which owns
    the `1 - x^m` HurwitzZeta case and runs first); this closes the `1 + x^d`
    alternating case. E.g. `Integrate[Log[x]/(1+x^2), {x,0,1}] = -Catalan`,
    `Integrate[Log[x]^2/(1+x^2), {x,0,1}] = Pi^3/16`,
    `Integrate[Log[x]^2/(1+x), {x,0,1}] = (3/2) Zeta[3]`. Constant factors and the
    content of the denominator are factored out first, so symbolic parameters may
    stand there and in the numerator's coefficients:
    `Integrate[c Log[x]/(1+x^2), {x,0,1}] = -c Catalan`,
    `Integrate[Log[x]/(c + c x^2), {x,0,1}] = -Catalan/c`; the `NIntegrate` check
    then gives the parameters values drawn from the Assumptions region (see
    `"FeynmanParameter"`). Under Automatic it runs in
    the pre-FTC `[0,1]` block (these integrands have non-elementary PolyLog
    antiderivatives).
  - `"King"` (alias `"Reflection"`) — the general King reflection `x -> a+b-x` on a
    finite interval (`Integrate\`King[f, {x, a, b}]`):
    `Integrate[f,{x,a,b}] = (1/2) Integrate[f(x)+f(a+b-x),{x,a,b}]`, and when the
    reflected sum `f(x)+f(a+b-x)` is a constant `c` the value is `c (b-a)/2`. Closes
    e.g. `Integrate[1/(1+Tan[x]^Sqrt[2]), {x,0,Pi/2}] = Pi/4` — and the whole
    `1/(1+Tan[x]^s)` family for any real `s` — which has no elementary
    antiderivative. The constant is read at the midpoint, screened numerically, and
    cross-checked against `NIntegrate` (a mis-detected constancy fails the check and
    declines, so no wrong answer). When the reflected sum is not constant but
    **simpler** — measured over the exponential field, so it does not depend on
    how `Simplify` writes `h`: after `TrigToExp`, each `E^(c x + d)` with exact
    complex-rational `c` is a point of a Q-lattice and every other kernel is
    opaque; `h` is simpler when its opaque kernels are `f`'s, its lattice lies in
    the span of `f`'s, and opaque count + lattice rank strictly drops — the value
    is half the integral of `h`:
    `Integrate[Cos[x]/(1 + E^x), {x, -Pi/2, Pi/2}] = 1` (`h = Cos[x]`),
    `Integrate[Cos[x]^4/(1 + E^(3 x)), {x, -Pi/2, Pi/2}] = 3 Pi/16` (`h =
    Cos[x]^4`, which `Simplify` writes with `Cos[2 x]` and `Cos[4 x]`: rank 1
    against `f`'s rank 2), `Integrate[x^2/(1 + 2^x), {x, -1, 1}] = 1/3`, likewise
    cross-checked. A rearrangement of the same kernels (`1/(5 - 4 Cos[x]) +
    1/(5 + 4 Cos[x])`, rank 1 both) is not simpler. The `x·g(x)`, `g`-invariant reflection (in the `"Beta"` file)
    belongs to the method and runs under `Method -> "King"` too. A pole the
    detector places inside `(a, b)` (including one inside an atomic head, `Tan[x]`)
    requires the convergence certificate, so `Integrate[Tan[x], {x, -2, 2}]`
    (reflected sum 0) is not reported as `0`. It is numeric-only: a parametric
    integrand is out of scope, and so is an integrand with an undefined function
    of `x` (`f[x] - f[1 - x]`), which declines silently: its numeric screen
    avoids the reflection's fixed point `(a+b)/2`, where such an integrand
    cancels to a number. Under Automatic it runs before Newton-Leibniz.
    Both forms decline at once, before any `Simplify`, when the reflection maps
    an exponential kernel `E^p` (`p` a polynomial of degree >= 2 after
    `TrigToExp`) to one algebraically independent of `f`'s, i.e. when
    `p(a+b-x) -+ p(x)` is not constant (issue #275). The reflected expression
    then carries a new transcendental, so it is never simpler and `g` is never
    invariant. `Integrate[x Sin[Pi x^4/2], {x, 0, 4}]` (`FresnelS[16]/2`) went
    from over 30 s to 0.01 s.
    The `NIntegrate` cross-checks of King, Newton-Leibniz, `"LineIntegral"`,
    `"DiffUnderInt"` and the assumption-region sampler share one silent probe
    (`integrate_nintegrate_probe`, `src/calculus/integrate_sample.c`): it runs
    muted and invisible to `Check[]`, reads the quadrature's result without
    re-evaluating it, and does not probe an undefined function of `x`. A pinned
    method that declines prints nothing.
  - `"FeynmanParameter"` — the Frullani-logarithm family on `[0,1]`
    (`Integrate\`FeynmanParameter[f, {x, 0, 1}]`), by differentiation under the
    integral sign w.r.t. the exponent (the integrand's parameter, hence the name;
    it does **not** apply the Feynman parametrisation
    `1/(A B) = Integrate[1/(u A + (1-u) B)^2, {u,0,1}]`, whose integrals the
    Newton-Leibniz and Beta stages close):
    `Integrate[(Σ cᵢ x^{eᵢ})/Log[x], {x,0,1}] = Σ cᵢ Log[eᵢ+1]`, valid when
    `Σ cᵢ = 0` (so the `1/Log[x]` singularity at `x=1` is integrable) and each
    `eᵢ+1 > 0` (proved from Assumptions). The numerator is expanded into its
    monomial basis first, so a factored form is in scope, with symbolic exponents
    and coefficients: `(1-x)^2/Log[x] → Log[3/4]`, `c (x-1)/Log[x] → c Log[2]`,
    `(x^a-1)(x^b-1)/Log[x] → Log[1+a+b] - Log[1+a+b+a b]`. The inner `x`-power
    integral is taken directly as `1/(e+1)`. E.g. `(x^a-1)/Log[x] → Log[a+1]`
    (`a>-1`), `(x^a-x^b)/Log[x] → Log[(a+1)/(b+1)]`. The value is checked against
    `NIntegrate` at up to two points of the parameters drawn from the Assumptions
    region (a table of generic rationals at several scales and signs, kept where
    the Assumptions hold, else `FindInstance`; `src/calculus/integrate_sample.c`),
    so `-1 < a < 1` and `a > 30` verify; any disagreement declines. `1/Log[x]`
    (coefficient sum `≠ 0`, divergent) declines. Under Automatic it runs in the
    pre-FTC `[0,1]` block.
  The definite mechanisms name themselves only: the actual mechanism is
  chosen from the spec type, so on a definite integral any *other* method name
  is passed through to the inner indefinite integration that produces the
  antiderivative, and every definite-only method name (`NewtonLeibniz`,
  `LineIntegral`, `Residue`, `DiffUnderInt`, `RamanujanMasterTheorem`,
  `Symmetry`, `Beta`, `TrigPower`, `SinPowerMonomial`, `OscillatoryPower`,
  `RationalLog`, `IntegralRepresentation`, `MeijerConvolution`, `Piecewise`,
  `SeriesExpansion`, `King`, `FeynmanParameter`, `Glasser`, `WallisSeries`) on the indefinite
  `Integrate[f, x, …]` form is a no-op: it stays unevaluated, at once and with
  no message (a recognised method that does not apply declines silently).
  `Roach` is not definite-only: its indefinite form (Adamchik-Marichev eq. 26)
  answers.
  Unknown method names emit `Integrate::method` and bubble back. Any other
  trailing argument is `Integrate::optx` (a rule naming no option of
  `Integrate`: `Integrate[x, {x, 0, 1}, Foo -> 1]`) or `Integrate::nonopt` (not
  a rule), and the call stays unevaluated. `Options[Integrate]` is the
  reference's `{Assumptions :> $Assumptions, GenerateConditions -> Automatic,
  GeneratedParameters -> None, PrincipalValue -> False}` followed by Mathilda's
  `Method -> Automatic, TimeConstraint -> 3`; `GeneratedParameters` is accepted
  and has no effect (no stage introduces parameters).
- Universal correctness predicate: `Cancel[Together[D[Integrate[f,x],x] - f]] === 0`.

#### Differentiation under the integral sign (`Integrate\`DiffUnderInt`)

For a parameter-dependent definite integral `I(p) = Integrate[f(x,p), {x,a,b}]`,
this method (Leibniz rule / "Feynman's trick") differentiates the integrand with
respect to a free parameter `p`, evaluates the resulting simpler definite
integral `J(p) = Integrate[D[f,p], {x,a,b}]`, integrates `J(p)` back over the
parameter, and fixes the constant of integration from an **exact** base value
`I(p0)` (a `p` where `f` vanishes identically, or reduces to a directly-
integrable form). The general case is the first-order linear ODE
`I'(p) = lambda(p) I(p) + M(p)` (Boulnois 2023). Verification is symbolic
(`Simplify[D[I,p] - (lambda I + M)] === 0` plus the exact base). Assumptions
(`a > 0`, …) are honoured and used to clean the closed forms.

**Parameters in a limit.** A parameter that also occurs in a limit (`a` in
`{x, 0, a}`) is never a differentiation parameter. Differentiating such an
integral needs the Leibniz boundary terms `f(v,p) v' − f(u,p) u'`. The stages
never add them, and the `D[I,p]` check cannot notice they are missing. Before
this gate, `Integrate[a x, {x, 0, a}, Method -> "DiffUnderInt"]` gave `a^3/6`
(true value `a^3/2`). Differentiating with respect to any *other* parameter is
exact, because the limits do not depend on it: `x Exp[-b x]` on `{x, 0, c}`
still closes in `b`. Moving the limits to `{0, 1}` first would also make the
derivative exact, but it was measured to send the finite-region engine into
integrals it grinds on for over 60 s.

**Convergence region.** A formula is the integral's value only where the
integral converges. Elsewhere it is an analytic continuation, which gives a
finite number for a divergent integral. So every answer is passed through the
shared convergence certificate (`Integrate\`ConvergenceCertificate`), applied to
the original integrand and limits.
- A proved-convergent integral keeps a bare value.
- A conditional one becomes `ConditionalExpression[value, cond]`, combined with
  any condition the stage attached itself. It is left plain when the
  Assumptions imply the condition.
- A proved-divergent one is declined.

Examples:
- `Csc[2x]^2 Log[1 + Tan[x]^a]` on `{0, π/4}` gives
  `ConditionalExpression[(π Csc[π/a] − a)/4, Re[a] > 1]`, which is plain under
  `a > 1`.
- `Exp[−a x] Sin[b x]/x` gives `ConditionalExpression[ArcTan[b/a], Re[a] > |Im[b]|]`.
- The Frullani integral `(Exp[−a x] − Exp[−b x])/x` gives
  `ConditionalExpression[Log[b] − Log[a], Re[a] > 0 && Re[b] > 0]`.

The certificate reads the order of `Log[h]` with `h − 1 ~ C x^q`, `q` symbolic
(`Log[1 + x^a]`), as `q` under `Re[q] > 0`, a sufficient regime condition.

**Numeric spot-check.** The value is compared with a silent `NIntegrate` of the
*original* integral (its limits included). The sample points are drawn from
`Assumptions && region`, so a point outside the convergence region is never
used. The relative tolerance is 1e-5.
- Any point where both values are finite and disagree declines the answer.
- At least one point must agree. An answer with no admissible point, or with
  no point where the quadrature runs clean, is declined.
- A point is skipped when the value is not finite there, or when the quadrature
  warned (`ncvb`, `slwcon`, `eincr`).

The probe is muted and invisible to `Check[]`.

**Base points and probes.** A base point `p₀ ∈ {0, 1, −1}` is tried only when it
lies in the closure of the parameter's assumed range: `I(p) = I(p₀) + ∫I'` holds
only on a segment where the integral converges, so a base outside the domain is
unsound as well as costly (under `x > 0`, `Exp[−x t]/t²` on `{1, ∞}` at
`x = −1` is exponentially divergent). The whole stage is an internal probe region:
the `Integrate::idiv` from a speculative inner integral is neither printed nor
seen by `Check[]`. Its re-entry depth is restored when a `TimeConstrained`
timeout unwinds out of it. An inner integral the engine leaves wholly or partly
unevaluated is a decline of that probe, taken before the result is simplified:
`Simplify` re-evaluates the subexpressions it rewrites, and each re-evaluation of
an inert `Integrate[...]` would run the whole definite cascade again (Roach R08-03,
`Integrate[(a^2 - x^2)^(n - 1/2), {x, 0, a}]`, spent ~300 CPU s that way).

Two stages solve that ODE. **Stage A (`lambda = 0`, pure quadrature)**: when the
inner integral `J` closes to an x-free form, `I = Integral J dp + const`. **Stage
B (`lambda != 0`, integrating factor)**: when `J` does *not* close but equals
`lambda(p) I + M(p)` — i.e. `D[f,p] - lambda(p) f = D[U,x]` by integration by
parts in `x`, for an x-free `lambda` and a `U` in the span of `f`'s transcendental
atoms — the integral is recovered as `I = (1/mu)(Integral mu M dp + C)` with
`mu = Exp[-Integral lambda dp]`. The ansatz `U = Sum c_k B_k` (the `B_k` the
atom-product shapes of `f` and `D[f,p]`) and `lambda` are found by matching
coefficients of the independent atoms via `Solve`, and the IBP identity is then
verified literally. This is what closes the classic Feynman Gaussian
`Integrate[Exp[-a^2 x^2] Cos[b x], {x,0,Infinity}]`: differentiating in `b` gives
`J = -(b/(2a^2)) I`, so `I = (Sqrt[Pi]/(2a)) Exp[-b^2/(4a^2)]`. All parameter
antiderivatives route through the bounded back-integration (never the unbounded
engine on a radical/trig/Gaussian-of-parameter form).

A **self-similar** recognizer handles the Laurent-Gaussian
`Exp[c0 + c2 x^2 + cm2/x^2]` (`c2, cm2 < 0`) that integration by parts in `x`
cannot reach: the reciprocal substitution `x -> Sqrt[cm2/c2]/x` leaves the
exponent invariant, so `J = lambda I` with `lambda` read off directly. This closes
`Integrate[Exp[-a^2 x^2 - b^2/x^2], {x,0,Infinity}]`: differentiating in `b` gives
`lambda = -2a`, so `I = (Sqrt[Pi]/(2a)) Exp[-2 a b]`.

When neither the inner integral nor Stage B closes for a parameter, selection
prefers a parameter with an **exact zero base** (`I(p0) = 0`) over one needing a
sign-sensitive computed base, since the `D[I,p]` check cannot catch a wrong
constant base.

Two further closers run after the quadrature stages. **Repeated differentiation**:
when a single differentiation of `trig^n/x^m` leaves a `1/x^{m-1}` the families
cannot close, the integrand is differentiated `k` times until the inner integral
closes, then back-integrated `k` times with the `k` lower derivatives pinned at an
exact base (`Integrate[Sin[a x]^3/x^3, {x,0,Inf}] = 3 Pi a^2/8`: `k = 2`, `I''(a) =
3 Pi/4`, `I(0) = I'(0) = 0`). **Reverse recognition**: when the integrand is itself
a parameter-derivative of a known integral -- `f = Log[x]^k h` with `d/da h =
Log[x] h` -- the value is `d^k/da^k Integrate[h, {x,a,b}]`
(`Integrate[Exp[-x] x^(a-1) Log[x], {x,0,Inf}] = d/da Gamma[a] = Gamma[a]
PolyGamma[0,a]`); the base integral `Integrate[h]` is taken from the families or,
for a decaying Laplace/Gamma shape `C Exp[alpha x] x^(s-1)`, from the engine (gated
to that shape so it cannot hang).

The output is finalized by two equality-gated transforms: 1-arg `PowerExpand`
(readability) and an assumption-aware `FullSimplify` (taken only when strictly
simpler), which contracts a split Log the per-family Simplify leaves standing
(`(Pi(-2Log[b]+Log[a b+b^2]))/b -> (Pi(Log[a+b]-Log[b]))/b`).

Because the general integrator is slow/hangs on the parameter-dependent inner
integrals Feynman's trick produces, `DiffUnderInt` evaluates the standard
families itself with closed-form formulas: the **Laplace/Fourier half-line**
`∫₀^∞ xⁿ e^{-p x}{1,cos,sin} dx`, the **sinc/Frullani** `∫₀^∞ …/x dx`, the
**even-rational half-line** `∫₀^∞ P(x)/Q(x²) dx`, the **general (non-even)
rational half-line** `∫₀^∞ R(s) ds` (real `ArcTan`/`Log` boundary values — this
is what closes a *decaying* sinc such as `∫₀^∞ e^{-p x} Sin[q x]/x dx = ArcTan[q/p]`
whose Laplace image is non-even), and the **Gaussian moment** family
`∫₀^∞ xⁿ e^{-p x²}{1,cos} dx` in `Sqrt[Pi]`/`e^{-q²/4p}`. The Gaussian
parameter back-integration `∫ c e^{-k p²} dp` is supplied directly as an `Erf`
(the engine does not produce it).

The **parameter back-integration** `∫ J dp` is bounded by construction: `J` is
first `PowerExpand`-ed (so a `Log[1/poly^rational]` image is pulled apart into
plain `Log`s — the reciprocal-radical spelling otherwise drives the indefinite
engine into an uninterruptible algebraic grind), then declined unless it is free
of radical/trig/Gaussian *of the parameter*, leaving only the elementary
`Log`/`ArcTan`/rational forms the families emit. A **product of trig-of-x**
(`Sin[b x] Sin[c x]`, …) is `TrigReduce`-normalised to a sum of single trig terms
before the families run, and parameter selection **prefers an exact zero base**
(an integrand that vanishes at the base point, `I(p₀)=0`) over a sign-sensitive
computed base — together these make `∫₀^∞ e^{-a x} Sin[b x] Sin[c x]/x dx` close
to the clean, all-signs-real `(1/4) Log[(a²+(b+c)²)/(a²+(b−c)²)]` rather than a
`b>c`-only form that goes non-real for `b<c`.

Forms outside these families (finite-period
trig, piecewise/`Min`-`Max` results, the Sin-Gaussian Dawson/Erfi moment) are
declined — the integral is returned unevaluated, fast, never a wrong value. The
two rational half-line families gate on the inner integrand being a **rational
function of `x`**: a differentiated exp-geometric/Mellin form (still carrying
`e^x` or `x^{s-1}`) is not, and feeding it to `Apart[·, x]` otherwise drives a
non-terminating rewrite — so such forms are declined up front and left for the
Ramanujan/Mellin method.

Worked examples that close:
`Integrate[(x^a-1)/Log[x], {x,0,1}]` → `Log[1+a]`;
`Integrate[Exp[-a x] Sin[b x]/x, {x,0,Infinity}, Assumptions->a>0]` → `ArcTan[b/a]`;
`Integrate[Sin[a x]^2/x^2, {x,0,Infinity}, Assumptions->a>0]` → `π a/2`;
`Integrate[Log[1+a^2 x^2]/(1+x^2), {x,0,Infinity}, Assumptions->a>0]` → `π Log[1+a]`;
`Integrate[Exp[-c x](1-Cos[a x])/x^2, {x,0,Infinity}, Assumptions->{a>0,c>0}]` → `a ArcTan[a/c] − (c/2) Log[1+a²/c²]`;
`Integrate[Exp[-x^2] Sin[a x]/x, {x,0,Infinity}]` → `(π/2) Erf[a/2]`;
`Integrate[Exp[-a x] Sin[b x] Sin[c x]/x, {x,0,Infinity}, Assumptions->{a>0,Element[b,Reals],Element[c,Reals]}]` → `(1/4) Log[(a²+(b+c)²)/(a²+(b−c)²)]`;
`Integrate[Exp[-a^2 x^2] Cos[b x], {x,0,Infinity}, Assumptions->a>0]` → `(√π/(2a)) Exp[−b²/(4a²)]`  (Stage B);
`Integrate[Exp[-a^2 x^2 - b^2/x^2], {x,0,Infinity}, Assumptions->{a>0,b>0}]` → `(√π/(2a)) Exp[−2ab]`  (Stage B, self-similar);
`Integrate[Exp[-x] x^(a-1) Log[x], {x,0,Infinity}, Assumptions->a>0]` → `Gamma[a] PolyGamma[0,a]`  (reverse recognition);
`Integrate[Sin[a x]^3/x^3, {x,0,Infinity}, Assumptions->a>0]` → `3 π a²/8`  (repeated differentiation).

Still **deferred**: finite-period log-trig integrals (`Integrate[Log[a^2 - 2a Cos[x]
+ 1], {x,0,π}]`, `Integrate[Log[1 - a^2 Sin[x]^2], {x,0,π/2}]`). Their differentiated
inner integral (a rational function of Sin/Cos over a period) is reachable via the
residue unit-circle engine, but the Feynman back-integration produces a
complex-branch antiderivative singular at the natural base (`∝ 1/a` or
`1/√(1-a^2)`), and `Limit` cannot resolve the canceling log-singularity there; a
branch-correct back-integration is needed first.

Three **finite-domain** families need neither a pre-existing parameter (the first
two are purely numeric) nor an engine-safe inner integral (all three differentiate
to a finite-interval trig/radical integral the general engine cannot do — it hangs,
or for the radical returns a *wrong* value). Their closers canonicalise with a
change of variables, **introduce** an artificial Feynman parameter (or evaluate
directly), and supply the inner integral in closed form:

| Family | Integrand → value (change of variables) |
|---|---|
| power-log | `Log[1 + c x^p]/(x Sqrt[1 - x^(2p)])` on `{0,1}` → `(π²/8 − ArcCos[c]²/2)/p`  (`u = x^p`) |
| secant-radical | `Sec[2x] Log[1 + c Sqrt[1 - Tan[x]²]]` on `{0,π/4}` → `π²/8 − ArcCos[c]²/2`  (`t = Tan[x]`) |
| tangent-power | `Csc[2x]² Log[1 + Tan[x]^a]` on `{0,π/4}` → `(π Csc[π/a] − a)/4`  (`t = Tan[x]`) |

The `p` (power), `c` (coefficient), and `a` (exponent) are read from the integrand,
so the closed form is genuinely parametric. Families 1 and 2 share the inner
integral `∫₀¹ du/((1+q u)√(1−u²)) = ArcCos[q]/√(1−q²)` (emitted directly — the
engine leaves it unevaluated at a symbolic parameter, and mis-evaluates the
secant-radical variant). Family 3 is a direct Beta/digamma reflection, verified
correct-by-construction against the value-independent `Csc[2x]² = (1+Tan[x]²)²/(4
Tan[x]²)` identity and the exact rational anchor `a₀ = 3`. Examples:
`Integrate[Log[1 + x^(3/2)]/(x Sqrt[1 - x^3]), {x,0,1}, Method->"DiffUnderInt"]` → `π²/12`;
`Integrate[Sec[2x] Log[1 + Sqrt[1 - Tan[x]^2]], {x,0,π/4}, Method->"DiffUnderInt"]` → `π²/8`;
`Integrate[Csc[2x]^2 Log[1 + Tan[x]^a], {x,0,π/4}, Method->"DiffUnderInt"]` → `ConditionalExpression[(π Csc[π/a] − a)/4, Re[a] > 1]`.
(Family 3 requires the explicit `Method -> "DiffUnderInt"`; under the fully
automatic cascade an earlier method attempts the — separately hang-prone —
indefinite integral first.)

#### Mellin / Ramanujan Master Theorem (`Integrate\`RamanujanMasterTheorem`)

The series/transform-based mechanism for half-line integrals
`∫₀^∞ x^{s-1} f(x) dx` of a *transcendental* `f` (the class residue and FTC do
not close). By Ramanujan's Master Theorem, if `f(x) = Σ (-1)^k φ(k) x^k / k!`
then the Mellin transform is `Γ(s) φ(-s)` on the fundamental strip. The
integrand is Expanded and, term by term, decomposed into `C · x^ρ · f(λx)`; the
kernel `f` is matched against a table of proven base Mellin transforms and the
power prefactor sets `s = ρ + 1`:

| kernel `f` | `∫₀^∞ x^{s-1} f dx` | strip |
|------------|--------------------|-------|
| `Exp[c x]`, `Re c<0` | `Γ(s) (-c)^{-s}` | `0<Re s` |
| `Exp[c x^2]`, `Re c<0` | `½ (-c)^{-s/2} Γ(s/2)` | `0<Re s` |
| `(p + q x^m)^{-a}`, `p,q>0` | `(1/m) p^{s/m-a} q^{-s/m} B(s/m, a-s/m)` | `0<Re s<m Re a` |
| `Cos[λ x]`, `λ>0` | `π / (2 Sin(πs/2) Γ(1-s)) λ^{-s}` | `0<Re s<1` |
| `Sin[λ x]`, `λ>0` | `π / (2 Cos(πs/2) Γ(1-s)) λ^{-s}` | `-1<Re s<1` |
| `Log[1 + λ x]`, `λ>0` | `π / (s Sin(π s)) λ^{-s}` | `-1<Re s<0` |
| `ArcTan[λ x]`, `λ>0` | `-π / (2 s Cos(πs/2)) λ^{-s}` | `-1<Re s<0` |
| `BesselJ[ν, λ x]`, `λ>0` | `2^{s-1} λ^{-s} Γ((ν+s)/2)/Γ((ν-s)/2+1)` | `-Re ν<Re s<3/2` |
| `pFq[{a}; {b}; -λ x]`, `λ>0` | `(∏Γ(b_j)/∏Γ(a_i)) Γ(s) (∏Γ(a_i-s)/∏Γ(b_j-s)) λ^{-s}` | `0<Re s<min Re a_i` |
| `PolyLog[ν, -λ x]`, `λ>0` | `π (-s)^{-ν} λ^{-s} / Sin(π s)` | `-1<Re s<0` |
| `1/(e^{c x}+γ)`, `c>0`, `γ≥-1` | `c^{-s} Γ(s) (-1/γ) PolyLog(s, -γ)` | `0<Re s` (`1<Re s` if `γ=-1`) |
| `BesselK[ν, λ x]`, `λ>0` | `2^{s-2} λ^{-s} Γ((s+ν)/2) Γ((s-ν)/2)` | `Re s>\|Re ν\|` |
| `AiryAi[λ x]`, `λ>0` | `λ^{-s} Γ(s) / (3^{(s+2)/3} Γ((s+2)/3))` | `0<Re s` |
| `Erfc[λ x]`, `λ>0` | `λ^{-s} Γ((s+1)/2) / (√π s)` | `0<Re s` |
| `SinIntegral[λ x]`, `λ>0` | `-λ^{-s} Γ(s) Sin(πs/2) / s` | `-1<Re s<0` |
| `CosIntegral[λ x]`, `λ>0` | `-λ^{-s} Γ(s) Cos(πs/2) / s` | `0<Re s<1` |
| `ExpIntegralE[n, λ x]` (general `n`), `λ>0` | `λ^{-s} Γ(s) / (s+n-1)` | `Re s>0, Re(s+n)>1` |
| `StruveH[0, λ x]`, `λ>0` | `π 2^{s-1} λ^{-s} / (Cos(πs/2) Γ(1-s/2)²)` | `-1<Re s<1` |
| `Gamma[ν, λ x]` (upper incomplete), `λ>0` | `λ^{-s} Γ(s+ν) / s` | `Re s>0, Re(s+ν)>0` |
| `Csch[λ x]`, `λ>0` | `2 λ^{-s} Γ(s) (1-2^{-s}) ζ(s)` | `1<Re s` |
| `Sech[λ x]`, `λ>0` | `2^{1-s} λ^{-s} Γ(s) LerchPhi(-1, s, 1/2)` | `0<Re s` |
| `Coth[λ x] - 1`, `λ>0` | `2^{1-s} λ^{-s} Γ(s) ζ(s)` | `1<Re s` |
| `Sin[λ x]^k` (`k≥2` int), `λ>0` | linearize (`TrigReduce`) → Σ harmonics via `Sin/Cos` rows | `-k<Re s<` (`0` even `k`, `1` odd) |
| `Cos[λ x]^k` (`k≥2` int), `λ>0` | linearize → Σ harmonics (mean dropped) | `0<Re s<` (`0` even → diverges, `1` odd) |
| `ArcTan[λ x]^2`, `λ>0` | `(π λ^{-s}/(2s)) Csc(πs/2) (ψ((1-s)/2) − ψ(1/2))` | `-2<Re s<0` |

The kernels below the exponential-geometric row are closed through three general
layers rather than one-off entries. `BesselK` and `AiryAi` are **dedicated base
transforms** (each a cancelling combination of individually-divergent series, so
no single `pFq` exists). `SinIntegral` and `StruveH` are **reduced to a single
entire `₁F₂`** (`Si(z)=z·₁F₂(½;3/2,3/2;−z²/4)`,
`H_ν(z)=(z/2)^{ν+1}(2/(√π Γ(ν+3/2)))·₁F₂(1;3/2,ν+3/2;−z²/4)`) and closed by the
`pFq` recognizer. `Erfc` and `CosIntegral` are closed by **Mellin operational
calculus**: `∫₀^∞ x^{s-1} f = −(1/s) ∫₀^∞ x^s f'` by parts whenever `f'` is itself
a recognized kernel (`Erfc'`=Gaussian, `Ci'`=cos/x), with the lower boundary
`Re s>0` added from `f`'s constant-or-logarithmic value at the origin.
`ExpIntegralE[n, λx]` is a **dedicated recognizer for general (symbolic) `n`**
giving `λ^{-s} Γ(s)/(s+n-1)` — the operational-calculus `E_n'=−E_{n-1}` chain
cannot bottom out for symbolic `n`. Its strip is `Re s>0` (the `E_n(0)` constant)
**and** `Re(s+n)>1` (the `z^{n-1}` branch term, binding for small `n`); the latter
is *not* implied by `{Re s>0, Re(s−n)<0}`, so under those assumptions the honest
result is a `ConditionalExpression` carrying `Re(s+n)>1`. The **upper incomplete gamma**
`Γ[ν, λx]` is a dedicated recognizer giving `λ^{-s} Γ(s+ν)/s` (the operational-
calculus identity `Γ'(ν,x)=−x^{ν-1}e^{-x}`, with `x^{ν-1}` folded into the power).
`Csch` and `Sech` are the two-exponential **hyperbolic Dirichlet** siblings of the
exponential-geometric kernel: expanding `e^{-λx}` geometrically lands on an
odd-argument Dirichlet series, `Csch[λx] → 2λ^{-s}Γ(s)(1-2^{-s})ζ(s)` (`Re s>1`)
and `Sech[λx] → 2^{1-s}λ^{-s}Γ(s)·LerchPhi(-1,s,1/2)` (`= 2λ^{-s}Γ(s)β(s)`,
`Re s>0`). The **Bose kernel** `Coth[λx] − 1 = 2/(e^{2λx}−1)` is reduced (before
Expand, so the divergent-on-its-own `Coth` and `−1` are never split) to the
exponential-geometric kernel and closed by it as `2^{1-s}λ^{-s}Γ(s)ζ(s)` (`Re s>1`);
bare `Coth[λx]` (no strip — it diverges at both ends) is left unreduced and declines.

The convergence strip is matched against the user `Assumptions` with `Simplify`
and then `Refine`, which reasons about real parts where `Simplify` does not — so a
`Re[s]>0` (or a sign `a>0`) assumption that pins the whole strip collapses the
`ConditionalExpression` to the bare transform. A strip only partly proven is
carried intact, so the reported convergence region is always complete. An
integrand carrying an *arbitrary function of the integration variable* (`f[x]`
with no definition) still skips this method; an x-free symbolic parameter does
not.

**Scale-parameter regions.** The `λ>0` in the table is the substitution
`t = λx`, which keeps the half line only for a positive scale. Each kernel
family instead carries the region on which its integral exists and the formula
that holds there, so a symbolic scale is never silently restricted to one sign,
and every condition is a Boolean expression at a complex parameter (never
`3 I > 0`):

| family | kernels | region and formula |
|--------|---------|--------------------|
| real line | `Sin`, `Cos`, `Sin^k`, `Cos^k`, `BesselJ[ν,·]`, `J_μ J_ν` | `λ ∈ Reals`: `Sign[λ]^e \|λ\|^{-s} M(s)`, with parity `K(−y) = (−1)^e K(y)` (`e`=1 odd, 0 even, `ν` for `BesselJ` on the principal branch) |
| half plane | `BesselK`, `Gamma[ν,·]`, `ExpIntegralE`, `K_μ K_ν` | `Re λ > 0`: `λ^{-s} M(s)` (analytic continuation in `λ`) |
| half plane with parity | `ArcTan`, `ArcTan²`, `Sech`, `Csch` | `Re λ ≠ 0`: `σ^e (σλ)^{-s} M(s)`, `σ = Sign[Re λ]` |
| cut plane | `Log[1+λx]`, `PolyLog[ν,−λx]`, `pFq` with `p = q+1`, the `Log[1+λx]^n` family | `Re λ > 0 \|\| Im λ ≠ 0` (the ray `λx` misses the kernel's cut) |
| positive axis | `AiryAi`, `pFq` with `p < q` | `Element[λ, Reals] && λ > 0` |

`λ ≠ 0` joins a real-line region unless the formula already gives the value
`0` of the integral at `λ = 0` (an odd kernel at `s = 0`, or `Re s < 0`). So
`∫₀^∞ Sin(ax)/x dx = ConditionalExpression[π/2 Sign[a], a ∈ Reals]` (and
`π/2 Sign[a]` under `GenerateConditions -> False`), `∫₀^∞ J₀(ax) dx = 1/|a|`
for real `a ≠ 0`, and `∫₀^∞ Sin²(ax)/x² dx = π|a|/2`. The distinct-scale
convolutions state their own regions: `e^{-ax}{Sin,Cos}(bx)` and `e^{-ax}J_ν(bx)`
converge for `Re a > |Im b|` and their closed forms hold on all of it (every
real `b`, complex `a` and `b`); `e^{-a²x²}J_ν(bx)` needs only `Re a² > 0`;
`J_ν(ax)K_ν(ax)` needs `Re a > |Im a|`. The binomial `(p+qx^m)^{-a}` with an
integer exponent holds for `p/q` off `(−∞, 0]` as
`(1/m) p^{-a} (p/q)^{s/m} B(s/m, a−s/m)` (so `∫₀^∞ dx/(x²+a²) = π/(2√(a²))` for
every `a` off the imaginary axis); a non-integer exponent keeps the base in the
right half-plane, `Re p > 0 && Re q ≥ 0 && q ≠ 0`. Inside the
integration-by-parts layer no reflection is made, and the boundary term is
proved: `f → 0` at ∞ under the assumptions and the derivative's region, else the
layer declines (`Erfc[−x] → 2` and `CosIntegral[ax] → iπ` for `a < 0` diverge).

The last row is the **exponential-geometric** kernel of the statistical-mechanics
integrals: expanding `1/(e^{cx}+γ) = (-1/γ) Σ_{j≥1} (-γ)^j e^{-jcx}` and
integrating term by term lands on `PolyLog`. Its two headline specialisations are
`γ=-1` **Bose–Einstein** `∫₀^∞ x^{s-1}/(e^{cx}-1) = c^{-s} Γ(s) ζ(s)` (Planck /
Debye; the denominator zero at `x=0` tightens the strip to `Re s>1`) and `γ=+1`
**Fermi–Dirac** `∫₀^∞ x^{s-1}/(e^{cx}+1) = c^{-s} Γ(s) η(s)` (emitted as
`-Γ(s) PolyLog(s,-1)`, which stays finite at `s=1` where `(1-2^{1-s})ζ(s)` would
be `0·∞`). The admitted range is the exact **convergence** region `γ≥-1`, not the
series' `|γ|≤1`: for `γ>1` — the high-fugacity / positive-chemical-potential
**degenerate Fermi gas** (electrons in metals, white-dwarf matter) — the
denominator `e^{cx}+γ` has no interior zero, so the integral converges for
`Re s>0` and equals the same `-c^{-s} Γ(s) PolyLog(s,-γ)/γ` by the Fermi–Dirac
analytic continuation `F_{s-1}(η)=-Li_s(-e^{η})` (Dingle/Blakemore), even though
the geometric series diverges there; e.g. `∫₀^∞ 1/(e^x+2) dx = ½ ln 3`,
`∫₀^∞ x/(e^x+2) dx = -½ PolyLog(2,-2)`. Only the divergent Bose region `γ<-1`
(interior pole at `x=ln(-γ)>0`) stays declined. A **symbolic fugacity** is
admitted too — the general Bose integral `∫₀^∞ x^{s-1}/(z^{-1} e^x - 1) dx =
Γ(s) PolyLog(s, z)` closes for `0<z<1` and the degenerate Fermi
`∫₀^∞ x^{s-1}/(e^x + z) dx = -Γ(s) PolyLog(s, -z)/z` closes for `z>0`. The
built-in assumption engine only discharges syntactic matches (it proves neither
`1/z>0` nor `γ'≥-1` from the raw bound), so the `γ'≥-1` gate is decided by a
small **sound interval-bound prover** over the parameter box read off the
`Assumptions`: interval arithmetic yields a guaranteed enclosure, so the gate
never accepts an inadmissible fugacity (an unbounded-below or out-of-range `z`
simply declines).

Four operational layers extend the table:

- **Monomial substitution** `g(x^k)` (`k≠1`) via `y = x^k`:
  `∫ x^{s-1} g(x^k) = (1/|k|) ∫ y^{s/k-1} g(y)`, so `Sin[√x]`, `BesselJ[ν,2√x]`,
  `ArcTan[√x]`, `Cos[x²]` reduce to the linear table at `s/k`. The Jacobian is
  `1/|k|`, **not** `1/k`: for `k<0` the substitution reverses the `(0,∞)` limits,
  contributing the sign that keeps the factor positive — so a reciprocal argument
  like `ArcTan[a/x]` (`k=−1`) gives the correct `+(π/2s) Sec(πs/2) a^s`.
- **Trig powers** `Sin[λx]^k` / `Cos[λx]^k` (`k≥2` integer): `TrigReduce`
  linearizes into a sum of harmonics `c_j {Cos,Sin}(b_j x)` plus a possible mean;
  each harmonic goes through the `Sin/Cos` base rows at symbolic `s` and the
  scaleless mean is dropped (its Mellin transform is `0` on the `Re s<0` half
  where the even-power mean lives). The strip is read off the whole function's
  asymptotics — left edge `−k` for `Sin^k` (`∼(λx)^k` at 0), `0` for `Cos^k`;
  right edge `0` when a nonzero mean survives (even power), `1` when the mean is 0
  (odd). An empty strip declines (`Cos^{even}`: `0<Re s<0`, genuinely divergent).
- **`ArcTan[λx]^2`**: the Mellin convolution of `ArcTan` with itself, whose Barnes
  residue sum closes to a digamma difference,
  `(π λ^{-s}/(2s)) Csc(πs/2) (ψ((1−s)/2) − ψ(1/2))` on `−2<Re s<0` (Mathematica
  returns this unevaluated).
- **Hypergeometric reduction** (applied before Expand, so a cancellation kernel
  is never split): `Erf[u] → u·₁F₁`, `Γ[a]-Γ[a,x] → x^a/a·₁F₁` (lower incomplete
  gamma), the product `BesselJ[ν,·]² → ₁F₂`, and the complete elliptic integrals
  `EllipticK[z] → (π/2)·₂F₁(½,½;1;z)`, `EllipticE[z] → (π/2)·₂F₁(-½,½;1;z)`. The
  Weber function reduces to a `cos/sin` combination of two `BesselJ`,
  `BesselY[ν,z] → (cos(νπ) J_ν(z) − J_{-ν}(z))/sin(νπ)`, each half closed by the
  `BesselJ` base transform (so `∫₀^∞ x^{s-1} Y_ν(ax)` closes on
  `|Re ν|<Re s<3/2`).
- **Parametric differentiation** for `Log[1+λx]^n (1+λx)^{-w₀}`:
  `M = (-1)^n ∂ⁿ_w[λ^{-s} B(s, w-s)]|_{w=w₀}`, strip `-n<Re s<w₀`. The
  `w`-derivatives are taken at a symbolic `s` and the point is reached by a limit
  when it sits on a pole of `Γ(s)` (`∫₀^∞ Log[1+x]²/x² dx = π²/3`; evaluating
  `Γ(−1)` first had collapsed the derivative to `0`).
- **`Log[x]^k` weight** (a bare `Log[x]`, distinct from the `Log[1+λx]` kernel):
  since `∂_s x^{s-1} = x^{s-1} Log x`, a `Log[x]^k` factor is the `k`-th
  `s`-derivative of the base transform `M_R(s)`. The open strip carries unchanged
  (`Log^k` is dominated by `x^{±ε}`), so e.g. `∫₀^∞ Log[x]/(1+x²) dx = 0` and
  `∫₀^∞ x Log[x] e^{-x} dx = Γ'(2) = 1-γ`.
- The `pFq` transform is the master kernel — `1F1`, `2F1`, `3F2`, … close
  uniformly (`Hypergeometric1F1`/`2F1` are stored as `HypergeometricPFQ`).
- **Mellin convolution** — a product of **two** transcendental kernels
  `M[K₁K₂](s) = (1/2πi)∫ M[K₁](z) M[K₂](s-z) dz` is a Barnes integral of Gamma
  ratios; it closes in two regimes. At **equal internal scale** the Barnes
  integral is a pure Gamma ratio: two `BesselJ` give Weber–Schafheitlin (through
  the `J_μ J_ν → ₂F₃` identity and `pFq`), two `BesselK` give Barnes' first
  lemma, and `J_ν K_ν` (equal order) gives Kummer's theorem —

  | product (scale `a`) | `∫₀^∞ x^{s-1} · dx` | strip |
  |---------------------|---------------------|-------|
  | `J_μ(ax) J_ν(ax)` | `2^{s-1} a^{-s} Γ(1-s) Γ(\tfrac{μ+ν+s}{2}) / (Γ(\tfrac{μ-ν-s}{2}+1)Γ(\tfrac{ν-μ-s}{2}+1)Γ(\tfrac{μ+ν-s}{2}+1))` | `Re(μ+ν+s)>0, Re s<1` |
  | `K_μ(ax) K_ν(ax)` | `2^{s-3} a^{-s} Γ(\tfrac{s+μ+ν}{2})Γ(\tfrac{s+μ-ν}{2})Γ(\tfrac{s-μ+ν}{2})Γ(\tfrac{s-μ-ν}{2}) / Γ(s)` | `Re s>\|Re μ\|+\|Re ν\|` |
  | `J_ν(ax) K_ν(ax)` | `2^{s-2} a^{-s} Γ(\tfrac{s}{2}) Γ(1+\tfrac{ν}{2}+\tfrac{s}{4}) / ((ν+\tfrac{s}{2})Γ(1+\tfrac{ν}{2}-\tfrac{s}{4}))` | `Re s>0, Re(s+2ν)>0` |

  At **distinct scales** the convolution carries the scale ratio and lands on a
  Gauss/Kummer hypergeometric: `e^{-ax} J_ν(bx) → (b/2)^ν Γ(s+ν)/(a^{s+ν}Γ(ν+1))·₂F₁(\tfrac{s+ν}{2},\tfrac{s+ν+1}{2};ν+1;-b²/a²)`
  (`Re a>0`), and the Gaussian case (Weber's second exponential integral)
  `e^{-a²x²} J_ν(bx) → b^ν Γ(\tfrac{s+ν}{2})/(2^{ν+1}(a²)^{(s+ν)/2}Γ(ν+1))·₁F₁(\tfrac{s+ν}{2};ν+1;-b²/(4a²))`,
  both on `Re(s+ν)>0`. The **exponential × trigonometric** family
  `e^{-ax} Sin(bx)` / `e^{-ax} Cos(bx)` (`a,b>0`) closes in elementary form via the
  complex frequency `c = a − i b`, `M[e^{-cx}] = c^{-s}Γ(s)`:
  `e^{-ax} Sin(bx) → Γ(s)(a²+b²)^{-s/2} Sin(s·ArcTan(b/a))` (`Re s>-1`) and
  `e^{-ax} Cos(bx) → Γ(s)(a²+b²)^{-s/2} Cos(s·ArcTan(b/a))` (`Re s>0`) — a genuine
  generalization (`a→0` recovers the `Sin/Cos` rows, `b→0` the `Exp` row).

A **Frullani pre-pass** (run on the whole integrand before Expand, since each
half is individually divergent) recognises `(f(a x)-f(b x))/x` and returns
`(f(0⁺)-f(∞)) Log(b/a)` (`a,b>0`): the scale ratio is read structurally and the
pairing verified by the exact identity `(t₁ /. x→ρx)+t₂ = 0`; the boundary values
are the finite limits of `f`. So `∫₀^∞ (e^{-2x}-e^{-5x})/x dx = Log(5/2)` and
`∫₀^∞ (ArcTan(5x)-ArcTan(2x))/x dx = (π/2) Log(5/2)`.  For a **bounded oscillatory**
`f` whose ordinary limit at ∞ does not exist — `Cos[k x]`, `Sin[k x]` with `k`
proved real and nonzero — the boundary value Frullani uses at ∞ is the **Cesàro
mean, 0**, so `∫₀^∞ (Cos(a x)-Cos(b x))/x dx = Log(b/a)` (`a,b>0`).  This is gated
to a single trig factor of a linear real argument, so `Cos[k x]²` (mean ½) and
`Cosh` (`k` not provably real) are left to the ordinary cascade.

Each application is **gated on its convergence strip** — checked by `Simplify`
(numerically for a numeric `s`, or against the supplied `Assumptions` for a
symbolic `s`), so every result is correct by construction. **When the
assumptions do not prove the strip, the value is returned as a
`ConditionalExpression[value, strip]`** (matching Wolfram) — it collapses to the
bare value once the strip is proved and to `Undefined` if it is refuted. A
provably-violated strip declines. Verification is symbolic; there is **no**
numeric crosscheck (the trig/PolyLog transforms use reflection-formula forms
regular at `s=0`, so e.g. `∫₀^∞ Sin[x]/x dx = π/2` falls out with no limit). A
sum is integrated term by term (each term must converge on its own). Out of
scope — products of three or more transcendental kernels, two-kernel products
outside the Bessel / exp·Bessel / Gaussian·Bessel families above (e.g.
`AiryAi[x]²`, a genuine Meijer-G with 1/3-step Gamma coefficients), finite
intervals, and two-sided reductions — return unevaluated, never a wrong value.

**Mellin value at a removable point.** The Mellin/Ramanujan stage evaluates its
closed form at the evaluation point as a muted probe. When that is a removable
`0 · ComplexInfinity` inside a proved strip, it takes the limit in the spectral
variable instead (`E^−x Sin[x]/x` on `[0, ∞)`: `Gamma[s] Sin[s Pi/4] 2^(−s/2)`
at `s = 0` → `Pi/4`).

Worked examples that close:
`Integrate[Exp[-x^2], {x,0,Infinity}]` → `√π/2`;
`Integrate[x^(s-1) Exp[-x], {x,0,Infinity}]` → `ConditionalExpression[Γ[s], s>0]`;
`Integrate[x^(s-1) BesselJ[ν,2√x]/x^(ν/2), {x,0,Infinity}]` → `Γ[s]/Γ[1+ν-s]` (Ramanujan's canonical example);
`Integrate[x^(s-1) (Γ[a]-Γ[a,x])/x^a, {x,0,Infinity}]` → `Γ[s]/(a-s)`;
`Integrate[x^(s-1) Hypergeometric2F1[a,b,c,-x], {x,0,Infinity}]` → `Γ[c]Γ[s]Γ[a-s]Γ[b-s]/(Γ[a]Γ[b]Γ[c-s])`;
`Integrate[Sin[x]/x, {x,0,Infinity}]` → `π/2`;
`Integrate[BesselJ[0, x], {x,0,Infinity}]` → `1`;
`Integrate[x^3/(Exp[x]-1), {x,0,Infinity}]` → `π⁴/15` (Debye);
`Integrate[x^3/(Exp[x]+1), {x,0,Infinity}]` → `7π⁴/120` (Fermi–Dirac);
`Integrate[x^(s-1)/(Exp[x]-1), {x,0,Infinity}, Assumptions→s>1]` → `Γ[s] ζ[s]`;
`Integrate[(Exp[-2x]-Exp[-5x])/x, {x,0,Infinity}]` → `Log[5/2]` (Frullani);
`Integrate[Log[x]/(1+x^2), {x,0,Infinity}]` → `0`;
`Integrate[x^(s-1) Csch[x], {x,0,Infinity}, Assumptions→s>1]` → `2 Γ[s](1-2^{-s})ζ[s]`;
`Integrate[x^(s-1) Gamma[ν,x], {x,0,Infinity}, Assumptions→{s>0,s+ν>0}]` → `Γ[s+ν]/s`;
`Integrate[x^(s-1) BesselK[μ,x] BesselK[ν,x], {x,0,Infinity}, Assumptions→s>Abs[μ]+Abs[ν]]` → `2^{s-3}Γ[\tfrac{s+μ+ν}{2}]Γ[\tfrac{s+μ-ν}{2}]Γ[\tfrac{s-μ+ν}{2}]Γ[\tfrac{s-μ-ν}{2}]/Γ[s]` (Weber–Schafheitlin / Barnes);
`Integrate[x^(s-1) Exp[-a x] BesselJ[ν,b x], {x,0,Infinity}, Assumptions→{s+ν>0,a>0,b>0}]` → a `₂F₁` in `-b²/a²`.

**Examples**:
```mathematica
In[1]:= Integrate[3 + 5 x + 2 x^2, x]
Out[1]= 3 x + 5/2 x^2 + 2/3 x^3

In[2]:= Integrate[2 x/(x^2 + 1), x]
Out[2]= Log[1 + x^2]

In[3]:= Integrate[1/(x - a)^2, x]
Out[3]= 1/(a - x)

In[4]:= Integrate[(2x+3)/(x^2+3x+5)^2, x]
Out[4]= -1/(5 + 3 x + x^2)

In[5]:= Integrate[1/((x-1)(x-2)(x-3)), x]          (* Phase 2 LRT closes this *)
Out[5]= -Log[-2 + x] + 1/2 Log[3 - 4 x + x^2]

In[6]:= Integrate[1/(x^2 + 1), x]                  (* Phase 4 LogToReal *)
Out[6]= ArcTan[x]

In[7]:= Integrate[1/(x^4 + x^2 + 1), x]            (* two quadratic factors *)
Out[7]= 1/4 Log[1 + x + x^2] + ArcTan[(-1 + 2 x)/Sqrt[3]]/(2 Sqrt[3]) + ArcTan[(1 + 2 x)/Sqrt[3]]/(2 Sqrt[3]) - 1/4 Log[1 - x + x^2]

In[8]:= Integrate[Sin[x], x, Method -> "RischTranscendental"]  (* strict, no fallback *)
Out[8]= -Cos[x]

In[9]:= Integrate[x^3, x, Method -> "BronsteinRational"]
Out[9]= 1/4 x^4
```

### Answer verification and ``Integrate`VerificationStats`` (unreleased)

Every antiderivative an Automatic indefinite `Integrate` returns for an
algebraic integrand is differentiated back before it is returned; the per-stage
account, the exact statement and its exceptions (the CRC and GR tables and a
timed-out Roach check compare numerically) are in
[`docs/design/integrate_verification.md`](../../design/integrate_verification.md).
The stages that are correct by construction are checked too: 02
BronsteinRational, 03 LinearRadicals, 04 QuadraticRadicals, 05
LinearRatioRadicals, 06 ChebychevAlgebraic (both slots) and the Chebychev 2F1 of
a non-elementary binomial, by the zero test of `D[F, x] - f` (then of its
`PowerExpand`). A decisive failure is a bug: the stage declines and the cascade
continues; an undecided test keeps the answer, as `PossibleZeroQ` would. The
2F1 is tried in its named form first and, when that fails, as the bare 2F1:
`FunctionExpand`'s `EllipticF` form of 2F1(-1/4, 1/4; 5/4; z) is not the 2F1 on
the cut z > 1, and `Integrate[(2 x^4 - 1)^(1/4), x]` was wrong for real x >
2^(-1/4); it is now the bare 2F1. The final normalisation every answer goes through (`intsimp_finalize`) is kept only
when `D[G - F, x]` is shown to be zero, G the normalised and F the stage's
answer (first with each transcendental kernel read as an independent symbol,
which settles an exact identity without differentiating the kernels); otherwise
it is undone.

``Integrate`VerificationStats[]`` (`Protected`) gives the session's counts of
these checks, `{row -> {"Pass" -> n, "PassPowerExpand" -> n, "Inconclusive" ->
n, "Fail" -> n, "Skipped" -> n, "Seconds" -> t}, ...}`, one row per checked
stage and a `"Rewrite"` row for the normalisation. An audit counter: a failure
is never a message (under `MATHILDA_INTEGRATE_PROFILE=1` it is printed to
stderr with the integrand).

```
In[1]:= Integrate[1/Sqrt[x^2 + 2 x + 2], x]; Integrate`VerificationStats[]
Out[1]= {04 QuadraticRadicals -> {Pass -> 1, PassPowerExpand -> 0, Inconclusive -> 0, Fail -> 0, Skipped -> 0, Seconds -> 0.0112}}
```

### Polynomials times Gaussians, and constants out of the integral (issue #270)

**Constant factors out first.** A definite integral, with one range spec or
several, moves every factor free of all its integration variables out before
any method runs, and with them the variable-free part of each exponential's
exponent: `exp(A + B) = exp(A) exp(B)`, with `A` found at any depth of the
exponent as written (a sum, or a variable-free multiple of a sum), without
expanding it. `-Pi ((x - 6)^2 + (y - 3)^2)` gives `A = -Pi (y - 3)^2` and
`B = -Pi (x - 6)^2`. The integral of the rest is multiplied by the constant; a
`ConditionalExpression` takes the factor inside. `Integrate::idiv` still names
the integrand as given.

**The Gaussian stage** (`src/calculus/integrate_gaussian.c`; indefinite cascade
right after Fresnel, `Integrate\`$LastCascadeStage` `"Gaussian"`; definite
cascade right after the piecewise split, ahead of residue and Newton-Leibniz).
It owns finite sums of `K x^n E^(Q(x))` with `K` free of `x` and `Q` a quadratic
in `x`, with any `x`-free coefficients: `Pi`, `E`, `Sqrt[2]`, symbols and
complex numbers. Before matching:
- the `x`-free factors are set aside;
- `Sin`/`Cos`/`Sinh`/`Cosh` of a polynomial become exponentials, so
  `E^(-a x^2) Cos[b x]` is two Gaussians;
- an `x`-free base is read as `c^u = E^(u Log[c])`;
- the exponents of the exponential factors of each term are added, so a
  product of Gaussians is one square.

Terms with the same expanded exponent are grouped and the square is completed
once per group. With `A = -Coefficient[Q, x, 2]` and vertex
`h = Coefficient[Q, x, 1]/(2 A)`, the constant `k = Q(h)` is found by
substituting `h` into the exponent as written, so `x`-free parts stay one factor
`E^k` (`E^(-Pi (y - 3)^2)`) and never enter the polynomial coefficients. The
moments `I_m = INT t^m E^(-A t^2) dt` satisfy
`I_m = -t^(m-1) E^(-A t^2)/(2 A) + (m - 1)/(2 A) I_(m-2)`, with
`I_0 = Sqrt[Pi]/(2 Sqrt[A]) Erf[Sqrt[A] t]`. The antiderivative is
`E^k (R(t) E^(-A t^2) + B Sqrt[Pi]/(2 Sqrt[A]) Erf[Sqrt[A] t])`, `t = x - h`.
`Erf[s t]/s` is even in `s`, so this holds for every `A != 0`. A real negative
`A` (`E^(+x^2)`) is written with `Erfi`.

Definite integrals evaluate that bracket at the endpoints. At an infinite
endpoint the bracket tends to `R -> 0` and `Erf -> +-1` exactly when
`Re[A] > 0`, which is the convergence condition. That condition is reduced under
the assumptions:
- proved: dropped;
- `Re[A] < 0` proved: `Integrate::idiv`, and the integral stays unevaluated;
- undecided: carried as `ConditionalExpression[..., Re[a] > 0]`;
- `Re[A] == 0` (the Fresnel line): declined to the stages that own it.

Groups that share `E^k` (the two halves of a `Cosh`) are merged, so their `Erf`
terms cancel. When the integrand is real and only `TrigToExp` made the value
complex, `E^(r + I q)` is rewritten as `E^r (Cos[q] + I Sin[q])` (an identity
for every value of the symbols) and the conjugate halves cancel.

```
Integrate[(x + y) E^(-Pi ((x - 6)^2 + (y - 3)^2)), {x, 0, Infinity}]
  = (1/(2 E^(36 Pi) Pi) + (6 + y) (1 + Erf[6 Sqrt[Pi]])/2)/E^(Pi (-3 + y)^2)   (* 1 ms; was 23 s *)
Integrate[(x + y) E^(-a ((x - 6)^2 + (y - 3)^2)), {x, 0, Infinity}, Assumptions -> a > 0]
  = (1/(2 a E^(36 a)) + Sqrt[Pi] (6 + y) (1 + Erf[6 Sqrt[a]])/(2 Sqrt[a]))/E^(a (-3 + y)^2)   (* was > 60 s *)
Integrate[x E^(-(x - 1)^2) Sin[b x], {x, -Infinity, Infinity}, Assumptions -> b > 0]
  = Sqrt[Pi] (b Cos[b] + 2 Sin[b])/(2 E^(b^2/4))                 (* was unevaluated after 20 s *)
Integrate[E^(-Pi x^2) Cosh[x], {x, 0, Infinity}]             = E^(1/(4 Pi))/2
Integrate[E^(-a (x - 1)^2), {x, -Infinity, Infinity}]        = ConditionalExpression[Sqrt[Pi]/Sqrt[a], Re[a] > 0]
Integrate[x^2 E^(-a x^2 + b x), x]
  = -E^(b x - a x^2) (b + 2 a x)/(4 a^2) + (2 a + b^2) E^(b^2/(4 a)) Sqrt[Pi] Erf[(-b + 2 a x)/(2 Sqrt[a])]/(8 a^(5/2))
```

Tests: `tests/test_integrate_gaussian.c` covers the issue's input and its exact
form, 25 nearby classes, double integrals, antiderivatives, and the divergent
and conditional cases. Every value is checked against a 30-digit `NIntegrate`,
within a time bound.

### The variable of a definite integral is local (issue #225; v0.7476)

The variable of `Integrate[f, {x, a, b}]` belongs to the integrand (and to the
limits of any spec written after it), not to its own limits. So in
`Integrate[E^(-t), {t, 0, t}]` the `t` of the upper limit is free, and the value
is `1 - E^(-t)`, the same as `Integrate[E^(-u), {u, 0, t}]`. When a limit
mentions the spec's own variable, the definite driver renames that variable to a
fresh `t$nnn` in the integrand and in the limits of the specs inside it, and
integrates that. A value that still names the fresh symbol is discarded, and the
call stays as written. `Assumptions` keep naming the free `t`, and
`Integrate::idiv` names the variable as the user wrote it. In an iterated
integral, `Integrate[x y, {x, 0, x}, {y, 0, x}]` is `x^4/8`: the inner limit's
`x` is the outer variable, and the outer limit's `x` is free. A variable that an
inner spec binds again (`{t, 0, t}, {t, 0, 1}`) is left alone.

### The definite dispatcher: messages, assumptions, regions (review 2026-12-30)

**Messages.** The cascade tries one stage after another, and most of them only
probe. Their warnings (`Power::infy` from a limit at an infinite end,
`Greater::nord` from a residue classification, a sub-range's `Integrate::idiv`)
used to print beside the value a later stage found, so
`Check[Integrate[Sech[x]^2, {x, -Infinity, Infinity}], "FAILED"]` was
`"FAILED"`. Now a definite call holds every message (`mth_msg_hold_begin`,
`src/message.h`) and replays at its end: on an answer, the messages of the
stage that answered, less any `Integrate::idiv` (a value contradicts it); on a
decline, only the cascade's own `Integrate::*` diagnostics, each distinct text
once. A `Quiet` or `Check` inside the call sees its messages as before, and a
held message reaches `$MessageList` and the `General::stop` count only when it
is replayed.

**An assumption on the variable of integration.** The variable is bound, so an
assumption that mentions it is about a different, free symbol: every conjunct
that mentions a variable of integration is dropped before any stage sees the
assumptions, from the option and from the ambient `$Assumptions` (which
`Refine` and `Limit` read inside the stages). A comparison chain is split into
its links first, so `0 < a < x` keeps `0 < a`.
`Integrate[Abs[x], {x, -1, 1}, Assumptions -> x > 0]` is `1` (the reference
gives `0`, which is wrong). No message is given: such an assumption cannot
change the value, like an assumption on a symbol the integral does not contain.

**Contradictory assumptions.** From a contradiction every convergence condition
follows. As in the reference, the integral stays unevaluated with
`Integrate::cas` when `Reduce[assumptions, vars]` is `False` (0.5 s CPU budget;
an undecided `Reduce` is no contradiction), or with `Integrate::fas` for the
literal `Assumptions -> False`. Only for the user's call: the stages' own
sub-integrals carry derived assumptions.

**An assumption must not lose an answer.** When a call whose assumptions
mention a symbol of a limit declines without proving divergence, it is run
again without them (option dropped, `$Assumptions` blocked to `True`), and that
answer is taken under the assumptions: a `ConditionalExpression`'s condition is
refined (`True` gives the value, `False` no answer, anything else the narrower
condition). `Integrate[Sqrt[x], {x, 0, b}, Assumptions -> b < 0]` is
`(-2 I/3) (-b)^(3/2)`. An assumption only on the integrand's parameters is not
retried: it is what decides convergence, and the cascade without it only has
more to do.

**A limit that is no number.** An `Indeterminate` limit makes the integral
`Indeterminate`, and a `ComplexInfinity` limit (no direction) leaves it
unevaluated, as in the reference; neither is an `Integrate::idiv`.

**Regions.** `Integrate[f, {x1, ..., xn} \[Element] reg]` takes the membership
condition of `reg` (an `ImplicitRegion`'s condition renamed to the `xi`;
`Rectangle`, `Cuboid`, `Disk` and `Ball` with a scalar radius directly;
otherwise `RegionMember`), puts it through
`LogicalExpand[Reduce[cond, {x1, ..., xn}, Reals]]`, and sums the iterated
integrals of the cells `lo1 <= x1 <= hi1 && lo2(x1) <= x2 <= hi2(x1) && ...`.
`Integrate[1, {x, y} \[Element] Disk[]]` is `Pi`, the annulus
`1 <= x^2 + y^2 <= 4` gives `3 Pi`. A condition in another shape, or a cell
integral that stays unevaluated, leaves the input as written.

Tests: `test_defint_review_f5` in `tests/test_integrate_dispatch.c`.

### The integrand on its real range (issue #280)

Over a real-axis spec the variable is real. An integrand that applies `Re`,
`Im`, `Conjugate`, `Arg`, `Abs` or `Sign` to an expression in it is therefore
refined, ahead of every stage, under the spec's own range fact (`a < x < b`
when the order is proved, `Min[a, b] <= x <= Max[a, b]` otherwise) and the
assumptions. The fact fails only at the endpoints, a null set, so the integral
is unchanged. `Integrate[E^(2 Re[y]), {y, 0, 5}]` is `(E^10 - 1)/2`, and
`Integrate[Arg[y], {y, -2, -1}]` is `Pi`. A complex line is not refined.

### Definite integration (Newton-Leibniz)

`Integrate[f, {x, xmin, xmax}]` gives the definite integral by the
**fundamental theorem of calculus** (`src/calculus/integrate_newton_leibniz.c`,
exposed explicitly as `Integrate\`NewtonLeibniz[f, {x, xmin, xmax}]` and as
`Method -> "NewtonLeibniz"`).  The mechanism:

1. Antidifferentiate `f` with the ordinary indefinite cascade to get `F`.  If
   no closed antiderivative exists, the definite integral is left unevaluated
   — never assigned a wrong value.  An `F` that is not finite (it is, or holds,
   `Indeterminate` / `ComplexInfinity` — an indefinite stage that divided by
   zero) is likewise "no antiderivative": the stage declines silently and the
   cascade continues; it is never read as divergence (no `Integrate::idiv`).
2. Locate the real poles of the **integrand** `f` strictly inside
   `(xmin, xmax)` via `Integrate\`SingularPoints` (roots of
   `Denominator[Together[f]]`, **plus** the `Cos[u] == 0` / `Sin[u] == 0` zeros
   under any `Tan`/`Cot`/`Sec`/`Csc` head — these are invisible to
   `Denominator[Together[·]]` because the evaluator keeps the atomic trig head and
   re-canonicalizes `Sin/Cos` back to it, so `Tan[x]` has denominator `1` —
   **plus** the poles of every compound argument of a non-rational head, the `0`
   of `E^(1/x)`, which `Together` leaves inside the head: `Integrate[E^(1/x) x,
   {x, -1, 1}]` diverges and emits `Integrate::idiv`). A
   pole family that `Solve` returns periodically (`Pi/2 + C[1] Pi`) is enumerated
   to its concrete interior members. A continuous `f` has an antiderivative that
   is pole-free where `f` is, so only `f`'s own poles bound the segments.
   **Cuts and complex stretches (unreleased, review R3 D04).** The real poles of an
   `ArcTanh`/`ArcCoth` argument are breakpoints too, taken by their one-sided limits
   (`ArcTanh[I t] = I ArcTan[t]` jumps by `I Pi` where `t` passes through infinity), and an
   integrand counts as complex inside the interval when a radicand is negative on any
   subinterval, found from the radicand's real roots rather than from a few samples. So
   `Integrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], {x, 4, 10}]`, imaginary on `[4, 4.152)`
   alone, is `-I/8 ArcTan[71 Sqrt[13/3]] + 1/8 ArcTanh[39563/1316721 Sqrt[3323/3]]`
   (it said `Integrate::idiv`), and `{x, 0, 4}` is
   `-I Pi/4 + I/8 ArcTan[71 Sqrt[13/3]] - I/8 ArcTan[781/10001 Sqrt[71]]` (it declined). A
   constant algebraic factor read at an algebraic breakpoint is reduced (`RootReduce`).
3. Split `[xmin, xmax]` at those poles and form the telescoping sum
   `Σ (F(p_{i+1}⁻) − F(p_i⁺))`, evaluating each boundary through the `Limit`
   engine: a plain limit at infinite endpoints, a one-sided limit
   (`Direction -> "FromBelow"/"FromAbove"`) at interior poles, and direct
   substitution at ordinary finite endpoints.  Improper integrals thereby
   acquire their correct finite value; a genuinely divergent integral emits
   `Integrate::idiv` and is left unevaluated.  An endpoint where substitution
   is singular takes the one-sided limit; the `Limit` engine resolves an
   integer-step head (`Floor`, `Ceiling`, `Round`, `IntegerPart`) wherever it
   sits in the expression — locally constant off its jumps, and on one side of
   a jump — so the continuous Weierstrass form
   `2 ArcTan[Tan[x/2]/Sqrt[3]]/Sqrt[3] + 2 Pi Floor[(x - Pi)/(2 Pi)]/Sqrt[3]`
   is taken at a `Tan[x/2]` pole: `Integrate[1/(2 + Cos[x]), {x, 0, 3 Pi}] =
   Sqrt[3] Pi`, `Integrate[1/(1 + Sin[x]^2), {x, 0, 3 Pi}] = 3 Pi/Sqrt[2]`.
   A symbolic-exponent boundary value `0^e` is settled by `Refine` under the
   assumptions (`Integrate[x^n, {x, 0, 1}, Method -> "NewtonLeibniz",
   Assumptions -> n > -1] = 1/(1 + n)`).
4. **Continuity of an `ArcTan` of a quotient (issue #273).** `ArcTan[u]` in `F`
   with `u` algebraic in `x` can jump only at a zero of the base of a negative
   power in `u`. On a range proved forward under the assumptions, `Reduce` of
   `base == 0 && a < x < b && assumptions` over every variable either proves
   there is no such zero, or the value goes to the numeric cross-check, which a
   symbolic parameter rules out. So `Integrate[Sqrt[1 + a - y^2], {y, -Sqrt[1 + a],
   Sqrt[1 + a]}, Assumptions -> a > 0]` is `(1 + a) Pi/2`, whose `ArcTan[y/Sqrt[1 + a - y^2]]`
   has its poles at the endpoints.

`Integrate[f, {x, a, b}, {y, c, d}, …]` gives the iterated multiple integral,
reduced innermost-first (the last spec is the inner integral), so an inner
bound may depend on an outer variable.  Indefinite and definite specs mix the
same way: `Integrate[x, x, y]` is `x^2 y/2` and `Integrate[x y, {x, 0, 1}, y]`
is `y^2/4`; if an inner integral does not close, the call stays unevaluated.

Each inner integral is taken knowing the ranges of the outer variables: the
spec `{x, a, b}` of an outer variable contributes `a < x < b` (or `b < x < a`,
by the proved order; `Min[a, b] <= x <= Max[a, b]` when the order is not
known), `x > a` / `x < b` for a half-infinite range and `Element[x, Reals]`
for the whole line, conjoined with the `Assumptions` option (or
`$Assumptions`).  A fact is added only for a real-axis spec whose finite
limits are provably real, so a symbolic limit adds nothing unless the
assumptions make it real.  The ranges are strict because the endpoints are a
null set of the outer integral: `Integrate[E^(-x y), {x, 1, 2}, {y, 0,
Infinity}] = Log[2]`, `Integrate[Abs[x + y], {x, 0, 1}, {y, 0, 1}] = 1`,
`Integrate[Abs[r (r Cos[t] - 5)], {t, 0, 2 Pi}, {r, 0, 2}] = 20 Pi` (issue #231).

`Integrate\`SingularPoints[expr, {x, a, b}]` returns the sorted list of the
interior real poles used for the split — exposed for inspection and reuse.

**Half-line King reflection.** The reflection stage (`x g(x)` on `[0, c]` with `g`
invariant under `x → c − x`) requires a finite `c`. On `[0, ∞)` it used to
substitute `x → ∞ − x` and raise `Infinity::indet`, so
`Check[Integrate[x Exp[−p x^2] BesselJ[0, b x], {x,0,∞}, Assumptions -> p>0 &&
b>0], "msg"]` returned `"msg"` although the integral closes to
`E^(−b²/(4p))/(2p)`.

**Cauchy principal value.** `Integrate[f, {x, a, b}, PrincipalValue -> True]`
computes the Cauchy principal value across an interior pole. It is defined only
for **odd-order** poles (the integrand changes sign across the pole, so the
symmetric one-sided divergences cancel); the value is then `Re[F(b) − F(a)]`
with the real-branch antiderivative — the branch-cut crossing at each pole
contributes a purely imaginary `I Pi` (residue) that `Re` removes. An
**even-order** interior pole has no principal value and emits `Integrate::idiv`.
With no interior pole the option is a no-op. Examples: `∫₋₁¹ dx/x = 0`,
`∫₀³ dx/(x−2) = −Log 2`, `∫₀² x/(x²−1) dx = ½ Log 3`.
A **symbolic** interior pole proved interior under the assumptions is placeable
when it is the only one (the breakpoints are then `[a, p, b]`), and for the
principal value it must be provably **simple** (`Limit[(x−p) f, x → p]` a
nonzero finite residue): `Integrate[1/(x−a), {x,0,2a}, PrincipalValue -> True,
Assumptions -> a>0]` → `0`, `Integrate[x/(x−a), {x,0,3a}, ...]` → `a(3 + Log 2)`;
without `PrincipalValue` the same integral emits `Integrate::idiv`. Several
symbolic poles are placed in the order the assumptions prove, and each must be
simple: `Integrate[1/((x − a)(x − b)), {x, −1, 1}, PrincipalValue -> True,
Assumptions -> −1 < a < b < 1]` is `(Log[(1−b)/(1+b)] − Log[(1−a)/(1+a)])/(b − a)`
(as Logs of linear factors); poles the assumptions cannot order (which may
coincide) leave the integral unevaluated. The real part is written as Logs of
moduli under the assumptions: `Re[Log[u]]` is `Log[±u]` and `Re[ArcTanh[u]]`
is `(Log[|1 + u|] − Log[|1 − u|])/2` once the signs are decided, and a Log of a
factorable argument is split (`Log[1 − 2b + b^2]/2` → `Log[1 − b]` for b < 1), so
`Integrate[1/(x − b), {x, −1, 1}, PrincipalValue -> True, Assumptions -> −1 < b < 1]`
→ `Log[1 − b] − Log[1 + b]`. The
realness check on a symbolic PV samples a point that satisfies the assumptions
(under `0 < a < b` not `a = b`), and the final `Refine` reads `Re[Log[b]]` as
`Log[b]` for `b > 0`, so `Integrate[1/x, {x,−a,b}, PrincipalValue -> True,
Assumptions -> a>0 && b>0]` → `−Log[a] + Log[b]`.

**Continuous branch-form antiderivatives.** Many continuous periodic integrands
(e.g. `1/(2 + Cos[x])`) antidifferentiate to a Weierstrass branch form that is
*already continuous* — an `ArcTan[Tan[x/2] …]` term whose jump is exactly
cancelled by an accompanying `Floor` step — so `F(b) − F(a)` by direct
substitution is the correct value with no interior split.  To stay correct when
an antiderivative could instead carry a genuine *uncorrected* branch jump, a
result built from a step head (`Floor`, `Sign`, …), an inverse-trig node over
a pole-bearing trig head, a **radical whose radicand vanishes inside the
interval** (the real branch can kink there), or an **incomplete elliptic
integral** in x (its `ArcSin[g(x)]` amplitude is real only where `|g| ≤ 1`, and
the antiderivative is written for one branch of the radical: on
`[5/6, 5/4]` that of `Sqrt[(5/4 - x)(x - 5/8)/(7/4 - x)]` telescoped to the
negative of the integral) is accepted only when a numeric
`NIntegrate` cross-check agrees; otherwise the integral is left unevaluated
rather than risking a wrong value. As a final net, a real-looking integrand
whose folded value has a **provably-nonzero imaginary part** is treated as a
branch-crossing artifact (`Integrate::idiv`), never returned as a complex number
-- unless the integrand itself takes non-real values inside the interval
(sampled at seven interior points): `PolyLog[2, x]` past `x = 1`, `Sqrt[x - 1]`
on `(0, 2)`, `Log[x]` on `(-1, 1)`. Then the value is complex legitimately and is
accepted when it agrees with a complex `NIntegrate`:
`Integrate[x PolyLog[2, x], {x, 0, 2}]` = `-1 + 3/4 I Pi + 2 PolyLog[2, 2]`,
`Integrate[Sqrt[x - 1], {x, 0, 2}]` = `2/3 + 2/3 I`,
`Integrate[Log[x], {x, -1, 1}]` = `-2 + I Pi`.

**Never-vanishing denominator factors.** The pole scan solves each factor of
`Denominator[Together[f]]` separately and skips `E^u` factors, which never
vanish. `Together[E^-t/t^2]` has the denominator `t^2 E^t`, which `Solve` cannot
treat as one unit, so before this the pole set was undecidable and every improper
`e^{−t}/tⁿ` integral declined: `Integrate[Exp[−t]/t^2, {t,1,∞}]` →
`1/E + ExpIntegralEi[−1]`, and `Integrate[Exp[−x t]/t^2, {t,1,∞}, Assumptions ->
x>0]` → `E^−x + x ExpIntegralEi[−x]` (`= E^−x − x Gamma[0,x]` for `x > 0`) in
0.1 s. The latter used to run for more than a minute in DiffUnderInt.

**Examples**:
```mathematica
In[1]:= Integrate[x^2, {x, 0, 1}]
Out[1]= 1/3

In[2]:= Integrate[1/(1 + x^2), {x, 0, Infinity}]
Out[2]= 1/2 Pi

In[3]:= Integrate[1/Sqrt[x], {x, 0, 1}]            (* improper, convergent *)
Out[3]= 2

In[4]:= Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]    (* continuous branch form *)
Out[4]= (2 Pi)/Sqrt[3]

In[5]:= Integrate[1/x, {x, -1, 1}]                 (* divergent *)
Integrate::idiv: Integral of 1/x does not converge on {-1, 1}.
Out[5]= Integrate[1/x, {x, -1, 1}]

In[6]:= Integrate[x y, {x, 0, 1}, {y, 0, 1}]       (* iterated *)
Out[6]= 1/4

In[7]:= Integrate`SingularPoints[1/((x - 1)(x - 2)), {x, 0, 3}]
Out[7]= {1, 2}
```

#### Branch-cut crossings of the antiderivative (v0.6539)

A smooth integrand can antidifferentiate to `F` containing a two-argument
`ArcTan[u, v]` (it jumps by `2 Pi` where `v` changes sign with `u < 0`), or a
`Log`, `Arg` or fractional power of a non-real argument (it jumps where the
imaginary part changes sign). Each real zero of `v` (of the imaginary part)
inside `(a, b)` is a breakpoint at which `F` is taken by its one-sided limits,
and a finite endpoint of such an `F` is taken by its one-sided limit too. A
crossing that cannot be located forces the numeric cross-check. Likewise a
boundary substitution that sends the argument of a cut head
(`ExpIntegralEi`, `CosIntegral`, `ArcTanh`) to infinity is replaced by the
one-sided limit, since `Ei[Log[0] - 7 I/3]` evaluates to `Ei[-Infinity] = 0`
after the imaginary part has been absorbed.

```
Integrate[Sin[x] Sin[11 x]/(26/25 - 2/5 Cos[2 x]), {x, 0, Pi}]   (* 0.000418879 *)
Integrate[1/(49/9 + Log[x]^2), {x, 0, 1}]                         (* 0.152514 *)
```

#### Branch points of a real Log argument; periodic branches on a half-line (v0.6542)

- The real zeros of the argument of `Log`, `Arg` or a fractional power in `F`
  (a sign change of a real argument is a branch point: `Log` jumps by `I Pi`) are
  breakpoints too: `Integrate[Log[5/6 + Log[x]], {x, 0, 1}]` carries the
  `I Pi E^(-5/6)` from `(0, E^(-5/6))`.
- The piecewise stage (Abs/Sign/step integrands) records when a breakpoint could
  not be placed (a periodic root family on an infinite range, a Solve that does
  not answer, a root still in `x`) and then declines rather than resolving a
  piece at one test point. A symbolic periodic family on a finite range is placed
  by ratio (`k` strictly between `(a - base)/P` and `(b - base)/P`). On a
  half-line `[a, Infinity)` an integrand `E^(lam x) P(x)` with `P` periodic of
  period `T` (checked by `PossibleZeroQ`) and `Re[lam] < 0` closes as
  `Integrate[f, {x, a, a + T}]/(1 - E^(lam T))`:
  `Integrate[Abs[Sin[a x]] E^(-s x), {x, 0, Infinity}, Assumptions -> a > 0 && s > 0]`
  is `a (1 + E^(-Pi s/a))^2/((1 - E^(-2 Pi s/a)) (a^2 + s^2))`, and
  `LaplaceTransform[Abs[Sin[t]], t, s]` is `(1 + E^(Pi s))/((-1 + E^(Pi s)) (1 + s^2))`.

#### Special-function cuts, excluded parameter values, non-real poles (review 2026-12-30)

- **The cuts of the special functions.** Every special function with a branch
  cut is in the stage's cut table (`NL_CUTS`): `ExpIntegralEi`, `CosIntegral`,
  `CoshIntegral`, `LogGamma`, `ExpIntegralE`, `Gamma[a, z]` and
  `Gamma[a, z0, z1]`, `LogIntegral`, `PolyLog`, `Hypergeometric2F1` (and
  regularized), `HypergeometricPFQ` with p = q + 1, `HypergeometricU`, the Bessel
  functions (J and I of non-integer order), incomplete `Beta`, `EllipticK`,
  `EllipticE`, `ProductLog`, and the inverse circular and hyperbolic functions.
  `F` crosses a cut where the imaginary part of its argument changes sign on the
  cut segment, or, for a real argument, where it passes an end of the segment.
  Every crossing inside the range, and every finite endpoint that lies strictly
  inside a cut, is a breakpoint. There `F` is read from each side exactly: the
  principal value, its Schwarz reflection, or the principal value plus or minus
  the jump (or half of it). The jump has a closed form for each head. The
  candidate kept is the one that matches `F` a distance of 10^-120 from the point,
  at 250 digits. A crossing whose side values do not match is not evaluated:
  the stage declines, unless the Limit engine knows that head's sides (`Ei`,
  `Ci`, `Chi`). The entire and meromorphic heads are listed as cut-free. When
  `F` contains a built-in head that is in neither table, its value is accepted
  only after a numeric cross-check, which is complex for a complex integrand.
  With a symbolic bound the stage declines.
  `Integrate[E^(-I x)/(x - I), {x, -Infinity, Infinity}]` is `0`; it was
  `-2 I E Pi`, because `E ExpIntegralEi[-1 - I x]` jumps at `x = 0`.
  `Integrate[Cos[x]/(x - I), {x, -Infinity, Infinity}, Method ->
  "NewtonLeibniz"]` is `I Pi/E`, and `Integrate[Log[2 + Sin[x]], {x, 0, 2 Pi}]`,
  whose `PolyLog[2, .]` crosses its cut, is `2 Pi (Log[2 + Sqrt[3]] - Log[2])`
  (it was unevaluated).
- **Parameter values the antiderivative excludes.** Take each x-free factor `d`
  of a denominator of `F` that the assumptions do not prove nonzero, and the
  generic value `V`. If `V` has a finite value at `d = 0` that differs from the
  integral computed there afresh, the result is
  `Piecewise[{{special value, p == r}, ...}, V]`. A special value that cannot be
  computed leaves `ConditionalExpression[V, d != 0]`. A `V` that is undefined at
  `d = 0` is the generic answer and is kept: `Integrate[Cos[n x], {x, 0, 2 Pi}]`
  is `Sin[2 n Pi]/n`. With `Assumptions -> Element[n, Integers]` it is
  `Piecewise[{{2 Pi, n == 0}}, 0]` (it was `0`), and
  `Integrate[Sin[n x] Sin[m x], {x, 0, Pi}, Assumptions -> Element[n | m,
  Integers] && n > 0 && m > 0]` is `Piecewise[{{Pi/2, m == n}}, 0]`.
- **Non-real parametric poles.** A root of a denominator that the assumptions
  prove non-real (`x -> I a` under `a > 0`, `x -> a + I` for real `a`) is no
  pole. `Solve` over the Reals keeps such roots, and they made smooth integrands
  "divergent" (`Integrate::idiv`): `Integrate[1/((x - a)^2 + 1), {x, 0, 1},
  Assumptions -> Element[a, Reals]]` is `ArcTan[a] - ArcTan[a - 1]`. With a
  parameter, a `Log`, fractional power or two-argument `ArcTan` that is on its
  cut at a breakpoint is read from each side under the assumptions. The side is
  given by the sign of the argument's imaginary part beside the point:
  `Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> a < 0]` is
  `-2 I Pi - Log[a - I] + Log[a + I]`, which equals `2 I ArcTan[1/a]`. A node the
  assumptions cannot place (`Element[a, Reals]` alone) declines, with no message.
- **Divergence at an infinite endpoint.** With an infinite endpoint, the stage
  asks the convergence certificate first, and a proof of divergence emits
  `Integrate::idiv` at once. Every limit at an infinite endpoint also runs
  under a 10 s budget. `Integrate[x^(p - 1) Cos[x], {x, 0, Infinity},
  Assumptions -> p > 1]` reports the divergence in under a second; it ran past
  60 s.
- **A periodic pole family against a symbolic bound.** A root family such as
  `Pi/2 + C[1] Pi` with a symbolic bound is placed member by member, for
  `k = -16..16`, using `Refine`. This needs the assumptions to put both bounds
  inside the window those members span; otherwise the stage declines as before.
  `Integrate[Tan[x], {x, 0, b}, Assumptions -> 0 < b < Pi/2]` is
  `-Log[Cos[b]]`. Under `2 < b < 3` the integral diverges (`Integrate::idiv`).
- **The hull certificate for a symbolic bound (issue #282).** An
  antiderivative that needs a numeric continuity check (a polylogarithm ladder
  in `E^(I x)`, a `RootSum`, a head with unknown cuts, a pole set `Solve`
  cannot place) used to be refused whenever a bound was symbolic. Every
  interval the assumptions admit lies inside one numeric interval, the hull:
  the least and greatest values the bounds can take, by interval arithmetic
  over the numeric bounds the assumptions put on each parameter. When `F` is
  a continuous antiderivative on the whole hull, `F(b) - F(a)` holds for every
  admitted bound. Continuity is checked piece by piece: `F(q) - F(p)` against a
  Gauss–Legendre value of the integral, with bisection, so a jump of `F`
  survives and refuses. The value is also compared with `NIntegrate` at sample
  points of the region. `Integrate[x Tan[x], {x, -1, t}, Assumptions -> 0 < t < 1]`
  is now the dilogarithm form `F(t) - F(-1)`, with
  `F = -I x^2/2 - x Log[1 - I E^(-I x)] - x Log[1 + I E^(-I x)] - I PolyLog[2, -I E^(-I x)] - I PolyLog[2, I E^(-I x)]`.
  A range that reaches a pole (`0 < t < 2`) or a cut of `F`
  (`x/(2 + Cos[x])` on `{0, t}`, `0 < t < 5`), or a range with no numeric
  bound (`t > 0`), stays unevaluated.
- **Endpoints at the symbolic roots of a radicand** (issue #312). Substituting
  `y = (5/3) Sqrt[9 - x^2]` into `Sqrt[225 - 25 x^2 - 9 y^2]` gives
  `Sqrt[225 - 25 x^2 - 25 (9 - x^2)]`. The radicand is zero, but `Plus` does not
  distribute, so it doesn't look like zero. A boundary value with a reciprocal
  of such a base is now not taken as a closed form, and a one-sided limit is
  used instead. `Limit` zeroes a radical or reciprocal base that `Together`
  proves zero after substituting a symbolic point. `Series` zero-tests a
  symbolic leading coefficient before a fractional power or a `Log` (as the
  inverse already did), so it gives the Puiseux expansion there. `Refine`
  splits `Log[c p]` into `Log[p] + Log[c]` for a negative or complex numeric `c` and a compound `p`
  that it proves positive factor by factor. The issue's ellipsoid,
  `Integrate[3 x^2 - y, {x, -3, 3}, {y, -(5/3) Sqrt[9 - x^2], (5/3) Sqrt[9 - x^2]},
  {z, (45 - 2 Sqrt[225 - 25 x^2 - 9 y^2])/15, (45 + 2 Sqrt[225 - 25 x^2 - 9 y^2])/15}]`,
  is `216 Pi` in about 3 s with no message. Before, it printed `Power::infy` and
  ran on. `Integrate[Sqrt[1 - y^2/b^2], {y, -b, b}, Assumptions -> b > 0]` is
  `b Pi/2`, and the ellipsoid with semi-axes `a, b, c` (as a double integral of
  `2 c Sqrt[1 - x^2/a^2 - y^2/b^2]`) is `4/3 a b c Pi`.

**A dependent logarithm is a constant away from its value** (v0.7673). `Log[E^x]` is `x`
only for `|Im x| < Pi`; elsewhere the two differ by a constant. `RischTranscendental` checks
its answer on the integrand itself, and when it fails integrates with `Log[E^x] = x + K` and
puts `K = Log[E^x] - x` back: `E^x^2 Log[E^x]` gives
`E^x^2/2 + 1/2 Sqrt[Pi] Erfi[x] (Log[E^x] - x)`. An answer singular at `K = 0`
(`1/(x Log[E^x])`) is refused, and the integral stays unevaluated.

**No `Integrate::nonelem` for an integrand that is zero on part of its domain** (v0.7673).
`(Log[x^2] - 2 Log[x]) E^x^2` is zero for `x > 0` and not elementary for `x < 0`; no single
verdict fits, so every method that can prove non-elementarity reports `Integrate::incomplete`
instead, and no `ElementaryIntegralQ` predicate returns `False`. The test is numerical: `f` is
zero at a sample point, real or complex, and at two neighbours (`integrate_vanishes_on_region`,
`src/calculus/integrate_sample.c`). It can only withdraw a certificate. The package entries
``Bronstein`BronsteinIntegrate`` and ``Trager`TragerIntegrate`` return the engine's own certificate,
which holds on a region.

**No `Integrate::nonelem` from a definite integral.** `Integrate::nonelem` says
that an *antiderivative* is not elementary, so only the indefinite form issues
it. A definite integral never does, whatever its Newton-Leibniz probe proved and
whichever method is pinned (`"Trager"`, `"Bronstein"`, `"RischTranscendental"`,
...): one that cannot be evaluated is returned unevaluated, silently, and
`Check[]` does not take its failure branch. Until now the outermost definite
frame printed the probe's held message when the whole call declined, so
`Integrate[1/(1 + (x + Tan[x])^2), {x, -Infinity, Infinity}]` reported that the
integrand "has no antiderivative elementary in x" (true, and irrelevant: the
value is `Pi`). `Integrate[x^x, {x, 1, 2}]` stays unevaluated with no message;
`Integrate[x^x, x]` still prints `Integrate::nonelem`.

### Glasser's Master Theorem

`Integrate[f, {x, -Infinity, Infinity}]` where `f` depends on `x` only through
one subexpression

    u = k x - a + Sum_j r_j/(x - b_j) + Sum_m c_m Tan[w_m x + d_m] + Sum_n e_n Cot[v_n x + g_n]

is `Integrate[F[y], {y, -Infinity, Infinity}]/Abs[k]`, `f = F[u]`
(`src/calculus/integrate_glasser.c`; `Integrate\`Glasser[f, {x, -Infinity,
Infinity}]`, `Method -> "Glasser"`). The conditions, all of which must be
*proved* (exactly, or under `Assumptions`), else the stage declines silently:

- finitely many terms; `k`, `a`, `r_j`, `b_j`, `c_m`, `w_m`, `d_m`, `e_n`,
  `v_n`, `g_n` real, `k != 0`, and at least one pole term;
- every **pole residue** of `u` of the sign opposite to `k`: `k r_j < 0`;
  `Tan[w x + d]` has residue `-1/w` at each pole, so `k c_m w_m > 0`;
  `Cot[v x + g]` has residue `1/v`, so `k e_n v_n < 0`;
- the rational part, after `Apart`, has simple poles only: linear
  denominators, or quadratics with a positive discriminant (two real roots,
  e.g. `x - 2 x/(x^2 - 2)`), and a polynomial part of degree exactly 1;
- `F` **absolutely** integrable on the line: the convergence certificate
  (`Integrate\`ConvergenceCertificate`) for its local behaviour, and
  `Limit[(1 + y^2)^(3/4) F[y], y -> +-Infinity] == 0` for its tails, so a
  conditionally convergent `F` (`Sin[y]/y`) is declined;
- `Integrate[F[y], {y, -Infinity, Infinity}]` closes to a definite value (no
  `ConditionalExpression`, no unevaluated `Integrate`).

Why these signs. Mittag-Leffler gives `Tan[t] = -Sum_k 1/(t - (k + 1/2) Pi)` and
`Cot[t] = Sum_k 1/(t - k Pi)` with no entire part, so `x + Tan[x]` is
`x - Sum_k 1/(x - (k + 1/2) Pi)`: Glasser's form with infinitely many poles, all
of the right sign. With every residue opposite to `k`, `Im u(z)` has the sign of
`k Im z` off the real axis, so for real `y` all roots of `u(z) = y` are real and
simple, and the residue sum of `1/(u(z) - y)` over circles that avoid the poles
(on which `u(z) = k z + O(1)`) is `Sum_i 1/u'(x_i) = 1/k`. That is the
measure-preserving property behind the change of variables. With a residue of
the other sign (`x - Tan[x]`, `x + Cot[x]`, `x + 1/x`) roots leave the real
axis and the identity fails, so those are declined.

| Input | Result |
|---|---|
| `Integrate[1/(1 + (x + Tan[x])^2), {x, -Infinity, Infinity}]` | `Pi` |
| `Integrate[1/(1 + (x - Cot[x])^2), {x, -Infinity, Infinity}]` | `Pi` |
| `Integrate[Exp[-(x + Tan[x])^2], {x, -Infinity, Infinity}]` | `Sqrt[Pi]` |
| `Integrate[1/(1 + (x - 1/x)^2), {x, -Infinity, Infinity}]` | `Pi` |
| `Integrate[Exp[-(x - 3 - 2/(x - 1))^2], {x, -Infinity, Infinity}]` | `Sqrt[Pi]` |
| `Integrate[1/(1 + (x - 1/(x - 1) - 2/(x + 3))^2)^2, {x, -Infinity, Infinity}]` | `Pi/2` (was 2.6 s by residues, now 8 ms) |
| `Integrate[1/(1 + (2 x + 1 - 1/x)^2), {x, -Infinity, Infinity}]` | `Pi/2` |
| `Integrate[1/(1 + (x - a/x)^2), {x, -Infinity, Infinity}, Assumptions -> a > 0]` | `Pi` |
| `Integrate[1/(1 + (x - Tan[x])^2), {x, -Infinity, Infinity}]` | unevaluated, no message |
| `Integrate[Sin[x - 1/x]/(x - 1/x), {x, -Infinity, Infinity}]` | unevaluated (`F` only conditionally convergent) |

Under Automatic the stage runs after Piecewise and before Residue (which grinds
on the rational members) and Symmetry (whose half-line reduction of a `Tan`
member cannot close). It is structurally gated: an integrand with no `Plus` or
`Times` of `x` holding a pole term (`1/(x - b)`, `Tan`, `Cot`) is rejected
before any algebra. Its probes (`Apart`, `Simplify`, `Limit`, the integral of
`F`) run with messages suppressed and kept out of `Check[]`. Tests:
`tests/test_integrate_glasser.c`, each value cross-checked numerically (the
`Tan`/`Cot` members by a Richardson-extrapolated sum over periods).

### Logarithmic substitution (issue #257)

An improper integral of a function of `Log[x]` times monomials,

    Integrate[x^p G(Log[c x^q]), {x, a, b}],   a = 0 or b = Infinity,

is evaluated by the exact change of variables `x = x0 E^(sigma t)`, anchored at
the finite end so that the new range starts at `t = 0`
(`src/calculus/integrate_logsubst.c`; `Integrate\`LogSubstitution[f, {x, a, b}]`,
optionally `Assumptions -> cond`):

| Interval | Substitution | New range |
|---|---|---|
| `[a, Infinity)`, `a > 0` | `x = a E^t` | `[0, Infinity)` |
| `(0, b]`, `b > 0` | `x = b E^-t` | `[0, Infinity)` |
| `(0, Infinity)` | `x = E^t` | `(-Infinity, Infinity)` |

The integral becomes a Laplace-type integral in `t` (a Gaussian, for the
log-normal family on the whole line), handed back to `Integrate`, so the
Mellin, Gaussian and Newton-Leibniz stages close it with their convergence
conditions. The class: `x^p` is any sum of monomial factors (`p` free of `x`,
symbolic allowed), `G` any expression in logarithms `Log[c x^q]` with `c > 0`
and `q` real numbers. Every step is exact: `Log[x] -> Log[x0] + sigma t` is an
identity of values, `x^p -> x0^p E^(sigma p t)` holds for every complex `p`
because both factors are positive reals, and `(k t)^r -> k^r t^r` (with
`(-1)^r` for `k < 0`) is taken only on `t >= 0`. An integrand with `x` anywhere
else (`1 + x`, `E^x`, `Log[1 + x]`, `Log[-x]`) or a proper interval is declined
at once. A transformed integral proved divergent reports `Integrate::idiv` under
the user's integral. Under `Automatic` the stage runs after Newton-Leibniz, so
an integral that stage closes keeps its form; it nests at most twice (a
`Log[Log[x]]` integrand substitutes twice).

| Input | Result |
|---|---|
| `Integrate[Log[u]^k/u^2, {u, 1, Infinity}]` | `ConditionalExpression[Gamma[1 + k], Re[k] > -1]` |
| `Integrate[Log[x]^k x^a, {x, 0, 1}]` | `ConditionalExpression[(-1)^k (1 + a)^(-1 - k) Gamma[1 + k], Re[k] > -1 && Re[a] > -1]` |
| `Integrate[Log[x]^k/x^2, {x, 2, Infinity}]` | `Gamma[1 + k, Log[2]]` |
| `Integrate[Sin[Log[x]]/x^2, {x, 1, Infinity}]` | `1/2` |
| `Integrate[Log[Log[x]]/x^2, {x, 1, Infinity}]` | `-EulerGamma` |
| `Integrate[x^p Exp[-Log[x]^2], {x, 0, Infinity}]` | `E^(1/4 (1 + p)^2) Sqrt[Pi]` |

**`Gamma[a, 0]` in a definite result.** For a symbolic `a` this is the
incomplete gamma at its branch point: `Gamma[a]` when `Re[a] > 0`, a divergent
integral otherwise. Newton-Leibniz (the antiderivative `-Gamma[a, t]` at
`t = 0`) and the G&R table produced it with no condition, even under
assumptions refuting convergence. The definite dispatcher now rewrites each
occurrence to `Gamma[a]` under `Re[a] > 0`, decided against the assumptions:
proved gives the bare value, refuted gives no value, otherwise a
`ConditionalExpression`.

**Mellin strips on `Re s`.** The half-line Mellin engine states its convergence
strip on the real part of the Mellin variable and the decay condition of an
exponential kernel on `Re` of its rate, as `Integrate[x^(s-1) E^(-a x), {x, 0,
Infinity}]` = `ConditionalExpression[Gamma[s]/a^s, Re[s] > 0 && Re[a] > 0]`.
The previous `s > 0` was False at a complex `s` where the integral exists.

### Complex line / contour integration

When a `{x, a, b}` spec has a **non-real endpoint**, or when a spec lists more
than two points `{x, z0, z1, …, zn}`, `Integrate` evaluates the **contour
integral** of `f` along the straight segments `z0 → z1 → … → zn` in the complex
plane (`src/calculus/integrate_line.c`, exposed explicitly as
`Integrate\`LineIntegral[f, {x, z0, …, zn}]`).  Real-endpoint two-point specs
still go through the real-axis Newton-Leibniz path above.

Each segment `a → b` is parametrised by a **real** parameter,
`γ(t) = a + t (b − a)`, `t ∈ [0, 1]`, which reduces the complex problem to the
real machinery already in place:

1. Antidifferentiate `f` in `x` to get `F` (bail if unknown).
2. **On-path singularities** become real roots `t* ∈ (0, 1)` of
   `Denominator[Together[f(γ(t))]]` — a singularity strictly on the contour
   makes the integral divergent (`Integrate::idiv`, left unevaluated).
   `Integrate\`PathSingularPoints[f, {x, z0, …, zn}]` returns those points.
3. The segment value is the continuous change of `F` along the segment, with
   endpoint values taken as **real one-sided limits in `t`** when substitution
   is singular (so a complex-ray approach is a real one-sided limit the `Limit`
   engine can take).  For rational integrands whose antiderivative is a sum of
   logarithms / inverse-tangents of **affine** arguments, the branch-correct
   value is recovered by combining each into a single principal `Log` of a ratio
   `Log[(u(b))/(u(a))]` — exact because a straight segment subtends an angle
   `< π` at any point off it, so closed-contour residues come out exactly.
4. Every segment value is numerically cross-checked against a complex quadrature
   of `f(γ(t)) γ'(t)`; an uncorrectable branch crossing leaves the integral
   unevaluated rather than returning a wrong branch.

**Examples**:
```mathematica
In[1]:= Integrate[1/x, {x, 1 - I, 2 + 3 I}]
Out[1]= Log[2 + 3*I] - Log[1 - I]

In[2]:= Integrate[z^2, {z, 0, 1 + I}]
Out[2]= -2/3 + 2/3*I

In[3]:= Integrate[1/Sqrt[z], {z, 0, 1 + I}]        (* branch-point endpoint *)
Out[3]= 2 Sqrt[1 + I]

In[4]:= Integrate`PathSingularPoints[1/z, {z, -1 - I, 1 + I}]
Out[4]= {0}

In[5]:= Integrate[1/z, {z, -1 - I, 1 + I}]         (* pole on the path *)
Integrate::idiv: Integral of 1/z does not converge on the contour {-1 - I, 1 + I}.
Out[5]= Integrate[1/z, {z, -1 - I, 1 + I}]

In[6]:= Chop[N[Integrate[1/z, {z, 1, I, -1, -I, 1}]]]   (* CCW loop about 0 *)
Out[6]= 0.0 + 6.28319*I                                 (* = 2 Pi I *)
```

### Contour / residue-theorem definite integration

For the classical families of **improper** and **periodic** real integrals that
complex analysis dispatches by summing residues over the poles enclosed by a
standard contour, `Integrate[f, {x, a, b}]` runs a residue-theorem method
**before** Newton-Leibniz (also reachable as `Method -> "Residue"` or
`Integrate`ContourResidue[f, {x, a, b}]`).  Each answer is
**correct-by-construction**: once a family's structural gates hold, the residue
theorem gives the exact value, so there is *no* numeric quadrature crosscheck.
The only post-hoc gate is a self-consistency check that the residue sum closed to
a scalar (no surviving `x`/`Root`) and — for the real-valued families — that its
imaginary part vanishes (a residual `Im` would betray a mis-classified pole); a
failure returns unevaluated and the Newton-Leibniz path takes over.  Under a
pinned `Method -> "Residue"` nothing takes over: the method runs alone, and a
family that declines leaves the integral unevaluated.  Not every family has a
pole: `Integrate[Exp[-x^2], {x, 0, Infinity}, Method -> "Residue"]` is
`Sqrt[Pi]/2` from the residue method itself, through the even half-line and the
pole-free shifted-rectangle (Gaussian) contour below.  Four recognizers:

- **Rational on `(-∞, ∞)`** — `f = P/Q` with `deg Q ≥ deg P + 2` and **no real
  pole**: value `= 2 π i · Σ Res` over the poles in the upper half-plane.  Under
  `PrincipalValue -> True` a **simple** real pole adds `π i · Res` and
  `deg Q = deg P + 1` is admitted as the symmetric limit at infinity, which
  subtracts `π i · lim x f(x)` (`1/(x^2 - 4)` and `x/(1 + x^2)` give `0`,
  `1/(x - I)` gives `I Pi`); a multiple real pole has no principal value.
- **Fourier / Jordan on `(-∞, ∞)`** — `f = R(x) · K` with
  `K ∈ {Cos[a x], Sin[a x], Exp[I a x]}`, `R` rational with `deg`-drop `≥ 1`,
  `a` a nonzero real: with `J = 2 π i · Σ_UHP Res[R Exp[I a x]]` (for `a > 0`),
  `∫ R Cos = Re[J]` and `∫ R Sin = Im[J]`. The bare complex-exponential kernel is
  recognised in both spellings — `Exp[I a x]` and the evaluator-normalised
  `Power[E, I a x]` — and returns `J` directly (`∫ R Exp[I a x] = J`); for
  negative `a` the lower half-plane is closed. Real-exponent `Exp[a x]` is *not*
  a Fourier kernel (it routes to the rectangular family). `Cos`/`Sin` are closed
  via `Re`/`Im` of the single decaying exponential when `R` is real on the axis;
  when it is not (`Cos[x]/(x - I)`, a complex parameter) the kernel is split into
  its two exponentials, each closed in its own half-plane, and an `Exp` integral
  with no pole in its closing half-plane is `0` (`E^(-I x)/(x - I)` gives `0`,
  `Cos[x]/(x - I)` gives `I Pi/E`).
- **Rational-in-`{Sin, Cos}` over a full period** `(0, 2π)` or `(-π, π)` — via
  `z = Exp[I x]` on the unit circle: value `= 2 π i · Σ Res` over the poles
  inside the unit disk.  The parameters may be **symbolic under assumptions**,
  including a *coupled* constraint such as `a > b > 0`: the in-disk pole is
  selected at a representative point of the assumption region (from the
  independent bounds, or `FindInstance` when a parameter is bounded only by
  another), and a higher-order parametric pole's residue is taken by the
  analytic-part derivative `Res = (1/(m-1)!) d^{m-1}[N/(lead ∏_{r≠z₀}(z-r)^{m_r})]|_{z₀}`
  — fast where a Laurent series of a symbolic radical pole is not.  E.g.
  `Integrate[1/(a + b Cos[x])^3, {x,0,2π}, Assumptions -> a > b > 0]
  = π(2a²+b²)/(a²−b²)^(5/2)`, and `1/(a + b Cos[x]) → 2π/√(a²−b²)`.  A combined
  `b Cos[x] + c Sin[x]` is handled too: if the `FindInstance` representative is
  degenerate (e.g. `b = c = 0` for `a > √(b²+c²)`, where the pole quadratic loses
  degree), the family retries at a point with every parameter nonzero — sound
  because the integral is analytic wherever no pole sits on the unit circle (a
  circle pole still returns `Integrate::idiv`).  So
  `Integrate[1/(a + b Cos[x] + c Sin[x])^2, {x,0,2π}, Assumptions -> a > √(b²+c²)]
  = 2π a/(a²−b²−c²)^(3/2)`.
- **Parametrized contour over a full period** — a *transcendental* integrand of
  the form `g(Exp[I t]) · (I c Exp[I t])` (the Jacobian of `z = c Exp[I t]`):
  the same `t → −I Log[u]` substitution leaves `G(u) = integrand/(I u)`, whose
  period integral is the contour integral `∮_{|z|=c} g = 2 π i · Σ_{|u_k|<1}
  Res[G, u_k]`.  This is the non-rational sibling of the unit-circle family,
  covering an **essential singularity** at `0`.  Every singularity inside the
  circle is **classified** before a residue is taken: after `TrigToExp` and
  `Together`, the numerator must be analytic on `ℂ∖{0}` (built from `u`,
  `1/u^k`, polynomials and `Exp`/`Sin`/`Cos`/`Sinh`/`Cosh`/`c^L` of such) and
  the denominator a polynomial in `u` times nonvanishing `E^L` factors.  Then
  the nonzero roots of that polynomial are poles (ordinary residues) and `0`
  is a pole or, when an entire-function argument carries a `1/u^k`, a possible
  essential singularity, whose residue is taken only as an exact Laurent
  coefficient: the closed modified-Bessel form for `P(u) e^{c + a u + b/u}`
  (`P` a Laurent polynomial), or else the `w^1` coefficient of `G(1/w)` —
  which is the sum of the residues at **all** finite singularities — less the
  residues of the other poles.  Anything else (a transcendental denominator,
  `Tan`/`Sec` of a Laurent polynomial, a `Log` or non-integer power of `u`)
  declines.  So `∮_{|z|=1} Exp[1/z] Sin[1/z] = 2 π i`,
  `∮_{|z|=2} z^5 Cos[1/z²] = 0`, `∮_{|z|=1} Exp[2z]/(z⁴(z−½)) =
  2 π i (16 e − 128/3)` (order-4 pole at `0` plus a simple pole at `½`),
  `∮_{|z|=1} Exp[1/z]/(z−½) = 2 π i`, `∫_0^{2π} e^{Cos x} Cos[n x] =
  2 π I_n(1)`; but `Sin[x]⁴/(1 + E^Sin[x])` on `(−π, π)` declines (the zeros of
  `1 + E^{(u−1/u)/(2i)}` accumulate at `u = 0`, which is not an isolated
  singularity; the cascade closes it by King's reflection, `3π/8`).  The
  value is genuinely complex, so only the finite-scalar (not the real) gate
  applies.  A pole on `|u| = 1` makes the period integral divergent.
- **Removable axis singularity (Fourier)** — a **simple** real-axis pole of `R`
  at which the kernel vanishes (so `f = R·K` is analytic there, e.g. `Sin[x]/x`
  at `0`) contributes a **half residue** `π i · Res`, the indented-contour value,
  giving `∫ Sin[x]/x = π`.  A *genuine* axis pole (kernel nonzero there, e.g.
  `Cos[x]/x`) makes the ordinary integral diverge and returns unevaluated —
  plain `Integrate` does not compute a principal value.  With **symbolic
  parameters** the axis half-residue and an enclosed pole may carry opposite
  signs of `I`; the `Re`/`Im` extraction uses `ComplexExpand` (parameters are
  real) so both are conjugated correctly, e.g.
  `∫ Sin[a x]/(x (x²+b²)) = (π/b²)(1 − e^{−a b})` for `a, b > 0`.
- **Multi-frequency Fourier (difference of kernels) on `(-∞, ∞)`** — `f = R(x) ·
  Σ_i C_i K[ω_i x]` with the `K` all one type (`Cos` or `Sin`), the `ω_i` of one
  sign, and `R` rational.  The sum lifts to `Σ_i C_i e^{i ω_i x}` and the single
  half-plane contour closes it; `∫ R·(Σ C_i Cos) = Re[π i Σ Res]`,
  `Σ Sin → Im`.  The point is a **difference whose pieces diverge separately** but
  whose sum is integrable because the numerator cancels the axis singularity: a
  real-axis pole of `R` is admitted only when `Limit[f, x → z₀]` is finite there
  (the cancellation has reduced the order), contributing the indented half
  residue — so `∫₀^∞ (Cos[a x] − Cos[b x])/x² = π(b − a)/2` (the `x = 0` double
  pole of `1/x²` is halved to a simple one by `Cos[a x] − Cos[b x] = O(x²)`),
  while a single `Cos[a x]/x²` (no cancellation, genuine double pole) correctly
  **declines** as divergent.
- **Log-over-quadratic on `(-∞, ∞)`** — `f = C Log[A + x²]/(E x² + D)`, `A > 0`,
  `D/E > 0`: the Feynman-parameter value `C (2π/√(D/E)) Log[√A + √(D/E)]`
  (differentiate in the log parameter `A`, integrate the resulting rational).
  The log argument is monic in `x²` with no linear term.  So
  `∫₋∞^∞ Log[x²+a²]/(x²+b²) = (2π/b) Log(a+b)` and, via the even-fold,
  `∫₀^∞ Log[1+x²]/(1+x²) = π Log 2`.  The companion **`Log[Abs[affine]]` over a
  quadratic** `∫₋∞^∞ C Log[Abs[α x+β]]/(E x²+D) = (C/E)(π/p)(Log|α| +
  ½ Log(r²+p²))`, `p=√(D/E)`, `r=−β/α` (`Log|x−r| = Re Log(x−r)`), is a dedicated
  recognizer that runs *before* the piecewise splitter — which would otherwise
  cut at `x=r` into two half-infinite pieces that do not close — so
  `∫₋∞^∞ Log|x−a|/(x²+b²) = π Log(a²+b²)/(2b)`.

On the **half-line** `(0, ∞)` a closed-form **hyperbolic-kernel table** runs
*first* (before the even-fold), covering
`∫₀^∞ C x^k {1, Sin[p x], Cos[p x]} {Sech, Csch}[q x]^n dx` for `q > 0` (and `p`
real on the trig arms): the five Gradshteyn–Ryzhik members
`Cos[p x]/Cosh[q x] → (π/2q) Sech[pπ/2q]`,
`Sin[p x]/Sinh[q x] → (π/2q) Tanh[pπ/2q]`,
`x Sin[p x]/Cosh[q x]² → (π/2q²) Csch[pπ/2q](pπ/2q Coth[pπ/2q] − 1)`,
`x/Sinh[q x] → π²/4q²`, `x²/Sinh[q x]² → π²/6q³`.  Only these exact tuples match
(other shapes decline and fall through); running first is what prevents the
Sinh/Csch members from otherwise hanging in the antiderivative search or the
symbolic-parameter keyhole path.

A one-line **half-line** add-on then covers even integrands:
`∫₀^∞ f = ½ ∫₋∞^∞ f`.  Three further recognizers handle branch-cut and
symbolic-exponent contours:

- **Keyhole / Mellin on `(0, ∞)`** — a branch power times a rational function,
  `f = x^p R(x)` with `p` non-integer (so `s = p + 1 ∉ ℤ`): value
  `= −π · Σ_k Res[ z^{s-1} R(z), z_k ] · e^{−iπs} / sin(π s)` over the poles
  `z_k` of `R`, with `z^{s-1}` on the branch `arg ∈ (0, 2π)`.  The residue is of
  the **full** integrand `z^{s-1} R(z)` — for a simple pole this equals
  `z_k^{s-1} Res(R, z_k)`, but for an order-≥2 pole it does not (a pure double
  pole has `Res(R)=0`), so poles of any order are handled by shifting `w=z−z_k`
  and expanding the analytic factor `(1+w/z_k)^{s-1}`.  The `e^{−iπs}/sin(π s)`
  prefactor is the exact reduction of the keyhole jump `1/(1 − e^{2πi s})`,
  landing a numeric `s` on an algebraic multiple of `π` (e.g.
  `∫₀^∞ x^{1/3}/(x²+1) = π/√3`, `∫₀^∞ √x/(1+x)² = π/2`).  Requires
  `0 < Re(s) < deg Q − deg P`.  The exponent may also be a **symbolic
  parameter** `a` under an interval assumption — the convergence interval is read
  off `s = a + 1` (e.g. `Integrate[x^a/(x+1)^3, {x,0,∞}, Assumptions -> -1 < a < 2]
  = π a(1−a)/(2 sin π a)`).  The denominator coefficients may be symbolic too,
  including under a *coupled* assumption that leaves them unbounded: the directly
  bounded exponent still fills the convergence gate while the (complex-conjugate)
  poles are classified at a `FindInstance` point, so `Integrate[x^a/(x²+2b x+c),
  {x,0,∞}, Assumptions -> -1 < a < 1 && c > b² && b > 0]` closes.  (A symbolic
  exponent is kept even when that representative point lands on an integer `s` —
  the generic `Csc[π s]` form is the right generic-parameter answer.)  Under
  `PrincipalValue -> True` a **simple pole on the positive axis** is admitted as a
  Cauchy PV half-residue — the indented contour averages the pole's two
  keyhole-branch values `z₀^p` (arg 0) and `z₀^p e^{2πi p}` (arg 2π) — so
  `∫₀^∞ √x/(x²−a²) dx = π/(2√a)` and `∫₀^∞ x^{1/3}/(x²−1) dx = π/(2√3)`; a
  higher-order axis pole (divergent PV) declines.
- **Keyhole with a logarithm on `(0, ∞)`** — `f = x^p (Log x)^m R(x)`, `R`
  rational, `m ≥ 1`.  Two complementary branches, by whether `x^p` jumps across
  the cut:
  - **`p` a non-negative integer** (folded in as `R' = x^p R`, so `a = 0`).  The
    keyhole contour of `(Log z)^{k+1} R(z)` (branch `arg ∈ [0,2π)`) gives, for
    each `k = 0..m`, a lower-triangular relation among `I_j = ∫₀^∞ (Log x)^j R dx`
    and the pole-residue sums `S_{k+1} = Σ_l Res[(Log z)^{k+1} R, z_l]`; solving
    it upward from `I_0` yields the requested `I_m` **entirely from residues**,
    no auxiliary quadrature.  E.g. `∫₀^∞ Log[x]/(1+x⁶) = −√3 π²/18`,
    `∫₀^∞ (Log x)²/(x²+x+1) = 16 π³/(81√3)`, `∫₀^∞ Log[x]/(1+x⁴) = −√2 π²/16`.
  - **`p` non-integer** (so `z^p` itself jumps, `1 − e^{2πi p} ≠ 0`).  The
    keyhole of `z^p (Log z)^m R(z)` gives the lower-triangular system
    `(1 − e^{2πi p}) I_k = 2πi T_k + e^{2πi p} Σ_{j<k} C(k,j) (2πi)^{k−j} I_j`,
    with `T_k = Σ_l Res[z^p (Log z)^k R, z_l]` on the branch; the `k=0` row is
    the plain keyhole/Mellin value.  E.g.
    `∫₀^∞ √x Log[x]/(x²+1)² = π(π−4)/(8√2)`.
  A simple pole uses the direct `z_l^p (Log z_l)^{k} Res(R, z_l)`; an order-≥2
  pole the shifted form.  Because the pole-residue sums carry the keyhole
  logarithm `Log z_l = Log|z_l| + i·arg z_l` evaluated at the (algebraic) poles,
  the closed form collapses only because `Arg` reduces exactly on roots of unity
  (`Arg[(-1)^{1/6}] = π/6`); a numeric `p`/`m` lands on an algebraic multiple of
  `π^{m+1}`.  A **simple pole on the branch cut `(0, ∞)`** (integer-`p` branch)
  enters as a Cauchy principal value: the contour indents around it above and
  below, so it contributes the *average* of its two keyhole-branch residues,
  `½ Res(R, z₀)[(Log z₀)^k + (Log z₀ + 2πi)^k]`.  A branch-point pole at `z₀ = 1`
  carrying the `Log` factor is **removable** (`Log 1 = 0` cancels it) and is
  admitted with no option — `∫₀^∞ Log[x]/(x³−1) = 4π²/27` (the integrand is in
  fact continuous at `x = 1`).  A genuine axis pole (`z₀ ≠ 1`) needs
  `PrincipalValue -> True` and then returns the principal value, e.g.
  `∫₀^∞ Log[x]/(x²−4) dx = π²/8`; a higher-order axis pole (divergent PV) declines.
  Under a symbolic parameter the keyhole close skips `ComplexExpand` (which
  balloons on the symbolic pole through the `(Log z)^m` powers and sends
  `Simplify` into exponential matcher backtracking) and takes the plain
  `Simplify` under the assumptions instead.
- **Pure rational principal value on `(0, ∞)`** — the same `m = 0` keyhole, under
  `PrincipalValue -> True`, closes a rational `R(x)` with a simple positive-axis
  pole: `Integrate[1/(x³−a³), {x,0,∞}, PrincipalValue -> True, Assumptions ->
  a>0] = −π/(3√3 a²)`, `∫₀^∞ x²/(x⁴−a⁴) = π/(4a)`.  It runs before the even-fold,
  so the even members route to the keyhole rather than the rational family's
  divergence preemption.  A scaled positive-axis pole (`z₀ = b ≠ 1`) is handled
  too: the `(1 + e^{2πip})` branch average can leave a spurious imaginary part that
  `Simplify` does not discharge for symbolic `b`, so a real-integrand on-axis PV is
  projected onto its (provably real) real part — `∫₀^∞ x^(a−1)/(x²−b²) PV =
  −(π/(2b^{2−a})) Cot[πa/2]`.
- **Whole-line oscillatory principal value** — `Integrate[R(x){Cos,Sin,Exp[I a x]},
  {x,−∞,∞}, PrincipalValue -> True]` with `R` rational and a **simple genuine**
  pole on the real axis.  Closing in the half-plane Jordan's lemma selects (`a > 0`
  upper, `a < 0` lower), the axis pole contributes the indented half-residue
  `±iπ·Res` oriented by the closure: `∫ Exp[I a x]/(x−b) dx = iπ e^{iab}`,
  `∫ Exp[I a x]/(x²−b²) = −π Sin[ab]/b`, `∫ x Exp[I a x]/(x²−b²) = iπ Cos[ab]`;
  `R·Cos`/`R·Sin` take the real/imaginary part (`R` real on the axis), and the
  even members fold to the half-line — `∫₀^∞ Cos[a x]/(x²−b²) PV = −π Sin[ab]/(2b)`,
  `∫₀^∞ x Sin[a x]/(x²−b²) PV = π Cos[ab]/2`.  A removable pole mixed with a genuine
  PV pole declines (the Re/Im split is unreliable there), as does a double axis pole
  (divergent PV).
- **Log-weighted Mellin on `(0, ∞)`** — `Integrate[x^(c−1) Log[x]^k/(1 ∓ x^d), {x,
  0,∞}]`, `k ≥ 1`: the `k`-th derivative in the Mellin exponent of the base value
  (`(π/d)Cot[cπ/d]` for `1 − x^d`, taken as a principal value; `(π/d)Csc[cπ/d]` for
  the convergent `1 + x^d`), evaluated at `s = c` — `∫₀^∞ Log[x] x^(a−1)/(x+1) =
  −π² Csc[πa] Cot[πa]`, `∫₀^∞ Log[x]² x^(a−1)/(x+1) = π³ Csc[πa]³ (1 + Cos[πa]²)`,
  `∫₀^∞ Log[x] x^(a−1)/(x−1) PV = π² Csc[πa]²`.  The strip `0 < c < d` is proved
  against the assumptions.
- **Finite interval `(-1, 1)` with the Chebyshev weight** — `Integrate[R(x) /
  Sqrt[1 - x^2], {x, -1, 1}]`, `R` rational: `x = Cos[t]` maps it to
  `(1/2) ∫₀^{2π} R(Cos t) dt`, evaluated by the unit-circle family.  It runs in
  the residue stage, *before* Newton–Leibniz, so it also pre-empts the FTC
  branch's wrong-sign antiderivative — `∫₋₁¹ dx/((1+x²)√(1−x²)) = π/√2` (FTC
  alone returned `−π/√2`), `∫₋₁¹ dx/√(1−x²) = π`.
- **Mellin–Barnes / Bromwich vertical line** — `Integrate[F(s) x^{-s}, {s, c−i∞,
  c+i∞}]` with `F(s) = const · Γ(A + B s)` (`B > 0`): the inverse-Mellin contour,
  closed to the left, equals `2πi · Σ_k Res` over the Γ-pole ladder `s = −(A+k)/B`
  (`Res[Γ(A+Bs)] = (1/B)(−1)^k/k!`); the residue series closes to the transform's
  closed form — `∫ Γ(s) x^{−s} ds = 2πi e^{−x}` (Case 11, formerly a silent `0`),
  `∫ Γ(2s) x^{−s} ds = iπ e^{−√x}`.  The endpoint `c ± i∞` is recognised as a
  directed infinity (it no longer collapses to a real `∞`); the orientation sets
  the sign, and a non-Mellin–Barnes integrand or a non-closing series declines.
- **Sector on `(0, ∞)`** — `f = C x^m/(c + x^n)` with the exponents `m`, `n`
  possibly **symbolic parameters**: the wedge of angle `2π/n` gives
  `C (π/n) c^{s/n − 1} csc(π s/n)`, `s = m + 1`, under `c > 0`, `n > 0`,
  `0 < s < n` (proved over the assumed region).  This is the one family admitting
  a symbolic `n` (the keyhole cannot enumerate `n` poles), powering
  `Integrate[1/(1 + x^n), {x, 0, ∞}, Assumptions -> n > 1] = (π/n) csc(π/n)` and
  `Integrate[x^{2m}/(1 + x^{2n}), …] = (π/(2n)) csc(π(2m+1)/(2n))` (state the
  convergence as `n ≥ m + 1` — `Refine` does not take the integer step
  `n > m ∧ ℤ ⟹ n ≥ m + 1`).
- **Generalized Beta on `(0, ∞)`** — `C x^a (x + b)^{−c}` with a NON-integer `c`
  (a branch point at `−b` the rational Mellin engine cannot take): `x = b t`
  gives `C b^{a+1−c} B(a+1, c−a−1) = C b^{a+1−c} Γ(a+1) Γ(c−a−1)/Γ(c)`, under
  `b > 0`, `a + 1 > 0`, `c − a − 1 > 0`.  So
  `Integrate[x^a/(x+b)^c, {x, 0, ∞}, Assumptions -> b>0 && c>a+1 && a>-1] =
  b^{a+1−c} Γ(a+1) Γ(c−a−1)/Γ(c)`.
- **Mellin after a power substitution on `(0, ∞)`** — `C x^{μ−1} G(κ x^ν)` with
  `G ∈ {Exp, Sin, Cos}` and `ν` a positive integer.  `u = x^ν` turns it into
  `(C/ν)` times the Mellin transform of `G` at `s = μ/ν` — the
  sector/wedge contour: `Exp[−c u] → Γ(s) c^{−s}` (`Re s > 0`),
  `Sin[k u] → Γ(s) k^{−s} Sin[π s/2]`, `Cos[k u] → Γ(s) k^{−s} Cos[π s/2]`
  (`0 < Re s < 1`).  The Gamma / generalized-Fresnel family:
  `∫₀^∞ x^{s−1} e^{−a x²} = ½ a^{−s/2} Γ(s/2)` (state `s > 0`, not `Re[s] > 0`),
  `∫₀^∞ x^p Sin[x²] = ½ Γ((p+1)/2) Sin[π(p+1)/4]`, `∫₀^∞ Sin[x³] = Γ(4/3)/2`.
- **Rectangular / quasi-periodic on `(-∞, ∞)`** — reduced to the half-line core
  by the exact substitution `w = Exp[x]`
  (`∫_{-∞}^∞ f dx = ∫₀^∞ f(Log w)/w dw`).  Two shapes close: `f = Exp[c x] R(Exp[x])`
  (period `2πi`) becomes the branch-power Mellin integrand `w^{c-1} R(w)`, so
  `Integrate[Exp[a x]/(Exp[x]+1), {x, -∞, ∞}, Assumptions -> 0 < a < 1] = π csc(π a)`;
  and `f = x^k/Sinh x` and its hyperbolic relatives — the `Sinh`/`Cosh`/… of
  `Log w` rationalise under `TrigToExp` (`Sinh[Log w] = (w − 1/w)/2`) while a
  polynomial `x^k` factor becomes `(Log w)^k`, handing the **keyhole-log** family
  the integrand `(Log w)^k R(w)` with its removable `w = 1` (i.e. `x = 0`) pole —
  `∫_{-∞}^∞ x/Sinh[x] dx = π²/2`.
- **Gaussian / shifted rectangle on `(-∞, ∞)`** — an *entire* integrand
  `E^(A x² + B x + C)` times a Fourier/exponential kernel, `Re A < 0`.  `e^{A z²}`
  is entire, so the line of integration shifts freely (a rectangle enclosing no
  poles) — the pole-free degenerate case of the rectangular contour.  `TrigToExp`
  turns any `Cos`/`Sin`/`Cosh`/`Sinh` kernel into a sum of `E^(linear)`, so the
  integrand becomes `Σ_i C_i E^(A x² + B_i x + D_i)` and each Gaussian closes by
  completing the square, `∫_{-∞}^∞ e^{A x² + B x + D} dx = √(−π/A)·e^{D − B²/(4A)}`:
  `∫_{-∞}^∞ e^{−x²} Cos[2 a x] dx = √π e^{−a²}`.  The leading coefficient's sign is
  verified over the whole assumption region — by `Refine[A < 0, assumptions]`, so
  a *symbolic* coefficient such as `A = −a` under `a > 0` is admitted (the plain
  interval test saw the compound `−a` as unbounded), while a positive one (a
  divergent integral) declines.  With a symbolic `A` and a trig kernel the result
  carries the parameters: `∫_{-∞}^∞ e^{−a x²} Cos[b x] dx = √(π/a) e^{−b²/(4a)}`
  (`a > 0`), and the even half-line form is half of it.  Not a residue
  computation (no poles), but the standard contour route for the family.
- **Periodic-strip (hyperbolic) rectangle on `(-∞, ∞)`** — `N(x)/Cosh[b x]^n`,
  integer `n ≥ 1`.  The quasi-period `Cosh[b(x + iπ/b)] = −Cosh[b x]` folds the
  infinite ladder of (order-`n`) poles into the single enclosed pole at
  `x = iπ/(2b)`: `∫_{-∞}^∞ e^{α x}/Cosh[b x] dx = (π/b) Sec[α π/(2b)]` for
  `|Re α| < Re b`.  `TrigToExp` turns a `Cosh`/`Sinh`/`Exp` numerator into a sum of
  such terms, so `∫ e^{a x}/Cosh[π x] = Sec[a/2]`,
  `∫ Cosh[a x]/Cosh[b x] = (π/b) Sec[πa/(2b)]`, and
  `∫ e^{i a x}/Cosh[b x] = (π/b) Sech[πa/(2b)]`.  For `n ≥ 2` the per-term value is
  the Gamma reflection of the Mellin-Barnes integral (equivalently the order-`n`
  residue of the fold), `2^{n−1}/(b (n−1)!)·R(w)·∏(w)`, `w = α/(2b)`, with
  `R = π/Cos[πw]`, `∏_{j=0}^{m−1}((j+½)²−w²)` for odd `n = 2m+1` and
  `R = πw/Sin[πw]`, `∏_{j=1}^{m−1}(j²−w²)` for even `n = 2m`; the convergence gate
  widens to `|Re α| < n Re b`.  So the double pole
  `∫_{-∞}^∞ Cos[a x]/Cosh[b x]² dx = π a Csch[πa/(2b)]/b²`, the triple pole
  `Cos[a x]/Cosh[b x]³ → π(a²+b²) Sech[πa/(2b)]/(2b³)`, and the `Sin`/`Sinh`
  numerators give a correct (unsimplified) `Csc`-sum.  Handles the symbolic
  non-integer `b` the `Exp[x]` rectangular reduction cannot rationalise.  A common
  positive scale on `x` in the hyperbolic arguments is normalised first
  (`Sinh[a x] → Sinh[x]`), so `∫₀^∞ x/Sinh[a x] = π²/(4a²)`.

**Assumptions and symbolic parameters.**  An `Integrate[f, {x, a, b},
Assumptions -> …]` option lets the residue families evaluate integrals whose
parameters are symbolic (`a > 0`, `0 < a < 1`, `n > 1`, …).  The recognizers
classify a parameter-dependent pole or kernel frequency by reading its sign at a
single generic point of the region the assumptions pin (a sign-consistent
instantiation), while the residue arithmetic stays fully symbolic — so the
closed form is still **correct by construction, with no numeric crosscheck**.
Convergence/applicability gates (`n > m + 1`, `0 < s < deg`-drop, `c > 0`) are
verified against the assumption-**guaranteed** interval bounds, not the sample
point, so an under-constrained problem (e.g. only `n > 0` for the sector family)
is refused rather than guessed; a parameter the assumptions leave two-sided
unbounded is likewise refused.  A sign gate that an interval cannot settle (a
compound coefficient like `−a`, or the open bound `a > 0` whose recorded lower
end is `0`) is proved instead by `Refine[… , assumptions]` — so the Gaussian's
`Re A < 0` admits `A = −a` under `a > 0`.  Radical pole locations are
`PowerExpand`-cleaned under all-positive parameters (`Sqrt[-4 a²] → 2 I a`) and
the closed form of a two-conjugate-pair rational is further collapsed with a
positivity-aware `PowerExpand`/`Refine` pass (`Sqrt[(a+b)²(a−b)²] → (a+b)(a−b)`),
so `∫₀^∞ 1/((x²+a²)(x²+b²)) = π/(2 a b (a+b))` rather than a nested-surd surface.
Real/imaginary parts of a Fourier contour value are taken with
`ComplexExpand[Re/Im[·]]` (parameters are real), which conjugates both `+I` and a
stored `−I` atom correctly.  *Not yet simplified* (a `Simplify`/`Refine` gap, not
a residue-method one): a keyhole-log answer with a symbolic positive parameter can
retain `Arg[I a]` (e.g. `∫₀^∞ Log[x]/(x²+a²)`, value `π Log[a]/(2a)`) or a
`(1 − E^(2 I π a))` factor.

**A deliberate decline.**  `∫₀^∞ ArcTan[a x]/(x (1 + b² x²)) dx = (π/2) Log[1 + a/b]`
returns unevaluated under `Method -> "Residue"`.  The integrand has a **branch
cut** (`ArcTan`), not isolated poles; its value is reached by parametric
differentiation (Feynman — `∂_a I = ∫₀^∞ dx/((1 + a²x²)(1 + b²x²)) = π/(2(a+b))`,
then integrate in `a`), which is not the residue theorem.  No Feynman engine is
wired onto the residue path, so this is an honest decline rather than a
misclassification.

```
In[0a]:= Integrate[Cos[k x]/(x^2 + a^2), {x, -Infinity, Infinity},
           Assumptions -> {a > 0, k > 0}]
Out[0a]= (Pi E^(-a k))/a

In[0b]:= Integrate[x^(1/3)/(x^2 + 1), {x, 0, Infinity}]     (* keyhole/Mellin *)
Out[0b]= Pi/Sqrt[3]

In[0c]:= Integrate[1/(1 + x^n), {x, 0, Infinity}, Assumptions -> n > 1]  (* sector *)
Out[0c]= (Pi Csc[Pi/n])/n

In[0d]:= Integrate[Exp[a x]/(Exp[x] + 1), {x, -Infinity, Infinity},
           Assumptions -> 0 < a < 1]                         (* rectangular *)
Out[0d]= Pi Csc[Pi a]

In[1]:= Integrate[1/(1 + x^4), {x, -Infinity, Infinity}]
Out[1]= Pi/Sqrt[2]

In[2]:= Integrate[1/(1 + x^2)^2, {x, -Infinity, Infinity}]   (* order-2 pole *)
Out[2]= 1/2 Pi

In[3]:= Integrate[Cos[x]/(1 + x^2), {x, -Infinity, Infinity}]
Out[3]= Pi/E

In[4]:= Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]
Out[4]= (2 Pi)/Sqrt[3]

In[5]:= Integrate[Sin[x]/x, {x, -Infinity, Infinity}]        (* principal value *)
Out[5]= Pi

In[6]:= Integrate[1/(1 + x^4), {x, 0, Infinity}]             (* even half-line *)
Out[6]= Pi/(2 Sqrt[2])
```

The residue sums are closed with `RootReduce` (algebraic families) or the
`Conjugate` identities for `Re[J]`/`Im[J]` (the Fourier family); a value that
still contains an unreduced `Root`, or a surviving imaginary part, is treated as
a mis-fire and returned unevaluated.  Negative controls such as
`Integrate[1/(1 + x^3), {x, -Infinity, Infinity}]` and
`Integrate[1/(x^2 - 1), {x, -Infinity, Infinity}, Method -> "Residue"]`
(genuine real-axis poles),
`Integrate[Cos[x]/x, {x, -Infinity, Infinity}, Method -> "Residue"]`
(genuine axis pole, kernel nonzero),
`Integrate[1/Sqrt[1 + x^4], {x, -Infinity, Infinity}]` (branch point, not
rational), and `Integrate[1/(2 + Cos[x]), {x, 0, Pi}]` (not a full period) all
stay unevaluated.  The keyhole/Mellin, keyhole-with-log (integer *and*
non-integer power, including a **principal-value** pole on the positive axis),
Chebyshev-weight, Mellin–Barnes, sector, rectangular/hyperbolic and
Gaussian/shifted-rectangle families described above extend the reach to
branch-cut, log-weighted, principal-value, Gaussian and symbolic-exponent
contours.  A few integrands remain **deliberate, documented declines** (returned
unevaluated, never a forced or wrong value): `∫₀^∞ Log[x]/Cosh[x] dx` — its value
is the Mellin transform of `sech` differentiated at `s = 1`, a Dirichlet-beta
derivative (a `Γ(1/4)`-level constant), not a residue sum, and the `w = Exp[x]`
reduction fails because `Log x` becomes `Log[Log w]`; and the Hankel-type
`∫₁^{-∞} eˣ x^{-s} dx`, whose contour is ambiguous / divergent in the ordinary
sense.

**Output simplification.**  Every family's value is finally passed, once, through
a sound assumption-aware cleanup: `Refine` collapses `Sqrt[a²]→a`, `Abs[a]→a`,
`Arg[pos]→0`, `Arg[neg]→π` **only** where the assumptions prove the sign (never the
unsound `PowerExpand`), a plain `Simplify` combines the terms, and — on a small,
radical- and trig-free elementary rational-log form carrying a cancelling imaginary
unit — a bounded `FullSimplify` finisher lands the real closed form.  The result
replaces the raw form only when strictly smaller, so a legitimately-messy value
(an `Arg[I a]` that `Refine` cannot reduce; a mixed-sign radical whose sign is not
assumed; an already-clean `Sec` form) is never enlarged or corrupted.  This is what
turns the principal-value `∫₀^∞ Log[x]/(x²−a²) dx` (`a > 0`) from a large
`Arg`/`Abs`/`(a⁴)^{1/4}` expression into the clean `π²/(4a)`.

The `Integrate`` package also exposes the lower-level helpers
`Integrate`HermiteReduce`, `Integrate`IntegratePolynomial`,
`Integrate`BronsteinRational` (the explicit form),
`Integrate`IntRationalLogPart` (Phase 2's LRT computation),
`Integrate`RischTranscendental` (recursive transcendental Risch), `Integrate`LinearRadicals`
(linear-radical substitution), `Integrate`QuadraticRadicals`
(quadratic-radical Euler substitution), `Integrate`LinearRatioRadicals`
(linear-fractional / Möbius radical substitution), `Integrate`Weierstrass`
(continuous `Tan[x/2]` / `Tanh[x/2]` substitution), `Integrate`CRCTable`
(table lookup), `Integrate`Undefined` (unknown-function integration,
Roach §1.7), and the unit-test helpers `Integrate`Helpers`Content`,
`...`Primitive`, `...`Monic`, `...`LeadingCoefficient`,
`...`SquareFree`, `...`ExtractConstants`, `...`ApartList`.  All are
`Protected`.

#### Parameters of undetermined sign (v0.6539)

In symbolic-parameter mode every half-plane and closure decision is read off one
point of the assumed region. A real parameter whose sign the assumptions leave
open (`Element[xi, Reals]`, `a != 0 && Element[a, Reals]`, an interval
straddling 0) can flip a closure, so the region is cut into the sign orthants of
those parameters (up to three). In each nonempty orthant two generic points are
classified afresh and the value re-derived; the original closed form is kept
when it agrees everywhere, otherwise the answer is the `Piecewise` of the
per-orthant forms, with conditions minimised over the sign cube. A boundary
`p = 0` is integrated as its own integral; one that does not close is cut out by
`ConditionalExpression[..., p != 0]`. An orthant whose emptiness cannot be
decided (FindInstance, then its real relaxation), or in which no family closes,
withdraws the value.

```
Integrate[E^(I x xi)/(a^2 + x^2), {x, -Infinity, Infinity},
  Assumptions -> Re[a] > 0 && Element[xi, Reals]]
  (* Piecewise[{{Pi/(a E^(a xi)), xi > 0}, {E^(a xi) Pi/a, xi < 0}}, Pi/a] *)
Integrate[x E^(I x xi)/(a^2 + x^2), {x, -Infinity, Infinity},
  Assumptions -> Re[a] > 0 && Element[xi, Reals]]
  (* ConditionalExpression[Piecewise[{{I Pi/E^(a xi), xi > 0}}, -I E^(a xi) Pi], xi != 0] *)
```

#### Critical values of a parameter (unreleased: residue and PMT fixes)

The pole labels the families classify at the representative point stay valid
only while no two poles meet. The roots of the square-free pole polynomial
`Q(x; p)` move continuously and stay distinct on every parameter interval free of
the real zeros of `disc_x(Q) lc_x(Q)` (and of `Q(0; p)` on the half-line, where
a pole can cross the cut's endpoint). Those zeros cut each parameter's assumed
interval into pieces; the value is re-derived at two points of every piece. If
every piece agrees, the closed form stands. With one parameter, a disagreement
gives the `Piecewise` of the per-piece forms, and each critical value is
integrated as its own integral. A piece on which the integral diverges is cut out
by `ConditionalExpression`, as is a critical value whose integral does not close.
With several parameters, a disagreement on the slice through the representative
point withdraws the value. Only rational pole polynomials of degree up to 12 are
cut this way.

```
Integrate[x^2/(x^4 + (1 - 2 a) x^2 + a^2), {x, -Infinity, Infinity},
  Assumptions -> a > 0, Method -> "Residue"]
  (* Piecewise[{{form1, a < 1/4}, {Pi, a == 1/4}}, form2], Pi on every piece;
     was form2 everywhere, -4.44 at a = 1/8 *)
Integrate[1/(x^2 + a - 1), {x, -Infinity, Infinity}, Assumptions -> a > 0,
  Method -> "Residue"]
  (* ConditionalExpression[(I Pi)/Sqrt[1 - a], a > 1] *)
```

#### Certified pole classification (defint review, 2026-12-30)

A pole's side of the contour (upper half-plane, inside the unit circle) and the
sign of a kernel frequency used to be read at **one** sample point of the
assumed region.  That is not a proof: the region `Element[q, Reals] && q^2 != 1`
is disconnected, and the pole `z = q` of `1/(1 - 2 q Cos[x] + q^2)` crosses
`|z| = 1` at `q = ±1`, so the value read near `q = 0` came back for `|q| > 1`
too (`2 Pi/(q^2 - 1)`, negative for `|q| < 1`); and the radical label
`Sqrt[-a^2]` of a root of `x^2 + a^2` is `I a` or `-I a` depending on the sign
of `Im a`, so a real sample said nothing about `Re[a] > 0`.

Now every parametric decision a family makes (half-plane, unit circle, on the
contour, frequency sign) is logged as the predicate it asserts, and the value
stands only when the whole log is certified over the region:

- **by the predicate itself**: `Refine` proves it, or `Reduce` finds no point of
  the region where it fails;
- **by continuity**, for the crossing decisions of a real pole polynomial with
  real parameters on a connected region (a box, a polyhedron, or an epigraph
  `a > g(b, c)` of a continuous `g`): a pole reaches the real axis only by
  meeting its conjugate, and a pole of a trigonometric integrand reaches
  `|z| = 1` only by meeting its reflection `1/conj(z)`, so when the discriminant
  (times the leading coefficient, on the line) has no zero in the region, no
  decision can change;
- **for complex parameters**, written as real and imaginary parts: no pole lies
  on the contour anywhere in the connected region, and each pole label is
  continuous there (a radicand with positive real part; a denominator that
  vanishes only on a set of codimension 2).

A real parameter is one the assumptions make real: `Element[p, Reals]`, or an
order relation in which it occurs outside `Re`/`Im`/`Abs`/`Arg`.  In
symbolic-parameter mode the poles are taken from the factorisation over `Q(I)`
when Solve's labels are radicals, so `x^2 + a^2` has the analytic poles `±I a`.
A log that cannot be certified withdraws the value; the answer is then built
piece by piece, each piece certified on its own, along the critical values of a
single real parameter (critical points that carry the neighbouring closed form
are merged into it, and pieces where the integral diverges are cut out with
`ConditionalExpression`), or else over the sign orthants of the real parameters.
Under a complex instantiation only a certified family may answer.

```
Integrate[1/(1 - 2 q Cos[x] + q^2), {x, 0, 2 Pi},
  Assumptions -> Element[q, Reals] && q^2 != 1]
  (* Piecewise[{{(2 Pi)/(-1 + q^2), q < -1 || q > 1}}, -(2 Pi)/(-1 + q^2)] *)
Integrate[1/(x^2 + a^2), {x, -Infinity, Infinity}, Assumptions -> Re[a] > 0]
  (* Pi/a; was I Pi/Sqrt[-a^2], wrong for Im a > 0 *)
Integrate[1/((x^2 + 1) (x - a)), {x, -Infinity, Infinity}, Assumptions -> Im[a] > 0]
  (* -(Pi/(I + a)) *)
Integrate[1/(a + Cos[x]), {x, 0, 2 Pi}, Assumptions -> Element[a, Reals] && a^2 != 1]
  (* ConditionalExpression[Piecewise[...], a < -1 || a > 1] *)
Integrate[1/(a + b Sin[x]), {x, 0, 2 Pi}, Assumptions -> a > 0 && Abs[b] < a,
  Method -> "Residue"]
  (* unevaluated: with b complex the labels jump as b crosses the real axis;
     the old 2 I Pi/Sqrt[b^2 - a^2] had the wrong sign at b = 1/2 - I/10 *)
```

#### Symbolic radical poles and generic instantiation points (v0.6541)

- `Residue[P[z]/Q[z], {z, z0}]` with `P`, `Q` entire in `z` (polynomials and
  `Exp`/`Sin`/`Cos`/`Sinh`/`Cosh` of polynomials, so `R(z) E^(I a z)`) uses
  `P(z0)/Q'(z0)` at a simple zero of `Q`. The series engine could not see a
  pole at a nested-radical `z0` whose denominator does not simplify to 0 there,
  and returned 0, so every Fourier integral over a quartic such as
  `c^2 + (b^2 + x^2)^2` was 0.
- A pole location is `PowerExpand`-cleaned only when the cleaned form is the
  same point at the instantiation and at two scaled copies of it.
- In the coupled (FindInstance) mode, the representative point is moved off
  FindInstance's simple values to a generic nearby point that still satisfies
  the assumptions: at `a = b = 1` the poles of
  `Log[x]/((1 + x^2)(a^2 + b^2 x^2))` coincide. A parameter the assumptions never
  mention leaves the region unconstrained, so the mode declines.

### Integrate`Trager

`Integrate[f, x, Method -> "Trager"]` (and the method symbol `Integrate\`Trager[f, x]`)
integrates `f`, an algebraic function of `x` over Qbar. The full statement of the
scope, and what lies outside it, is under "Scope: Trager's algorithm over Qbar(x)"
below; in short:
- one radical `r(x)^(1/n)`, `r` in Q(x), is the core case (the radical engine,
  Trager's simple radical extensions);
- several radicals (a Kummer split by radical class, else one compositum curve),
  nested radicals (Unnest, then a general plane curve) and arbitrary plane curves
  `F(x, y) = 0` (`Trager\`TragerIntegrateCurve`) go to the general engine;
- the constants may be I, radicals of rationals, nested and complex radicals, Root
  and AlgebraicNumber objects (see the constants section below for what is still
  open there);
- symbolic parameters (`Sqrt[x^3 + a]`) are decided over Q(a, ...), with the
  "implementation incomplete" sites listed under "Outside the claim";
- the real root `Surd[u, n]` is accepted (unreleased: fix C12, see below).

Several powers of one
radicand are merged: `Sqrt[x]` and `x^(1/3)` are powers of `x^(1/6)`. An
integrand with no radical (a rational function, over Q or over a number field
`Q(Sqrt[2], ...)`) is integrated as a rational function and verified (v0.6094);
it used to decline. When `f = x^(k-1) g(x^k)` syntactically (k = 2..6), `g` is
integrated in `u` and `G(x^k)/k` returned (v0.6095) -- an exact identity, valid for
all complex x, that lowers the radical's degree or merges what looked like several
radicals into one (ParallelMixedTower applies the same pre-pass). The same holds after a
shift (unreleased: fix C03): when a radicand `R` of degree `n` becomes a polynomial in
`x^k` under `x -> x - c`, `c = R_(n-1)/(n R_n)`, the integrand is reduced in
`u = (x + c)^k` and the radicands of the answer are expanded back
(`((x + 1)^2 + 1)^(1/13)/(x + 1)` is `(u + 1)^(1/13)/(2 u)`, a rational curve, where
`Y^13 = (x + 1)^2 + 1` has genus 6). Every answer must satisfy
`PossibleZeroQ[D[F, x] - f, Assumptions -> Element[x, Complexes]]` (v0.6093).

**The algebraic part: the lazy Hermite reduction (v0.7309).** On the general-curve
engine the algebraic part normally comes from Hermite reduction on the integral basis
(van Hoeij's over Q and number fields, Round 2 over Q(params)). With
`Method -> {"Trager", "AlgebraicPart" -> "BronsteinLazy"}` (or
`Trager\`TragerIntegrateCurve[f, {F, y}, x, "Trager", "AlgebraicPart" -> "BronsteinLazy"]`)
it comes from Bronstein's lazy Hermite reduction (INRIA RR-3562, 1998;
`src/internal/trager/LazyHermite.m`), which works on a *suitable* basis instead:
- the basis consists of integral elements whose derivation denominator is squarefree;
- it starts from the power basis and is made suitable by adjoining F_i* w_i' (RR-3562 §3);
- it is extended by one integral element only where a Hermite step's linear system is
  singular. The element comes from a kernel vector modulo a factor G of the pole (RR-3562
  Lemma 6), by linear algebra over F[z]/(G), never in a residue field.

When the remainder is zero the integral is algebraic and the integral basis is never
built. A nonzero remainder proves nothing (Chen, Du and Kauers 2021, Example 3), so the
integral-basis route then runs as usual, at the cost of the lazy attempt. Over Q and
number fields the integral basis is cheap and stays the default. Over number fields the
setting has no effect: the route needs Q or Q(params) and keeps the integral basis
there. End to end on benchmark 276 (both settings verified on all 44 curves), the
lazy route pays on curves with symbolic parameters and singular points of high
degree:
- a tacnode at the roots of `x^k - a` takes 2.9 / 7.2 / 17.4 / 42.9 s with the
  integral basis for k = 8 / 12 / 16 / 20, against 0.8 / 1.3 / 1.9 / 2.8 s;
- a high degree in y gains nothing. On `y^9` over `x^4 - a` the time is 31.3 s against
  30.0 s, because 23 s of it is spent writing the integrand in the function field (the
  division by F_y), which both routes pay;
- over Q such curves run up to 2x slower lazily, which is why the setting is opt-in.

**The real root `Surd[u, n]` (unreleased: fix C12).** `Surd[u, n]` of x is taken as the
principal radical `u^(1/n)`. That is the same element of the function field, and the
algorithm chooses no branch, so an answer written in y holds for the real branch too. The
answer is mapped back to `Surd` (`(k u)^r -> k^r Surd[u, n]^(r n)`, k a positive rational),
and is returned only when three checks pass:
- the mapping is complete;
- it checks exactly (`PossibleZeroQ`);
- it checks numerically on the real line with Surd's values, where u < 0 as well as u > 0.

For example, `Integrate[1/(x Surd[x^3 + 1, 3]), x, Method -> "Trager"]` gives an `ArcTan`
and a `Log` in `Surd[1 + x^3, 3]`. A certificate holds for the same function field, so
`1/((x - 2) Surd[x^3 + 1, 3])` is `Integrate::nonelem`. The Automatic cascade does not route
Surd to Trager (its gate admits Power radicals only), so there such an integrand stays
unevaluated unless an earlier stage answers it.

**Definite integrals (unreleased: fix C17).** `Integrate[f, {x, a, b}, Method -> "Trager"]`
(or `"TragerKauers"`) is Newton-Leibniz on Trager's antiderivative F. F is exact on the
curve, but its ArcTan and Log terms can jump on the real line, at a pole of an ArcTan's
argument or where a logarithm's argument crosses the negative axis. When the driver's
NIntegrate cross-check refuses `F(b) - F(a)`, those jumps are taken out:
- they are located numerically, by a grid and bisection on each piece between the poles of
  f and the cuts of F;
- each is valued exactly as `c Pi k`, for a term `c h(x)` and a Gaussian integer k;
- a RootSum term is written out over its Root objects first;
- the corrected value must pass the same cross-check.

The poles of an integrand with `Surd` are located on the principal reading, which has the
same zero set, so a branch point of a Surd is a breakpoint. There each one-sided limit of F
is taken on the radical that equals Surd on that side: `u^(1/n)` or `-(-u)^(1/n)`.

`Integrate[x^(1/3)/(1 + x^2), {x, -1, 1}, Method -> "Trager"]` is a complex closed form,
`0.84048913775570440588 + 0.48525662993421239033 I`, equal to NIntegrate to 30 digits. The
value is complex because x^(1/3) is the principal root, complex for x < 0. With `Surd[x, 3]`
the value is real.

**Across branch points of the integrand (unreleased: R4-B04).** The jump correction above
now runs for every method, not only a pinned Trager. A branch point of f is a real zero or
pole of a radicand of f, nested radicands included. There the principal branches of f's
radicals change: `Sqrt[x] Sqrt[x - 1]` is real on (-3, 0), imaginary on (0, 1) and real on
(1, 3). The integral is the sum over the pieces between branch points of `F(p_{i+1}-) - F(p_i+)`,
complex parts included. When the cross-check refuses `F(b) - F(a)`, the driver:
- ends the jump scan's pieces at the branch points as well;
- takes `F(p+) - F(p-)` out at each branch point that is not already a breakpoint, from
  exact one-sided values computed node by node (`nl_side_value`), not by the Limit engine.
  Arithmetic is continuous. A fractional power `u^r` takes `U^r` when u tends to `U` off the
  negative axis or from `Im u >= 0`, and `(-U)^r (-1)^(-r)` from `Im u < 0`; the side is read
  off u at `p +- 10^-120` to 250 digits. `Log`, `ArcTan`, `ArcCot`, `ArcTanh`, `ArcCoth` and
  `ArcTan[u, v]` take the one of finitely many exact candidates (`h(U)` plus or minus the
  quantum of the jump across their cut, or their values at infinity) that the node matches
  to 1e-12 at that point. Any other head, or no matching candidate, is a refusal.

  At an interior cut breakpoint that is also a branch point, the telescoping takes these
  one-sided values before it calls the Limit engine.
- splits the NIntegrate cross-check at the poles, the cuts and the branch points. Unsplit,
  `Sqrt[1 + 1/x]/(x + 2)` on [-1, 1] is resolved only to about 1%, and the 1e-3 check refused
  a correct value.

An integral whose one-sided values cannot be decided this way stays unevaluated. Examples,
equal to NIntegrate split at the branch points to 30 digits or better:
- `Integrate[Sqrt[x] Sqrt[x - 1]/(x^2 + 1), {x, -3, 3}]` = `-1.10646478048673713 + 0.31002528589649336 I`.
  F jumps at the branch points 0 and 1, and at `Sqrt[2] - 1`, inside (0, 1);
- `Integrate[Sqrt[1 + 1/x]/(x + 2), {x, -1, 1}]` = `I Pi - I Pi/Sqrt[2] - Sqrt[2] ArcTanh[1/2] + 2 ArcTanh[1/Sqrt[2]]`
  = `0.98591097482699 + 0.92015118451061 I`;
- `Integrate[Sqrt[x - Sqrt[x^2 - 1]]/x, {x, -3, -1/2}, Method -> "Trager"]` = `-0.24645048028046 - 1.30452699699831 I`
  (0.7 s; the one-sided Limit at -1 used to run past 60 s);
- `Integrate[(x - Sqrt[x^2 - 1])^(1/3)/x, {x, -4, -1/2}, Method -> "Trager"]` = `-1.55270940716682 - 1.36115910452134 I`.
  The jump of `3 (x - Sqrt[x^2 - 1])^(1/3)` at -1 is algebraic, not `c Pi k`.

**The log part over the field of one residue (unreleased: Trager minimal field).** When
the residues of the Hermite remainder generate a field larger than the field of one
residue, the logarithmic part is built one Galois orbit at a time over `K(gamma)`,
`deg gamma = deg q` for each irreducible factor q of the residue polynomial over the
constant field K. The answer is a sum of `RootSum[q, # Log[u(#)] &]/k`, and quadratic
factors become Log, ArcTan or ArcTanh over the quadratic field.
- *Orbit divisors.* The plain divisor is `Delta(gamma) - kappa P`. For residues closed
  under the e-th roots of unity, e composite (`y^4 = G`: `gamma, I gamma, -gamma,
  -I gamma`), the symmetrised divisor `Sum_{d | rad e} (rad e/d) mu(d) Delta(Z^d -
  gamma^d)` is used. In positive genus, factors whose roots are rational multiples of
  each other are taken together as one orbit class. In genus 0 each factor is taken
  alone (unreleased: fix C03): every orbit divisor is principal there, and the grouped
  divisor `Delta(gamma) - Delta(-gamma)` has a dense generator.
- *Scope.* This applies over the constant field Q. With I, radical or Root constants the
  former order stays.
- *Fallback.* Trager's Q-basis over the splitting field of the residue polynomial runs
  only when an orbit divisor is not shown torsion. That happens when the residues
  satisfy Q-linear relations beyond the residue theorem, the root-of-unity symmetry and
  rational scalings. An orbit failure is never a certificate. Every answer is verified
  exactly, as before.
- *Example.* `x^6/((2 + x^4)(2 x^4 - 3)^(3/4))` was a degree-32 `Root` with 70-digit
  coefficients after 15 s; the minimal-field log part made it two quartic `RootSum`s
  after 0.5 s, and at v0.7090 the presentation pass turns those into a real `ArcTan`
  form (leaf 395, about 2.4 s).
- *Option.* `Trager`Private`tragerOption["MinimalFieldLogPart"] -> False` restores the
  former order. The derivation is in `docs/notes/TRAGER_PLAN.md`, "The minimal-field log
  part".

**A single radical of large index (unreleased: fix C03).** `(x + 1)^(1/n)/x` timed out
(60 s) for n = 10, 12, 14, 16-24, 26, 28-30, and `1/(x (x^12 + 1)^(1/12))`,
`(x^2 + 1)^(1/50)/x` and `((x + 1)^2 + 1)^(1/k)/(x + 1)` (k = 10, 13, 20) did too, all in
genus 0 or reducible to it. The cliff followed the divisors of n, not n: for even n the
factors `q(Z)` and `q(-Z)` of `Z^n - 1` were grouped into one orbit, whose generator
`(Y - gamma)/(Y + gamma)` is dense in the integral basis, and the exact residual inverted
it by a symbolic determinant of its n x n multiplication matrix. Four changes, each where
it lives: no scaled grouping in genus 0; inverses by `rationalElementInverse`, with a
closed form for `a + b Y^j` on a radical curve and a fraction-free adjugate in the FLINT
kernel over `K[x]` otherwise; the orbit's reference `P^(-kappa)` in closed form
(`P^m = (x - a) O`) instead of an ideal inverse; the shifted `u = (x + c)^k` reduction
above. Every n = 2..30 now answers in under 10 s of CPU time (n = 30: 9.7 s), the reduced
families in 1-12 s. Each answer is still verified exactly by the residual in `K(x)(Y)`
and by `PossibleZeroQ[D[F, x] - f]`. Tests: `test_trager_high_index` (push tier) and
`test_trager_high_index_stress` (the full sweep, nightly).

**Fast ideal and divisor arithmetic (v0.7065).**
- *Reduced classes.* The class mod p of a divisor `Sum b_k Delta_k` with a large
  coefficient (the trace-certificate divisors carry coefficients like 758 and
  `8 10^10`) is assembled from the reduced classes of the single residue divisors by
  doubling and adding, at `O(log |b_k|)` class operations. The ideal of the whole
  divisor is not formed first. The reduced representative is unique, so the class and
  every order read from it are the same.
- *Scalars mod p.* They are reduced during the ring operations (`FLINT\`FiniteFieldReduce`).
- *Parameters.* An integrand polynomial in its symbolic parameters, which occur in the
  numerator only (`(a x^2 + b)/(...)`), is integrated one coordinate at a time over Q.
  The verified sum is returned when every coordinate is elementary; otherwise the
  route over `Q(params)` runs.
- *Example.* `(4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4))`, whose residue divisors are
  3-torsion over a residue field of degree 8, took more than 300 s. It then took 3.5 s:
  a RootSum of degree 8, leaf 338 (at v0.7090 the presentation pass returns a real
  form, leaf 1726, in about 9 s on a loaded machine). The same family with symbolic `a`, `b` took more than
  150 s and now takes 5.2 s.
- *Options.* `tragerOption["ReducedSpecClass"]`, `["DirectScalars"]` and
  `["ParamLinearSplit"]` set to `False` restore the former routes. See
  `docs/notes/TRAGER_PLAN.md`, "Fast ideal and divisor arithmetic: literature and
  design".

**Parameters (v0.7070).** Over Q(params) the radical engine now covers
four more classes, and its declines name their limitation. The audit behind these changes is
`docs/notes/TRAGER_PARAMETERS.md` (`tools/trager_param_audit.py`, 265 parametric variants
checked against their rational baselines).
- *Nested radicals with a parameter in a conic's leading coefficient.* `Sqrt[b - a x^2 +
  c x Sqrt[a x^2 - b]]` used to decline. Unnest's Euler step needs `Sqrt[a]`, and
  `Unnest\`paramSquareUnnest` now writes `a = kappa^2` (more generally `p = kappa^2/r`
  when the leading coefficient is `r p S^2`). The image is integrated over Q(kappa, b, c),
  and the answer is mapped back with `kappa = Sqrt[a]` and verified. A certificate over
  the larger constant field is one over Q(params).
  - `Sqrt[b - a x^2 + c x s]` (s = `Sqrt[a x^2 - b]`) answers in 4 s.
  - `1/(b - a x^2 + c x s)^(3/2)` gives an algebraic answer in 0.7 s.
  - `s/(b - a x^2 + c x s)^(3/2)` is not elementary. It becomes elementary exactly at
    `c^2 = a`.
  - Option: `Unnest\`$ParameterSquares`.
- *Radicals of parameters.* `1/((x - Sqrt[a]) Sqrt[x^3 + 1])` and
  `1/Sqrt[x^3 + Sqrt[a]]` were `Trager:algebraic-constant`. `tragerParamRadicals` writes
  `p = kappa^n`, so the constant field Q(params)(p^(1/n)) is again a rational function
  field Q(kappa, ...). Verdicts carry over, and answers are checked at
  `kappa = p^(1/n)`. A radical of a multiple of a parameter (`Sqrt[2 a]`) is still out of
  scope. Option: `tragerOption["ParamRadicals"]`.
- *Good specialisations* compare the curve's squarefree decomposition: each
  multiplicity with its total degree. They used to compare a factorisation, and
  irreducible factors over Q(params) never matched their product at a rational point
  (internal `NoGoodParameterSpecialization`). Option:
  `tragerOption["SpecializationProfile"]`.
- *The orbit log part's residual* is read at two good specialisations first.
  - On a zero, the log part is taken, and the final exact check proves the answer.
  - If that check fails, the integration runs again on the exact residual.
  - Certificates always come from the exact residual.
  - Example: `1/((x^4 + b)^2 (x^4 + a)^(1/4))` used to fail its check after 34 s. It now
    answers in 6 s.
  - Option: `tragerOption["SpecializedResidual"]`.
- *Root numericalisation.* For a polynomial with machine-real complex coefficients at
  an MPFR precision, the polynomial body is taken at its exact dyadic value. This was
  the PossibleZeroQ false negative behind `AntiderivativeCheckFailed` on correct
  parametric RootSum answers.
- *In the Automatic cascade*, a Trager answer that keeps a RootSum on a pseudo-elliptic
  integrand is offered to GeneralisedGoursat. The answer with fewer RootSums, then fewer
  leaves, is kept, so `Integrate[1/((x^4 + b)^2 (x^4 + a)^(1/4)), x]` stays an
  ArcTan + ArcTanh.
- *Remaining gaps.*
  - Composita and nested radicals that Unnest cannot flatten over Q(params): the
    general-curve engine does not take parameters, and the decline says so.
  - Some degree-6 radicals over Q(a) time out (`(x^2 + b)/x (x^4 + a)^(1/6)`).
  - Generic answers and certificates hold off a proper subvariety of parameter values.
    There is no `ConditionalExpression` for the special values yet.

**Parameters, round 2 (v0.7073).** Every one of the audit's 265
parametric variants now gets a verdict, against 257 at v0.7070. All 156 answers verify,
and no verdict that was decided before changes (`docs/notes/TRAGER_PARAMETERS.md`,
sections 9 to 15).
- *Residue fields with parameters.* A residue field Q(params)[t]/(mu) whose minimal
  polynomial involves the parameters, such as Q(a)[t]/(t^6 - a), now runs in the FLINT
  `ffield` kernels (`ff_fnx_ctx_init_param`). The kernels used to accept only a `mu`
  over Q, so every product and division went through the package. Inverses modulo `mu`
  use the adjugate of the multiplication matrix, which is division-free, instead of the
  extended Euclidean algorithm over Q(a).
  - `(x^2 + b)/x (x^4 + a)^(1/6)`: timeout to not elementary in 4 s.
  - `x^(5/2)/(a^2 + 2 a x + x^2 - x^3)`: over 40 s to 0.7 s.
  - Options: `tragerOption["NativeParamExtension"]`, `tragerOption["AdjugateInverse"]`.
- *Composita over Q(params).* A radical sum in the denominator is cleared in the Kummer
  ring (`KummerRationalize`), and the Kummer split then integrates one radical per piece.
  A piece that is alone in its Kummer class and not elementary certifies the integrand:
  the character projection commutes with D (Theorem K). Such pieces are screened first
  under a 3 s budget. The screen only reorders the work and never answers.
  - `1/(Sqrt[x + a] + Sqrt[x - b])`: answers in 0.1 s.
  - `1/(Sqrt[x] + (x + a)^(1/3))` and `(1 + x)^(1/3)/(Sqrt[x] + a)`: not elementary.
  - Options: `tragerOption["KummerRationalize"]`, `["KummerScreenBudget"]`.
- *kappa back map.* An answer over Q(kappa), with `a = kappa^2` or `p = kappa^n`, is mapped
  back through its RootSums with their bodies evaluated
  (`Unnest\`ReplaceThroughRootSums`). No `(Sqrt[a])^2` is left. The nested
  `Sqrt[b - a x^2 + c x Sqrt[a x^2 - b]]/(b + a x^2)^2` goes from leaf 5181 to 1027.
- *Special parameter values: the convention.*
  - By default an indefinite antiderivative over Q(params) is generic. It holds at
    every parameter value off a proper Zariski-closed set, so never fails at a generic
    point, and it carries no condition.
  - `Integrate[f, x, GenerateConditions -> True]` returns
    `ConditionalExpression[F, c_1 != 0 && ...]`. The c_i come from
    `Trager\`GenericConditions[f, F, x]`. They cover the poles of F's coefficients, the
    zeros of its radical of a parameter, and the parameter values where a radicand, a
    denominator, a logarithm's argument or a RootSum polynomial vanishes identically or
    changes its roots.
  - The conditions follow Definition 14.2.1 of *Symbolic Integration II* (v0.7397): the
    atoms of a logarithm include `1 + u^2` (ArcTan) and `1 - u^2` (ArcTanh), and the
    leading coefficients are those of the full norm in x of the numerator and the
    denominator, not of one coefficient. `1/((x^3 + a) (x^3 + 1)^(1/3))` gives
    `a != 0 && -1 + a != 0 && -8 + 9 a != 0 && 8 - 27 a + 27 a^2 != 0`; a = 1 and
    `a^2 + 1 = 0` were missed before. The last two conditions are conservative: they
    follow from the definition, and the answer may also hold there.
  - F is proven to be an antiderivative wherever no c_i vanishes (Theorem C). The
    conditions on the radicands are taken on a gcd-free base of their numerators and
    denominators (and the radical-free denominator of f), so a radicand that is not
    squarefree (`((x - a)^2 (x - b))^(1/3)`) and radicands that share a numerator
    (`Sqrt[x/(x - a)] + Sqrt[x/(x - b)]`) both record `a - b != 0`.
  - Radicals of parameters: a parameter's own radicals are read through `p = kappa^n`
    (`Sqrt[a]`, and radicals nested over it, become flat over Q(kappa)), and several
    remaining radicals are accepted when multiplicatively independent; an atom holding one
    is conditioned by its norm. `Integrate[1/((x^2 + x + a) Sqrt[x]), x, Method -> "Trager",
    GenerateConditions -> True]` is conditioned on `a != 0 && -1 + 4 a != 0`.
    A numeric radical (`Sqrt[3]`) is not one: it has no special locus, so
    `1/((x^3 + a) (x^3 + 1)^(1/3))` is conditioned on `a != 0 && -1 + a != 0`.
  - Outside the scope (a nested radical of x, dependent radicals of the parameters such as
    `Sqrt[c]` beside `Sqrt[1/c]`) the generic answer is returned with `Integrate::gencond`:
    the condition request is never dropped silently.
  - `Integrate[1/(a + x^3)^(1/3), x, GenerateConditions -> True]` is
    `ConditionalExpression[..., a != 0]`.
  - Certificates stay generic. A non-elementary family can be elementary at special
    values where a divisor becomes torsion (g1-04 at `a = 1`). That set is a countable
    union of subvarieties and is not computed.

**Parameters, round 3 (unreleased: Trager parameters 3).** See `docs/notes/TRAGER_PARAMETERS.md`, sections 16 to 20.
- *General plane curves over Q(params).* Nested radicals that Unnest cannot flatten
  (`1/Sqrt[a + Sqrt[x^3 + 1]]`) and composita whose Kummer split leaves two monomials in
  one class (`1/(Sqrt[x] Sqrt[x^3 + a]) + 1/Sqrt[x^4 + a x]`) now go through the
  general-curve engine instead of declining.
  - Its integral basis over Q(params) is computed by Round 2, the idealiser iteration.
    It is exact and needs no specialisation, so the engine's structural certificates hold.
  - The residue polynomial is read at specialisations and proved exactly.
  - In positive genus, the trace certificate is taken at a good specialisation (same
    genus, pole degree and residue degrees).
  - Examples: `D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x]` gives `Log[x + Sqrt[a + Sqrt[x^3 + 1]]]`.
    `1/((x - b) Sqrt[a + Sqrt[x^3 + 1]])` is not elementary.
  - Options: `tragerOption["ParamIntegralBasis"]`, `["ParamResidueNorm"]`,
    `["ResidueBySpecialization"]`, `["ParamGeneralTraceCertificate"]`.
- *RootSum bodies in lowest form.* The logands of a RootSum over Q(params) are made monic
  and reduced modulo the RootSum polynomial. `(a - 2 - (a + x)^(1/3) #^2)/(a - 2)` over
  `#^3 = a - 2` becomes `(a + x)^(1/3) - #`. Option: `tragerOption["RootSumReduceBodies"]`.
- *Even quartic RootSums over Q(params)* are written out with formal radicals, with no
  sign assumed, as binomials already were. For example, `1/((x^2 + x + a) Sqrt[x])` has a
  real answer. Switch: ``RootSumPresent`$ParamBiquadratic``.
- *Speed.* Over Q(params) the residue resultant is replaced by a minimal polynomial proved
  from a specialisation, and an inverse modulo a polynomial is one linear system
  (`tragerOption["ParamCoprimeInverse"]`). `D[Log[(x^2 + b) Sqrt[x^3 + a] + x^3 + 1], x]`
  took 7.7 s and now takes 1.0 s.
  - Against the round-1 audit, the conditions exclude all 80 special points where the
    generic answer was singular or wrong.
- *Remaining gaps.* The general-curve engine still takes no parameters. A compositum
  whose Kummer split leaves two monomials in one class, or a nested radical that Unnest
  cannot flatten, declines as before.

**Parameters, round 4 (unreleased: Trager parameters 4).** See `docs/notes/TRAGER_PARAMETERS.md`, sections 21 to 26.
- *Torsion on general curves.* A residue divisor that is not principal gets its order at a
  good specialisation of the parameters. Then N0 times it is tested for principality over
  Q(params) (Theorem T4: specialisation is injective on torsion). Before, it declined.
  Option: `tragerOption["ParamGeneralTorsion"]`.
- *Composita.* Over Q(params), Kummer monomials whose quotient is rational are one piece:
  `D[Sqrt[x + a] (x + b)^(1/3), x]` goes through one radical. The rational piece of a split
  may carry parameters. Option: `tragerOption["KummerReduceExponents"]`.
- *Constants with parameters.* `Sqrt[2]`, `3^(1/3)` and `I` beside parameters are taken as
  further parameters, and the answer is specialised and verified.
  `D[Log[x + b + Sqrt[x^4 + Sqrt[2] a]], x]` is answered. A generic certificate proves
  nothing at the constant's value, so it is returned as a decline.
  Option: `tragerOption["ConstantsAsParameters"]`.
- *Products of parameters.* An integrand that depends on a and b only through `a b` or
  `a/b` is integrated in one parameter (`tragerOption["ParamMonomial"]`).
  `Sqrt[1 - a b x^2 + x Sqrt[a b x^2 - 1]]` has a real answer in 1.8 s.
- *Residues.* A residue minimal polynomial of degree <= 2 with parametric coefficients is
  found by one linear system over Q(params) and proved (`tragerOption["ParamResidueMinimalPolynomial"]`).
- *Even quartics.* A biquadratic RootSum over Q(params) is also written over
  Sqrt[c0/c4], and the smaller real form is kept. `1/((x^2 + x + a) Sqrt[x])` has
  leaf 313, against 626 before (270 since the coefficient tidying cancels the common
  factor A + B). Switch: `Trager`WithTragerOptions[{"EvenQuarticDenest" -> False}, ...]`.
- *Speed.* The presentation no longer simplifies parametric log arguments
  (`((2 x + 1)/(x + a))^(1/6)`: 48 s -> 1.3 s). The trace certificate tries its first good
  points under a budget each (`tragerOption["TraceSpecializationPoints"]`,
  `["TraceSpecializationBudget"]`).
- *Kauers' engine.* With parameters, its Groebner bases are computed over Q(params).
  Before, the parameters were taken as extra variables. Its least principal power is read
  at a specialisation first (`tragerOption["KauersSpecializedScreen"]`).

**Parameters, round 5 (unreleased: params5).** See `docs/notes/TRAGER_PARAMETERS.md`, sections 27 to 32.
- *Constants beside parameters: certificates.* `Sqrt[2]`, `I`, radicals of rationals, Root
  objects and radicals of algebraic numbers beside parameters are taken as further
  parameters s (Root and nested constants are new). When the integral over Q(p, s) is not
  elementary, the certificate is read at a good point (p0, theta) over the number field
  Q(theta) by the number-field engine (Theorem GC, `src/internal/trager/ConstPoint.m`): a
  pole at infinity, a remainder without residues, or a Q-basis residue divisor of infinite
  order there proves the integral not elementary over Q(theta)(params).
  `1/((x - b) Sqrt[x^3 + Sqrt[2]])` is certified (it declined). On radical curves only; a
  constant lying on the special locus declines. Option:
  `tragerOption["ConstPointCertificate"]`.
- *The general engine over Q(params).* Round 2's eliminations run in FLINT
  (`FLINT`FieldRowReduce`, fraction-free; `tragerOption["NativeRowReduce"]`), and the
  residue resultant is taken factor by factor (`tragerOption["ResidueNormByFactors"]`).
  `1/((x - c) Sqrt[a + Sqrt[x^3 + b]])` is certified in 6 s (it timed out).
  `TragerIntegrateCurve` declares the parameters of its curve, so a curve over Q(params)
  gets its integral basis by Round 2 (it declined `integralBasis`).
- *Kauers on general curves over Q(params).* The heuristic runs there, within
  `tragerOption["KauersBudget"]`; Trager's construction takes the component when it
  declines or runs out (`tragerOption["ParamGeneralKauers"]`, `["ParamGeneralKauersFallback"]`).
- *Residues.* Lemma R'' (parametric residue minimal polynomials) runs in every degree up to
  `tragerOption["ParamResidueNativeMaxDegree"]` (12), its linear system solved in FLINT.
- *Compact Kummer answers.* A compositum integrand c L'/L, L a radical factor of its
  denominator, is answered by c Log[L] (verified) instead of the sum of its Kummer pieces:
  `D[Log[Sqrt[x - a] + Sqrt[x - b] + x], x]` has leaf 21 (it had 222).
  Option: `tragerOption["KummerOwnLogand"]`.

**Parameters, adversarial review R3 (unreleased: d06, d07).** See `docs/notes/TRAGER_ADVERSARIAL_R3.md`.
- *Hermite forms over Q(theta)(a).* With one parameter and entries that involve it, the
  native kernel (`FLINT`PolynomialHermiteForm` modulo D) specialises the parameter at
  integers, takes the certified multi-modular form over Q(theta) at each point, reconstructs
  every coefficient as a rational function of a (interpolation and the extended Euclidean
  algorithm, checked at two further points) and certifies the candidate exactly over
  Q(theta)(a): Hermite shape, every generator reduced to 0, and the total diagonal degree
  read at the specialisations (a degree that only rises under specialisation), so the form
  is the module's (`ff_hnf_param`, src/poly/ffield/ff_hnf.c; at most 32 points, then the
  direct elimination). The direct elimination ran the Euclidean remainder sequence over the
  rational function field: a 12 x 3 form modulo a degree-6 D took 6.3 s, now 0.08 s.
  `"Modular" -> False` keeps the direct route.
- *Generators lifted from specialisations (general curves).* Over Q(params) the generator of
  N0 delta, a torsion residue divisor of order N0, is computed over Q at good points a = v
  (native kernels), normalised (the numerator's leading coefficient 1 as an expression in z,
  Y) and its coefficients reconstructed in a (`generalParamLiftGenerator`, one parameter).
  Not a certificate: the log part is verified exactly by its residual, and a failure reruns
  the exact construction (`I^N0` by Hermite forms over Q(a)[z], whose entries grow with N0
  although the generator is small). The order-5 Kubert function on a plane cubic over Q(a)
  is answered in 8.5 s (it timed out at 280 s). Option `tragerOption["ParamGeneratorLift"]`.
- *A constant factor of a curve integrand.* `TragerIntegrateCurve[b f, ...]` with b free of x
  and y integrates f and multiplies (`tragerOption["CurveConstantFactor"]`).
- *One parameter beside algebraic constants: answers lifted from the constant points.* When
  the integral over Q(p, s) (constants as parameters) is not elementary and no certificate is
  read at a constant point, the answer is lifted from the points a = v
  (`tragerParamConstantsLift`, Pipeline.m; `tragerCurveParamConstantsLift` on a plane curve):
  the number-field engine decides each point over Q(theta), its torsion tests landing there;
  the pieces of the answer (one logand per coefficient, up to a constant, and the algebraic
  part) are normalised, every coordinate on the power basis of the primitive element of
  Q(theta) is reconstructed as a rational function of a, and the candidate is returned only
  when `antiderivativeQ` proves it. Never a certificate. The Kubert integrands of orders 4
  and 5 at t = a + Sqrt[2] and t = a + I in the expanded form A + B/Y, which lie on the
  special locus of the constants-as-parameters family, are answered in 2-7 s (they declined,
  or timed out at 255 s). Options `tragerOption["ParamConstantsLift"]`,
  `["ParamConstantsLiftBudget"]` (60 CPU s).

**Presentation (unreleased: Trager presentation).** The verified answer of the radical
engine goes through a last pass, `presentLogs` (LogToArcTan.m). Each step is an identity
up to a constant, and the result is kept only when it is no larger and verifies again.
- *Cubic residue fields (unreleased, review R3 D09).* A RootSum over an irreducible rational
  cubic is written out: Cardano's real root (formal radicals while the candidate is built) and
  the complex pair for one real root, Viete's `2 Sqrt[-P/3] Cos[(phi - 2 Pi j)/3]` for three
  (`cubicRoots`, RootSumPresent.m). The logarithmic-derivative screen's answers go through the
  same presentation, and a RootSum-free real form is kept whatever its size. A quartic residue
  polynomial with two real roots is still left as a RootSum.
- *Coefficients (unreleased, review R3 D12).* At the outermost entry the answer is written as
  its algebraic part plus Sum c_i h_i over its transcendental atoms, each x-free coefficient in
  its smallest exact form (`tidyCoefficients`), kept when smaller and verified:
  `Integrate[(1 + Sqrt[2])/(x Sqrt[x^3 + 3 + 2 Sqrt[2]]), x, Method -> "Trager"]` is
  `Log[...]/3`, where it carried `(-1 + Sqrt[2]) (1 + Sqrt[2])`, and the a + Sqrt[2] variant
  `-Log[x^3]/3 + Log[...]/3`, where a factor `Sqrt[2] + a` cancelled.
  Coefficients in a rational ratio share their common factor (`tidyCommonFactor`):
  `1/(x (x^4 + 1)^(1/4))` gives `(ArcTan[y] - ArcTanh[1/y])/2`, where it was
  `(2 ArcTan[y] - 2 ArcTanh[1/y])/4`. A coefficient is also put over one denominator with
  its radicals as atoms, which cancels the factor A + B of the even quartic over Q(a)
  (313 -> 270 leaves).
- *Algebraic part.* Collected in the powers of the radical: `x^5 (3 x^2 + 2)^(3/2)` gives
  `((2 + 3 x^2)^(5/2) (32 - 120 x^2 + 315 x^4))/8505`.
- *RootSum families.* Factors free of the root, the construction's reference poles,
  leave the family.
- *Logarithms.* Logarithms with coefficients equal up to sign are combined, and the
  logarithm of a perfect power is reduced. A conjugate pair `Log[(A + r B)/(A - r B)]`
  becomes `2 ArcTanh[r B/A]`. A logand is written in the radical alone when the
  radicand is linear in `x^k`.
- *Half angles.* `ArcTan[P/Q]` and `ArcTanh[P/Q]` are halved while `Q^2 +- P^2` is a
  square.
- *Rational lines (v0.7533).* On one radical `y^n = alpha x^k + beta`, the subfield
  `Q(x^k, y)` is rational with uniformiser `u = y` (`x^k = (u^n - beta)/alpha`). When
  `n | k`, so is the subfield invariant under `x -> zeta x`, with `u = y/x^(k/n)`. A `Log`,
  `ArcTanh` or `ArcTan` whose argument is `x^d R(u)` is written as rational integration
  writes it (`lineLogands`, LogToArcTan.m):
  - `Log[x]` plus the logarithms of the irreducible factors of `R` over the constants;
  - for `ArcTan[P/Q]`, one ArcTan per factor of `Q + I P` over the constants and `I`.
    A linear factor `u - p - I q` gives `ArcTan[(u - p)/q]`, a polynomial argument. On
    `u = y/x^w` this is offered beside the same ArcTan as a polynomial in `x^w/y`, and
    the one with fewer real jumps is kept. A higher factor gives Rioboo's ArcTans of
    polynomials.
  Terms are then collected over the factors, and the fibre relation
  `Prod phi_j(u) = c x^(+-k)` shortens the result. This is the balance of ArcTan and
  Log that GeneralisedGoursat reaches through its uniformisers.
  `Integrate[t^-4/(t^3 - 1)^(1/3), t, Method -> "Trager"]` is
  `(t^3 - 1)^(2/3)/(3 t^3) + ArcTan[(2 y - 1)/Sqrt[3]]/(3 Sqrt[3]) + (Log[t] - Log[1 + y])/6`
  (`y = (t^3 - 1)^(1/3)`; 72 leaves, was 177 with an ArcTan of a degree-6 quotient).
  `1/(x^3 - 1)^(1/3)` gives `-ArcTan[(x + 2 y)/(Sqrt[3] x)]/Sqrt[3] - Log[x - y]/2` (49, was
  111). Like the other rewrites, the form is kept when it is no larger and verifies. The
  cubic families that PresentRootSums writes out get the same pass. There only the
  changed summands are checked, by their derivative and their real jumps. Answers over
  `Q(params)`, and constants in Viete's trigonometric form, are left as they are. Option
  `tragerOption["LineLogands"]`.
- *Real form.* `ArcTanh` is oriented to be real.

Examples: `1/(x Sqrt[x^4 - 1])` gives `ArcTan[Sqrt[x^4 - 1]]/2` (was
`-ArcTan[(2 - x^4)/(2 Sqrt[x^4 - 1])]/4`). `(1 + 3 x^3)/(Sqrt[3 + x^3](x + 2 x^4))` gives
`-Sqrt[2/5]/3 ArcTanh[Sqrt[5/2]/Sqrt[3 + x^3]] - 2/(3 Sqrt[3]) ArcTanh[Sqrt[3]/Sqrt[3 + x^3]]`,
the GeneralisedGoursat answer. `Trager`Private`tragerOption["LogPresentation"] -> False`
restores the former presentation.

**Constant fields, one radicand, curves (v0.7062).**
- *Over I and radical constants* the log part is also built one orbit of residues at a
  time, over fields absolute over the constant field. Only its verified answer is taken;
  any decline, or 25 s of CPU, hands back to the former route, which alone certifies.
  `1/((3 Sqrt[3] + x)(x^2 - 3)^(1/3))` gives
  `RootSum[-1/24 + #^3 &, Log[3 - Sqrt[3] x - 12 (x^2 - 3)^(1/3) #] # &]/2` (was leaf
  16713 over a degree-12 field). Option `tragerOption["MinimalFieldConstants"]`.
- *Radicals of one linear radicand* (`Sqrt[x - 2]` beside `(x - 2)^(1/3)`) are integrated
  on the rational curve `t^6 = x - 2` and written back in the integrand's radicals:
  `D[Log[3 x + 1 + Sqrt[x - 2] + (x - 2)^(1/3)], x]` gives
  `Log[7 + (x - 2)^(1/3) + Sqrt[x - 2] + 3 (x - 2)]` (was leaf 3693). Option
  `tragerOption["LinearRadicandRational"]`.
- *`Trager`TragerIntegrateCurve`* answers go through the presentation pass, checked
  modulo the curve: `Log[(1 + x) (3 + 2 y)]` on `y^3 - x y - 1 = 0`, where the former
  answer was `Log[(3 + 3 x + 2 y + 2 x y)^2/9]/2`. Option
  `tragerOption["CurvePresentation"]`.
- Radicals in the answer are written over the integrand's own radicand before the pass.

**Nested radicals (v0.69xx).** A radical inside another radical's base (`Sqrt[x + Sqrt[x]]`,
`(x^3 + Sqrt[x^6 - 1])^(1/3)`) is brought to flat radicals by exact changes of variable,
`Unnest\`UnnestRadicals[f, x]` (`src/internal/algebraic/Unnest.m`), innermost radical first:
- *flattening* (Lemma 3.2 of the ParallelMixedTower paper): a radicand Moebius in the variable,
  `b = (a v + c)/(d v + h)`, gives `u := b^(1/n)` (n the lcm of the degrees of `b`'s roots) and
  `v = (h u^n - c)/(a - d u^n)`;
- *Euler* on a conic `y^2 = q(v)`, `q` quadratic: `w := y + alpha v` (`alpha^2` the leading
  coefficient) or `w := (y - y0)/(v - v0)` through a point; `alpha` and `y0` rational, or a
  constant square root the integrand already holds; the simplest image is kept;
- the *conic in v^k*: `q` quadratic in `X = v^k`, the Euler parameter of that conic and
  `v = X(w)^(1/k)`, when every other radical becomes flat.

Each new variable is defined as a literal expression in the integrand's radicals
(`u = Sqrt[x]`, `w = x + Sqrt[x^2 + 1]`), and `b^(k/n) = (b^(1/n))^k` holds for the principal
branches everywhere, so the answer for the image comes back by plain substitution: no sign is
chosen at a sample point and no radicand is split. The image is integrated by the same
pipeline (Kummer split included) and the mapped answer is accepted only when it passes the
complex `PossibleZeroQ` check above. A proof for the image is a proof for `f` (`x = phi(u)` is
rational, so an elementary `F` would give the elementary `F o phi`), and the change of variable
is an isomorphism of differential fields. `Integrate[Sqrt[1 + x Sqrt[x]], x, Method ->
"Trager"]` is `Integrate::nonelem`; `Sqrt[x + Sqrt[x^2 + 1]]` gives
`(-3 + (x + Sqrt[1 + x^2])^2)/(3 Sqrt[x + Sqrt[1 + x^2]])` (v0.7090), the answer
in `w = x + Sqrt[1 + x^2]` read back. In the Automatic cascade nested radicals
skip the early Trager stage (it runs before DerivativeDivides and would change their
answers' form) and reach Trager at the nested-radical stage "16a", just before
ParallelMixedTower (see "Trager and Bronstein in the Automatic cascade" below).

**General curves (v0.7035).** When the simple-radical route, the Kummer split and
`Unnest` all *decline*, the integrand is treated on one plane curve `F(x, y) = 0` and
integrated by Trager's algorithm in full ([T] Ch 2–6;
`src/internal/trager/CurveGeneral.m`, `GeneralPipeline.m`, `Surface.m`). A NonElementary
verdict from the radical routes is final, and the general engine never runs after one.
- *The curve.* The radicals are gathered into atoms `b_i^(1/q_i)`, innermost first. A
  primitive element `theta = Sum c_i b_i^(1/q_i)` and a lexicographic Groebner basis give `F` and
  each atom as a rational function of `x` and `theta` (shape position). Both are checked
  numerically at a sample point, against the principal branches.
- *The integral basis* is van Hoeij's (`IntegralBasis`, `src/alg_curves`), read exactly
  through `c["IntegralBasisData"]`. It is computed on the shifted curve `x = a + 1/z`,
  `y_h = Y / z^k`, where `y_h = lc_y(F) y` makes the curve monic. This keeps the shifted
  curve monic, so the monic model adds no singularity at `z = 0`.
- *Normal at infinity.* `x = a` is an ordinary point, so `z^(-k j) Y^j` is a local
  integral basis there, and Trager's normalisation ([T] Ch 2 §3) runs against it. The genus
  is `Sum delta_i - n + 1`, and `dim L(0)` is the absolute-irreducibility test.
- *Hermite reduction* is the coupled system of [T] eq. (11), solved modulo `V` by the
  adjugate.
- *Residues* are the roots of `Res_z(Norm(Z D' - G), D)`.
- *Divisors.* A residue `alpha` at a branch place is handled by the divisor
  `<D_alpha> + <D_alpha, G - alpha D'>^e`, with no change of model ([T] p.63 suggests one).
  Here `D_alpha = gcd(D, Norm(alpha D' - G))` and `e` is the largest ramification index
  over it; the derivation is in `docs/notes/TRAGER_PLAN.md`.
- *Log part.* Divisors are found principal by [T] Ch 6 §1, and the result
  `r = Sum c du/u` is checked exactly.
- *Torsion (v0.7037).* A residue divisor that is not principal on a curve of positive
  genus is reduced modulo two good primes p < q (`TorsionGeneral.m`, [T] Ch 6 §2–3).
  - *Good prime:* p > deg_y F; denominators prime to p; the residue polynomial stays
    squarefree with no zero root; the residue field has a prime of degree 1 over p; the
    reduced curve keeps its genus and stays absolutely irreducible
    (`IntegralBasis[…, Modulus -> p]`); each reduced divisor keeps its degree.
  - *The class group over GF(p):* infinity is moved to a GF(p)-point where the curve's
    fibre is irreducible, so it is one inert place `P`. Classes are reduced to `A − s P`,
    and `s = 0` iff the class is zero (Hess 2002). The order divides the class number
    `h = L(1)`, which comes from the place counts over GF(p^k), k ≤ genus
    (`c["PlaceCounts", g, Modulus -> p]`).
  - *Decision:* if the prime-to-pq parts of the two orders differ, the divisor has
    infinite order (`Integrate::nonelem`). Otherwise `N = n0 p^a q^b` is the only possible
    order, and one exact principality test of `N delta` over Q decides. The former
    `N ≤ 4` cap is gone. Example: `x/(y - x)` on `(y - x)^2 = x^4 + 10 x^2 - 96 x - 71`
    gives a verified `1/8 Log[…]`; with `- 70` it is non-elementary (the orders modulo
    two primes disagree: 3 and 5 at v0.7090, 5 and 7 when this was written; FriCAS
    agrees).
  - *Cost (unreleased: Trager timeout optimisation).* The place counts go by closed
    points over Zech-logarithm fields. The order is found one prime of `h` at a time.
    A class `Sum c_i delta_i` with large `c_i` (trace functionals reach 10^4) is
    reduced through a basis of the degree-0 lattice, with multiples of small reduced
    classes, instead of one ideal of degree ~ `Sum |c_i| deg delta_i`. Ideal inverses
    and residue ideals take their Hermite forms modulo a known multiple of the
    determinant. The results are unchanged; `nested-cube-03` went from 216 s to 17 s,
    and `curve12-rand2` from 258 s to 5 s.
- *Orbits (v0.7040).* When R(Z) has an irreducible factor of degree > 1, the log part is
  built one Galois orbit at a time over `Q(gamma) = Q[Z]/(q)` (genus 0 always; positive
  genus when the splitting field is large), with the degree-0 divisor
  `n delta_gamma - kappa (z - c)_0`, giving `RootSum` terms. The splitting field (up to
  `d!`) is never built: `(3 x - 1)/((2 x^2 + 2 x + 2) y)` on `y^3 = y + x` went from
  > 400 s to 2 s (FriCAS 0.2 s). The construction is certified by traces down to Q.
- *Trace certificate (v0.7040).* In positive genus, before the field of all residues is
  built, every trace functional `Tr(alpha gamma^j)` over `Q(gamma)` of one residue gives a
  divisor `Sum lambda_k Delta(f_k)` over the factors `f_k` of R over `Q(gamma)`
  (`residueFactorIdeal`: `<D_f, D'^d f(G/D')>`). Orders mod two primes that disagree, or
  an order refuted at a third prime (`generalTorsionScreen`), prove non-elementarity:
  `(1 + x)^(1/3)/(Sqrt[x] + 1)` is non-elementary in 3 s.
- *Without good primes (v0.7040).* A curve whose monodromy has no n-cycle (the
  biquadratic `Sqrt[x^2 + Sqrt[x^4 + 1]]`) never has an inert fibre mod p; the small
  multiples `k delta`, `k <= 12`, are then tried exactly before declining (never a
  certificate). DDI `Sqrt[x^2 + Sqrt[x^4 + 1]]/((x + 1)^2 Sqrt[x^4 + 1])` is now integrated.

- *Constants (v0.7041).* A curve over Q(constants), e.g. radical constants in the
  integrand or in a radicand, is integrated over that number field.
  - The base stages (record, coupled Hermite, residue norm and resultant) run over
    `constNF[]` as a number field. The log part reads the record back to explicit
    constants, and every residue field is an absolute field carrying the constants, so
    ideal products stay in the FLINT kernels. Over a rational residue, the orbit works in
    `constNF[]`.
  - Constants the curve does not need are split off by linearity. With
    `K = Kc(a_1, ...)`, `a_i = b_i^(1/q_i)` and `Prod q_i = [K : Kc]`, the integral is
    `Sum a^e Integrate[f_e]`, each on the curve over `Kc`. A certificate for one piece
    is a certificate for f, by the embeddings of K over Kc.
  - DDI `(3^(1/3) x + w^2)/w`, `w = (Sqrt[3] Sqrt[27 - x^3] + 9)^(1/3)` (a FriCAS-only
    case at v0.7040), is now integrated in 61 s.
- *Constant field K0 ([T] Ch 3, v0.7041).* An explicit curve irreducible over Q but not
  absolutely irreducible has `dim L(0) = d > 1`, e.g.
  `y^4 - 2 (x^3 + 1)^2 = (y^2 - Sqrt[2](x^3 + 1)) (y^2 + Sqrt[2](x^3 + 1))`.
  - A basis element `gamma` with `delta = 0` and a minimal polynomial of degree d
    generates K0.
  - `F` is factored over `Q(c)`, where c is gamma's value on a branch. The engine runs on
    that factor, and `c -> gamma(x, y)` gives an antiderivative over Q, checked modulo F.
  - Example: `TragerIntegrateCurve[x^2/y, {y^4 - 2 (x^3 + 1)^2, y}, x]` is
    `y^3/(3 (1 + x^3))`, and `1/y` there is not elementary.
  - An answer whose log constants lie beyond K0 is not defined over Q this way, and
    declines.
- *Kauers' heuristic (v0.7041).* `Method -> "TragerKauers"` and
  `TragerIntegrateCurve[…, "Kauers"]` run Kauers' Groebner heuristic on a general curve
  in the original coordinates, with the ideal `<F, D, H - Z D', q>`. In the shifted
  coordinates the places over `x = infinity` are affine and a logand rarely exists.
  - The candidate is checked exactly in the record and declines otherwise; it is never a
    certificate.
  - The logands are compact: `1/y` on `y^3 = y + x` gives `3/2 y^2 - Log[y]`.
- *Differential suite (v0.7041).* 30 classical simple-radical integrands are integrated
  by the radical engine and, as the explicit curve `y^n - g = 0`, by the general engine
  (`trager_general_differential_tests`).
  - The verdicts agree on 29.
  - The 30th, `(x^2 - 2)/((x^2 + 2) (x^4 + 4)^(1/4))`, is not decided by the general
    engine in 30 s (no inert fibre mod p).

Examples:
- `x Sqrt[2 x^2 - 3]/Sqrt[5 x Sqrt[2 x^2 - 3] - 2 x^2 + 3]` was out of reach of `Unnest`.
  It is now integrated on its quartic curve.
- `Sqrt[1 + Sqrt[1 + x^3]]` is proved not elementary (FriCAS agrees).
- At curve level, `Trager\`TragerIntegrateCurve[f, {F, y}, x]` takes an arbitrary curve:
  `TragerIntegrateCurve[1/y, {y^3 - y - x, y}, x]` is `3/2 y^2 - 1/3 Log[x + y]`.

Scope and limits:
- Where the general engine runs (`Trager\`$GeneralCurves`, `Automatic`; `True` or
  `False` force it):
  - under a pinned `Method -> "Trager"` or `"TragerKauers"`;
  - in the Automatic cascade at the nested-radical stage "16a" (v0.7041), inside
    `$TragerCascadeBudget` (10 s CPU) and never resumed (`Integrate\`$TragerNestedStage`).
- Measured on the 12 DDI Vol. 1 nested radicals that reach the general engine:
  - before, the cascade left all 12 unevaluated in 0.05–3 s each;
  - now it integrates 4 of them (1.5–10.8 s);
  - the other 8 cost their budget (about 10 s each) and stay unevaluated.
- Coefficients are over Q or a number field of explicit constants. Symbolic parameters,
  Q(i) and the constant trace certificate over Q(constants) are not yet supported.
- The class group mod p needs an inert fibre (one place at infinity). Kummer curves
  `y^3 = G` at `p = 2 mod 3`, and curves without an n-cycle in their monodromy, have
  none; genus 3 then needs large primes and place counts over GF(p^3) (~p^3), so those
  cases time out. Ramified residue divisors over a large field (genus 7,
  `1/((x^6 + 1) Sqrt[(x^6 + 1)^(1/3) - x^2])`) are slow too.
- FriCAS comparison: `python3 tools/trager_fricas_stress.py --general` (nightly
  `trager_general_fricas_stress`), 157 general-curve integrands plus the 125 nested
  radicals of DDI Vol. 1: 0 WRONG, 0 DISAGREE (`tests/data/trager_general_report.md`).
- Log arguments over a large residue field are verified but not yet simplified.
  `Trager\`$LastEngine` names the engine of the last call.

**Scope: Trager's algorithm over Qbar(x) (unreleased: Trager scope).** The claim the
implementation makes, and what lies outside it.

*Covered.* An integrand `f` that is an algebraic function of `x` over Qbar, with
algebraic-number constants, gets either a verified antiderivative or a certificate
that it has no elementary antiderivative. "Implementation incomplete" is not the
answer, except in the one case under "Inside the class, but not yet decided" below.
Two forms of input are covered:
- `f` written with radicals in `x`. This includes one radical, several radicals (Kummer
  split and compositum curve), and nested radicals (Unnest, then a general curve).
  A real root `Surd[u, n]` counts as a radical (fix C12).
  This is `Integrate[f, x, Method -> "Trager"]` and `Trager`TragerIntegrate[f, x]`.
- `f(x, y)` on a plane curve `F(x, y) = 0`, via `Trager`TragerIntegrateCurve[f, {F, y}, x]`.

The constants may be any explicit algebraic numbers:
- rationals and I;
- radicals of rationals, including even roots of negative numbers;
- nested and complex radicals;
- Root objects (any number of them, with or without a primitive element known to
  `ToNumberField`);
- AlgebraicNumber objects.

They may appear anywhere: as factors, in denominators, in the radicand, and in the
curve's equation. A curve over Q that is not absolutely irreducible is integrated over
its constant field K0, including K0 = Q(i) and Q(Sqrt[-3]).

*How each answer is justified.*
- An antiderivative is returned only after the exact check
  `PossibleZeroQ[D[F, x] - f]`, or `curveZeroQ` on the curve.
- A "not elementary" answer is one of Trager's certificates: a pole at infinity, or a
  nonzero holomorphic remainder, or a residue divisor of infinite order. Infinite
  order is shown by its orders modulo two good primes, by a trace functional, or by a
  refuted only possible order.
- The order of a divisor modulo p comes from the class number `h = L(1)`, after
  Lagrange (`h cl = 0`) is asserted:
  - the place counts give L for `p^genus <= 4*10^7`;
  - beyond that, p-adic cohomology gives it (`c["LPolynomial", Modulus -> p]`):
    Kedlaya's algorithm for curves of degree 2 in y, Gaudry and Guerel's for binomials
    `a_m y^m + a_0`, and its generalisation to radicands with mixed multiplicities
    (each exponent prime to m); Tuitman's algorithm for every other plane curve
    (v0.7066), including binomials with an exponent not prime to m.

*Outside the claim, and how it is reported.*
- **Symbolic parameters** (`Sqrt[x^3 + a]`). Phase 4.4 decides most of these, but not
  all. The remaining gaps report "implementation incomplete" with a site id:
  `Trager:parameters-with-constants`, `Trager:logpart` over Q(a),
  `Trager:algebraic-constant` (the radical of a parameter), `Trager:not-algebraic`.
- **Transcendental constants.** One of Pi or E is taken as a parameter, since
  Q(Pi) and Q(a) are isomorphic. Both together (`Sqrt[x^3 + Pi + E]`) report
  "implementation incomplete" (`Trager:radicand-not-rational`), because their
  algebraic independence is open.
- **Constants written as values of transcendental functions** (`Cos[Pi/7]`) are
  reported as a transcendental function, outside the class. Write them as radicals,
  Root objects or AlgebraicNumber.
- **Non-algebraic integrands** (`x^Sqrt[2]`, `Sqrt[x] Sin[x]`, an unknown `g[x]`) are
  declined as outside Trager's class. Integrate comes back unevaluated, or points to
  `Method -> "Bronstein"` for Log/Exp towers.
- **Curves that are reducible over Q** (`{y^2 - x^2, y}`), or over the field of the constants
  of F, decline with a reason that says so: `outside Trager's class: the curve ... = 0 is
  reducible, (x - y)*(x + y) up to a constant; ...` (formerly the opaque `integralBasis`).
  The integrand is not a function on an irreducible curve; integrate it on the factor it lives
  on. A curve irreducible over Q that splits over a larger field is not this case: the
  constant-field route takes it. A curve **linear in y** is no algebraic curve: y = -F_0/F_1,
  the integrand is rational and is integrated as such, verified on the curve (formerly internal
  `generalCurveDegree`). A reducible radical
  declines in the same way when the denominator vanishes on a component.

*Inside the class, but not yet decided* (v0.7068). One narrow
case. The former gap -- curves of genus at least 13 whose every good prime has
p^genus above the place-count range, general plane curves and binomials with an
exponent not prime to m -- is closed by Tuitman's algorithm
(`c["LPolynomial", Modulus -> p]`, `src/alg_curves/ac_tuitman.c`): on
`{y^3 + x y + x^14 + x + 1, y}` (genus 13) `1/((x - 2) y)` is certified not
elementary in 19 s (formerly past 600 s). The good-prime search of the general
torsion no longer has a cap and provably ends (`docs/notes/TRAGER_PLAN.md`, "The
good-prime bound"). Each condition it tests either holds outside an explicit finite set
of primes, or holds on a set of positive density (Chebotarev):
- the frame, the genus and the residue degrees: `generalCurveBound`, from the
  discriminant of `lc_y(g) disc_y(g) Dn` (Beckmann's good-reduction theorem);
- Tuitman's hypotheses: `c["TuitmanBadPrimes"]`.

So `TorsionGeneral:no-good-primes` is an internal invariant. A failure outside the bad
set is reported as an internal error, never as a decline. A curve whose branch points
collide modulo the first 60 odd primes, which the former search left at
`TorsionGeneral:no-good-primes`, is now decided past them.

The one case left: a curve whose *equation* has algebraic constants, is not of
degree 2 in y or a binomial, and has no good prime inside the place-count range.
Tuitman's algorithm works over Q and is given a lift of the reduction, which is a
model of another curve, so the search keeps a bound there and reports
`TorsionGeneral:class-number`. No audited input reaches it. For integrands written
with radicals, and for curves over Q, the statement is unconditional. Radicals with
mixed multiplicities whose exponents are prime to m, such as
`((x^2 + 1)^2 (x^13 + x + 1))^(1/3)` (genus 14), are decided (v0.7062). The site
`TragerGeneral:constantFieldAnswer` is gone: `curveZeroQ` is complete for algebraic
constants.

*Resources.* A verdict can cost more than a session allows. These inputs are slow:
- residue fields of high degree over a large constant field;
- a p-adic L-polynomial at a large first prime (the genus-14 witness at p = 59 takes
  22 s);
- a few K0 components;
- the timeouts listed in `docs/notes/TRAGER_PLAN.md`.

These inputs are in the class the algorithm decides; the claim is that no search
bound stops them, not that each verdict arrives in a usable time. A cost that grows
much faster than the problem is a defect, though: the cliff at radical index n >= 10
found by an adversarial review (C03) is fixed (v0.7107, `docs/notes/TRAGER_PLAN.md`, "A
single radical of large index"). The audit table in TRAGER_PLAN.md ("Completeness audit
(current)") lists every remaining site and its class.

**Adversarial review R4 (v0.7283-v0.7287).** See `docs/notes/TRAGER_ADVERSARIAL_R4.md` for the
findings and `tests/test_trager_adversarial_r4.c` (one ctest per finding) for the witnesses.
- *Results independent of the session.* The class-number memo of the general torsion is keyed on
  the curve reduced mod p, not on its spelling: a curve over Q(Sqrt[2]) and the same spelling over
  Q(2^(1/4)) are different curves mod p (R4-D01).
- *Self-checking certificates.* Every "nonzero holomorphic differential" certificate first checks
  that the residual is holomorphic at every place (finite: squarefree least denominator on the
  integral basis and a numerator vanishing at its places; infinity: the record's own test); a
  failure is an internal error, never a verdict. The curve entry verifies a RootSum answer by the
  exact trace of its summand (degree <= 6), the points test beyond. `TragerIntegrateCurve`
  declines an integrand that is not a rational function of x and y (a radical of x beside y,
  which gave a false "not elementary").
- *Constants.* Over a constant field other than Q, a component whose residue field is larger than
  one residue's goes to the general engine (constant-aware trace certificate, orbits, Q-basis)
  before the Q-basis construction over the splitting field; the general fallback past the radical
  torsion's budget takes constants; the absolute field of a residue over constants of several
  radical bases is built by the norm over K0; a curve over Q whose components are lines over a
  constant field is integrated once over Q(s)(x), s -> gamma(x, y); a curve with constants in its
  equation finds its constant field over those constants. Under Automatic, the algebraic-constant
  Trager stage is resumed after its budget (R4-C01, C02, C04, D03, A01; D02 in part).
- *Ratchet.* A radical-torsion budget decline that the general engine does not settle is the
  counted site `TorsionModP:radical-budget`.
- *The log part on the whole curve.* When at least two components a_i y^i of an integrand on a
  radical of index n >= 3 have irrational residues, the general engine integrates it on y^n = g at
  once (route `WholeCurve`); the per-component construction remains the fallback (R4-E01).
- *Dependent radicands.* Radicands that share irreducible factors are rewritten over them, each radical
  with a locally constant unit (`Sqrt[-x] = u Sqrt[x]`, u = +-I by region), integrated over Q(units)
  and put back (route `RadicalBasis`, or `RadicalBasisInterpolate` when the units' values must be taken
  one by one). `Sqrt[1/x]` is no longer identified with `1/Sqrt[x]` (false for x < 0) (R4-B01/B02).
- *u = x^k.* k is read from the gcd of the exponents of x (R4-C03).
- *Root objects of x.* An integrand rational in x and one `Root[p(x, #), k]` is integrated on the curve
  p(x, y) = 0 (`Method -> "Trager"`; R4-C06).
- *The direct package entry.* `Trager`TragerIntegrate` called outside every Integrate takes the
  general-curve engine, as `Integrate[f, x, Method -> "Trager"]` does (``Integrate`InsideQ[]``
  tells it from the cascade's early Trager stage, which runs inside Integrate and leaves the engine
  to stage 16a). `Trager`$GeneralCurves = False` turns it off; a decline reason then says so (R4-C05,
  M9).
- *Presentation.* `arcTanhPair` (`TragerKauers`) takes the ArcTanh form only when N + D and N - D
  are nonzero modulo the curve (no `ArcTanh[ComplexInfinity]`; R4-E04).
- *Definite integrals.* King's rule's midpoint probe and Newton-Leibniz's sample and limit probes are
  muted: a pole there no longer prints `Power::infy` / `Infinity::indet` or trips `Check` (R4-B04).

**Symbolic parameters (Phase 4.4, v0.6574).** A symbol other than `x` (not a
`System\`` constant: `Pi`, `E` and `Log[2]` are not parameters) is a transcendental
constant with derivative 0, and the constant field is C = Q(a, b, ...). Every verdict
is exact over C (theory note E4.4, `docs/notes/bronstein_extensions.tex`):
- an antiderivative is an identity over C, so it is valid for every value of the
  parameters outside a proper Zariski-closed set (where a denominator, leading
  coefficient or discriminant met in the answer vanishes). That set is not reported;
- "not elementary" holds over C, and for every parameter value outside a
  **countable** set, which need not be Zariski-closed: `x^a E^x` is not elementary
  over Q(a), but is elementary at every a in Z>=0.

Residue fields are `Q(a)[t]/(q)` (`fieldFn`), so a residue polynomial with parameter
coefficients gives a `RootSum` over Q(a). For example,
`(x + a)/((x^2 - a) Sqrt[x^2 + a])` has its log part over a quartic in Q(a); the
presentation pass writes it as two `ArcTanh` terms in `Sqrt[a]` (leaf 110 at v0.7090), and
`1/Sqrt[x^3 + a]` is proved not elementary. The x-free content of each log argument
is dropped.

Torsion in positive genus (v0.6575) is decided by specialising the parameters
(E4.4d). At a good point a0 in Q^r, the curve, the residue field, the residues and
the residue places keep their shape. The order N0 of the specialised divisor is the
only possible order. Principality of N0 delta is then decided over Q(a) itself.
- `1/(x Sqrt[x^3 + a])` is elementary: its divisor is 3-torsion for every a.
- `1/(x Sqrt[x^3 + a x + 1])` is not elementary over Q(a): N0 delta is not
  principal. It is elementary at a = 0, a point of the countable exceptional set.
- `1/((x - 2) Sqrt[x^3 + a])` is not elementary: at a0 the orders modulo two
  primes disagree.

When Phase 4.4 landed it did not take parameters together with Q(i) or radical
constants, nor a radical of a parameter. Both are now handled by later rounds
(`tragerConstantsAsParameters`, `tragerParamRadicals`; `docs/notes/TRAGER_PARAMETERS.md`):
at v0.7090 `I/Sqrt[x^2 + a]` gives `I Log[x + Sqrt[a + x^2]]`, `(2 x + Sqrt[5])/((x^2 +
Sqrt[5] x + a) Sqrt[x^2 + Sqrt[5] x + a])` gives `-2/Sqrt[a + Sqrt[5] x + x^2]`, and
`1/((x - Sqrt[a]) Sqrt[x^3 + 1])` is certified not elementary. What remains is listed
under "Outside the claim" in the scope section above.

Since v0.6587 the Automatic cascade passes parametric integrands to this method
by default (`Integrate\`$CascadeParameters` names `"Trager"`; see "Trager and Bronstein
in the Automatic cascade"). `Integrate[1/Sqrt[x^3 + a], x, Method -> "Trager"]`
certifies `Integrate::nonelem` over Q(a); under Automatic an earlier stage answers the
same integrand first, with a `Hypergeometric2F1` (v0.7090), so no message is issued. Inside the cascade, a log part over Q(a) that has
orbits of degree > 1, no torsion proof, and a crude splitting-field degree above 24
declines instead of building the splitting field. That construction can run for
minutes (benchmark 258, torsion-006).

The method follows B. M. Trager, *Integration of Algebraic Functions* (MIT thesis,
1984), restricted to simple radical extensions. It is implemented in Mathilda's own
language in `src/internal/trager/` (one file per stage, every function with a
`::usage` docstring) and loaded on first use.

**Pipeline.**

1. **Canonical form** `f = Sum a_i(x) yh^i`, where `yh = q r^(1/n)` and `yh^n = g` is
   in Q[x].
2. **Components.** `a_0` is integrated as a rational function. Each other component
   `a_i yh^i` is integrated on its own curve `Y^m = G` with `Y = yh^i/s`. This curve
   is absolutely irreducible, and every multiplicity is below `m` ([T] Appendix A:
   `f` is elementary iff every component is).
3. **Shift.** If the differential has a pole at infinity, infinity is moved to an
   ordinary finite point by `x = a + 1/z`.
4. **Hermite reduction** on the integral basis `w_i = Y^i/d_i`, which is diagonal for
   d/dx and normal at infinity.
5. **Two non-elementarity certificates.** A pole at infinity left in the remainder,
   or a nonzero remainder with no residues, proves the integral is not elementary.
6. **Residues.** They are the roots of `S(Z^m)`, where
   `S(W) = Res_x(W E'^m - N^m G, Bp)`. From them the residue field K, a Q-basis of
   the residues, and integer coordinates are computed.
   - **Genus 0, or a large residue field:** cubic and higher factors of the residue
     polynomial are handled one Galois orbit at a time, over `Q[Z]/(q)`. The divisor
     is `Delta(gamma) - kappa P` (or `m Delta(gamma) - kappa (x - c)_0`), and the
     answer is a `RootSum`.
   - **Positive genus:** the complete Q-basis construction over the splitting field
     comes first, because a single orbit divisor need not be torsion when the
     residues satisfy Q-linear relations.
7. **Divisors.** One divisor per basis element, built as a product of the ideals
   `(N Y - alpha E', Bp)` of the integral closure.
8. **Torsion order and generator.** The order of each divisor class comes from its
   orders modulo two primes of good reduction ([T] Ch 6 §2–3). If the prime-to-pq
   parts disagree, or N·delta is not principal, the divisor is not torsion and the
   integral is not elementary. Otherwise the generator `u` is the basis row that is
   regular at infinity after normalising at infinity ([T] Ch 6 §1).
   - **Reduced class arithmetic** (`Jacobian.m`). Over GF(p), classes are kept in
     reduced form, so a class addition has constant cost:
     - The frame is centred at a root of G whose multiplicity is prime to m, so
       infinity is one totally ramified place P of degree 1.
     - Each class is `[A - deg(A) P]` with A effective of degree at most the genus,
       found by Riemann–Roch through a Popov-reduced basis.
     - With a single place, the reduced representative is unique, so its Hermite
       form is a canonical key.
   - **Order search.** The order modulo the smaller prime p is found by linear
     steps, then baby-step giant-step with a bound multiplied by 16 until the order
     turns up. The work is O(√order), and the Weil bound is only the theorem's
     ceiling (exceeding it is an internal error). Modulo q the order must be
     `n0 p^a q^b`: the q-free part a is read off `p^a (q^B c)` and then b off
     `q^b (p^a c)`, in A + 2B multiplications.
   - **Trace-functional certificates** (`traceCertificate`, `Pipeline.m`). The
     Q-basis construction needs the field of *all* residues, which can be
     enormous (degree 36–64 in practice), but a proof of non-elementarity does
     not. If the integral is elementary, `r = Σ c_j du_j/u_j`, and for every
     Q-linear λ on the span of the residues,
     `Σ_i λ(α_i) Δ(α_i) = Σ_j λ(c_j) div(u_j)` is torsion. For a residue γ and
     `g ∈ Q(γ)`, `λ_g(α) = Tr(α g)` is unchanged by every automorphism fixing γ,
     so it is constant on the roots of each factor `f_k` of R over Q(γ). Its
     divisor `Σ_k λ_k Δ(f_k)` is therefore defined over Q(γ), whose degree is
     that of a single factor of R. `Δ(f) = (Bp, Ep^d f(N Y/Ep))` is the divisor
     of the places whose residue is a root of f. With g = γ^j, j = 0 … deg − 1
     (one power can vanish when power sums of R do), each such divisor of
     infinite order is a certificate. When none is found the full construction
     follows. Examples: integrals that needed splitting fields of degree 36–64
     (220 s to over 30 min) are certified in 0.06–0.15 s; one over a degree-12
     field takes 18 s.
   - **Torsion screen.** Before N·delta is formed over the residue field, `N delta`
     reduced at three further good primes must be principal. Reduction is a
     homomorphism, so a nonzero class there proves that N·delta is not principal.
     N is the only possible order, so that is a certificate of infinite order,
     reached without characteristic-0 arithmetic. In characteristic 0 the heights
     of a non-torsion class grow quadratically in N; the two genus-1 cases with
     predicted order 21 went from over 240 s to 0.5 s.
   - **Large orders over the residue field.** For N above 12 with a rational root
     of G, N·delta is formed by doubling and adding in reduced form. Its generator
     is then a short product, which gives a sum of logarithms.
   - **Smaller N.** The ideal of N·delta is built in one step. Each residue
     contributes `(A^k, Y - phi_k)`, with `phi_k` the Hensel lift of the branch
     value, and its inverse `(A^k, H_k)/A^k`.
   - **Hermite forms** of ideal products are taken modulo the known determinant.
   - **Native kernels.** The Hermite forms (with the ideal products and the
     `idealReduce` step fused in), the Popov reduction, determinants and adjugates
     (the inverse of an element), and division and gcds over Q(θ)[x] run in C on
     FLINT's generic rings: ``FLINT`PolynomialHermiteForm``,
     ``FLINT`PolynomialWeakPopovForm``, ``FLINT`PolynomialDetAdjugate``,
     ``FLINT`PolynomialQuotientRemainder``, ``FLINT`PolynomialExtendedGCD`` and
     ``FLINT`PolynomialFieldGCD`` ([FLINT context](flint.md)). The package routines
     remain the reference: `tragerOption["NativeKernels"] = False` selects them.
     A GF(p) class addition went from 0.2–0.7 s to a few milliseconds.
9. **Exact check of the log part** in K(x)(Y). A nonzero difference is a holomorphic
   differential and proves the integral is not elementary.
10. **Reassembly.** The answer is rewritten in the user's radical (lowest powers),
    turned into real form (complex log pairs become `ArcTan`), and checked with
    `PossibleZeroQ[D[F, x] - f]`.
11. **Collected arguments** (`collectLogArgs`, `LogToArcTan.m`; Bronstein's answers
    pass through the same presentation). Each `Log`/`ArcTan` argument that involves a
    radical `b^(1/n)` of the integrand is simplified (`Simplify`, no assumptions,
    0.5 s CPU per argument, arguments above 400 leaves left alone), written over one
    denominator, reduced modulo `(b^(1/n))^n = b` (no `b^(4/3)`), and numerator and
    denominator are collected in the powers of `b^(1/n)` with their constant content
    in front. Every step is an identity of the argument on every branch (no
    `PowerExpand`). A summand `c Log[a]` or `c ArcTan[a]` whose argument becomes a
    constant is dropped (a constant of integration). An argument is replaced only
    when its new form is no larger, and the answer only when it is no larger and
    passes the `PossibleZeroQ` check again. `intsimp_finalize` no longer spreads an
    radical-bearing inverse-trig argument with a denominator in `x` over one fraction
    per numerator monomial when that would make it larger. Example:
    `Integrate[x^3/(x^3 - 1)^(1/3), x, Method -> "Trager"]` is
    `x (-1 + x^3)^(2/3)/3 + ArcTan[(1 + 3 x^2 (-1 + x^3)^(1/3) - 3 x (-1 + x^3)^(2/3))/(Sqrt[3] (1 - 2 x^3 + x^2 (-1 + x^3)^(1/3) + x (-1 + x^3)^(2/3)))]/(6 Sqrt[3]) - Log[-1 + 3 x^2 (-1 + x^3)^(1/3) - 3 x (-1 + x^3)^(2/3)]/18`
    (LeafCount 125, was 262).

**Results.** An antiderivative is returned only after it has been verified. The
method symbol returns `{"not elementary", reason}` (also announced as
`Integrate::nonelem`, which `Quiet` silences and `Check` catches) or
`{"failed", reason}`. `Integrate` leaves both unevaluated. Under the pinned
`Method -> "Trager"` (or `"TragerKauers"`) a `{"failed", reason}` -- an internal invariant, a
heuristic that did not close -- is announced as `Integrate::tragerfail`, so `Check` fires on an
integral the method left without a verdict (routed through the message funnel: `Quiet`
silences it). The cascade's unpinned probes of the same method stay silent.

**No search is capped.** Shift points, good primes, torsion orders and residue
fields are searched or built for as long as the problem needs. Every such loop
provably ends: finitely many bad points, a positive density of good primes, the
Weil bound, and a splitting field of finite degree. The good-prime argument needs
every datum reduced by ONE homomorphism of the constant field: the constants are
first canonicalised (`canonicalRadicalGenerators`: b^(p/q) -> b^(1/q), so 2^(1/3),
2^(-1/3), 2^(-2/3) -> 2^(1/3); a generator the others give is dropped), and
`gfMod` reduces every element of the field, a Root-object spelling included. Until
then 2^(-1/3) (the evaluator's spelling of 2^(2/3)/2) made a three-generator field
whose primitive element was a Root object; the frame root, written in it, reduced to
no root mod p, and the radical engine's search (`goodPrimes`, `TorsionModP.m`)
rejected every prime to past 98 000. That search also carries a defensive bound,
`tragerOption["GoodPrimeSearchMax"]` (20000 primes): reaching it is an internal
failure (`goodPrimeSearchBound`, announced by `Integrate::tragerfail`), never an
endless loop or a verdict. Large splitting fields that
`ToNumberField` cannot build come from an algebraic tower (`residueFieldTower`).
The tower adjoins one root of a nonlinear factor at a time, factors over the
current field by Trager's norm method, and takes the primitive element
`beta + c theta` of each new layer. A genuinely hard integral therefore takes
longer instead of declining; a time limit is the caller's (`TimeConstrained`).

**Declines (no verdict):**

- (no longer a decline) several radicands that `KummerSplit` cannot separate:
  `1/(Sqrt[x] + Sqrt[x + 1])`, the former example, is integrated at v0.7090
  (`2/3 (1 + x)^(3/2) - 2/3 x^(3/2)`), and a separable compositum is split and each
  piece integrated;
- transcendental functions;
- an internal invariant failure (a bug never becomes an answer or a false
  certificate).

**Outside the algebraic class: Integrate::tragerclass** (unreleased: Trager
outside-class warning). Trager's method decides algebraic integrands. Under the
explicit `Method -> "Trager"` (or `"TragerKauers"`), an integrand outside that class
returns unevaluated with the warning `Integrate::tragerclass`, not
`Integrate::incomplete`. It has two forms:
- **A transcendental function** (`Sin[x] Sqrt[x]`, `E^x/Sqrt[x]`, `Sqrt[x] Log[x]`): the
  warning suggests `Method -> "Bronstein"`, which takes elementary towers of Log and Exp:

  ```
  In[1]:= Integrate[E^x/Sqrt[x], x, Method -> "Trager"]
  Integrate::tragerclass: The integrand E^x/Sqrt[x] holds a transcendental function of x:
  Method -> "Trager" decides algebraic functions only; try Method -> "Bronstein", which
  takes elementary towers of Log and Exp.
  Out[1]= Integrate[E^x/Sqrt[x], x, Method -> "Trager"]
  ```

- **No algebraic function at all**, and not Bronstein material either: a power with an
  exponent that is not rational (`x^Sqrt[2]`, `x^a`), `x` inside an unknown function
  (`Sqrt[x] f[x]`), or a denominator that vanishes identically on a component of a
  reducible radical (`1/(Sqrt[x^2] - x)`). The plain form gives the reason without a
  suggestion.

Further details:
- The warning goes through the message funnel. `Quiet[...]` and
  `Quiet[..., Integrate::tragerclass]` silence it, and `Check` sees it.
- The method's result list is unchanged (`{"implementation incomplete", reason}` or
  `{"failed", reason}`). So Bronstein, the Kummer split, ParallelMixed and the Automatic
  cascade, which call the same routine, behave exactly as before.
- The cascade does not print the warning.
- Nested radicals and radical composita are algebraic, so they keep
  `Integrate::incomplete` when the general engine does not decide them.

The mechanism is `Trager`$LastOutcome`, the record of the last failure: its class and
whether the integrand is outside the class (`"Bronstein"`, `"plain"`). It is read
through `Trager`TragerOutsideClass[]` by the pinned method only.

Algebraic and complex constants are accepted: `Integrate[1/Sqrt[x^2 + Sqrt[2]], x,
Method -> "Trager"]` is `Log[x + Sqrt[Sqrt[2] + x^2]]`, and `1/Sqrt[x^3 + I]` is
certified non-elementary.

**A general number field of constants (v0.6916).** The constants may be any exact
algebraic numbers: nested radicals (`Sqrt[1 + Sqrt[2]]`), `Root` objects and
`AlgebraicNumber`s, with or without `I` (`src/internal/trager/Constants.m`).
Before, only radicals of rationals were taken, and anything else gave
`Integrate::incomplete` ("algebraic constant in the integrand").
1. The constant atoms are collected, inner ones first. An atom joins the
   generators when it raises `[Q(generators) : Q]`. The degrees come from
   `ToNumberField` (the exact qqbar engine), so a dependent atom is found, not
   assumed: `Sqrt[23 + 17 Sqrt[2]] = (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]`.
2. K = Q(generators) = Q(γ), with γ a primitive element. Each dependent atom is
   written in γ (qqbar, certified, then checked again exactly by `RootReduce`)
   and read back in the tower basis `∏ g_i^e_i` of the generators. The
   integrand then carries only the generators.
3. The algorithm runs with every coefficient in K. Zero tests are exact
   polynomial arithmetic modulo the minimal polynomial of γ. Reduction mod p
   uses a degree-1 prime of K. The absolute field of each residue orbit is
   built by Trager's primitive element `δ = β + k γ` over K's own generator: a
   resultant and a subresultant, with no numerical compositum. The field of all
   the residues is built one root at a time over K. Elements are read back in
   the tower basis, and square roots of constants have their rational content
   taken out (checked again).
4. The orbit construction comes first, and the Q-basis construction over the
   field of all the residues is the complete fallback. That field has absolute
   degree `[K : Q]` times the splitting degree.

| Integral | Result |
|---|---|
| `Integrate[(34 + 9 Sqrt[2] + 6 Sqrt[23 + 17 Sqrt[2]] + 7 x)/((-26 - 18 Sqrt[2] + 6 Sqrt[82 + 58 Sqrt[2]] + 2 (1 + 3 Sqrt[1 + Sqrt[2]]) x + x^2) Sqrt[x^3 - 30 x - 56]), x, Method -> "Trager"]` | four logarithms over Q(Sqrt[2], Sqrt[1 + Sqrt[2]]) and the square roots of two residues, ~2.6 s |
| `Integrate[1/((x - Root[#^3 - # - 1 &, 1]) Sqrt[x^2 + 1]), x, Method -> "Trager"]` | an antiderivative in the `Root` |
| `Integrate[Sqrt[x^2 + Sqrt[1 + Sqrt[2]]]/x, x, Method -> "Trager"]` | `Sqrt[..] - (1 + Sqrt[2])^(1/4) ArcTanh[..]` (the two logarithms combined by the presentation pass) |
| `Integrate[1/Sqrt[x^3 - Sqrt[1 + Sqrt[2]] x + 1], x, Method -> "Trager"]` | `Integrate::nonelem` (holomorphic remainder) |
| `Integrate[x/((x - Sqrt[1 + Sqrt[2]]) Sqrt[x^3 + 1]), x, Method -> "Trager"]` | `Integrate::nonelem` (residue divisor of infinite order) |

Limits:
- I together with a nested radical gives large absolute fields. For
  `Sqrt[x^2 + I Sqrt[1 + Sqrt[2]]]/x` the field of one residue orbit has degree
  16, and the integral takes about 70 s. The time goes to expression-level
  reduction modulo a degree-16 minimal polynomial.
- `Method -> "Bronstein"` still refuses non-radical constants
  (`Tower:algebraic-constant`).

**Examples.**

| Integral | Result |
|---|---|
| `Integrate[1/Sqrt[x^2 + 1], x, Method -> "Trager"]` | `Log[x + Sqrt[1 + x^2]]` |
| `Integrate[1/Sqrt[1 - x^2], x, Method -> "Trager"]` | `ArcTan[x/Sqrt[1 - x^2]]` |
| `Integrate[1/(x Sqrt[1 - x^3]), x, Method -> "Trager"]` (torsion order 3) | `1/3 Log[(-2 + x^3 + 2 Sqrt[1 - x^3])/x^3]` |
| `Integrate[(x^4 + 1)^(-1/4), x, Method -> "Trager"]` (genus 3, torsion 4) | `1/4 Log[...] + 1/4 ArcTan[...]` |
| `Integrate[x/Sqrt[1 - x^3], x, Method -> "Trager"]` | `Integrate::nonelem` (pole at infinity after Hermite) |
| `Integrate[1/Sqrt[x^3 + 1], x, Method -> "Trager"]` | `Integrate::nonelem` (holomorphic remainder) |

**`Method -> "TragerKauers"`** runs the same stages 1–6. For each irreducible factor
`q` of the residue polynomial it then looks for the least `k` such that
`<Y^m - G, Bp, N Y - Z E', q>^k` is principal modulo the curve and `q`
(lexicographic Groebner bases). The logands give
`(1/k) RootSum[q, # Log[p] &]`. The result is checked exactly by traces over
Q[Z]/(q). Where the heuristic does not close (e.g. `(x^4 + 1)^(-1/4)`) the method
declines. Its non-elementarity certificates come only from the shared stages 3–6.

Since the Groebner decision procedure (unreleased), a component whose curve has a
one-point model goes to it first (`Trager\`GroebnerLogPart` below: Kauers' per-factor
ideals tested once each by the weighted-order criterion, then the complete Q-basis
core), within `"GroebnerKauersBudget"` CPU seconds (default 30). Its certificates are
proofs, so `TragerKauers` now certifies non-elementarity on those curves too. Curves
that are not C_ab get the general one-point model (`Trager\`OnePointModel`) when their
genus is at most `"GroebnerKauersOnePointGenusMax"` (default 2; option
`"GroebnerKauersOnePoint"`, default `True`): on the corpus of the integrate-family
suites, 225 components moved to the Groebner engines (`Sqrt[x^2 + 1]/(x^3 + 1)` from
Kauers' heuristic, `x/Sqrt[x^4 + 10 x^2 - 96 x - 71]`, order 8, from Trager's
construction) at equal speed, while genus 3 to 10 cost up to 36 s more
(`x^6/((2 + x^4) (2 x^4 - 3)^(3/4))`: 0.25 s to 36 s; `(x^6 + 1)^(-1/6)`: 3.3 s to 25 s;
two genus-6 curves: 0.2 s to 31 s, the budget) and are gated. On any
other curve, or after that budget, the lexicographic heuristic above runs, now re-run
once on its residual when the residual is again a remainder `(N2/E2) Y dx`
(Kauers' Example 9; option `"KauersRounds"`, default 2), and Trager's construction
after it. With `Trager\`$LogPartEngineLog = {}` each component appends
`<|"Curve" -> {m, G, x}, "Engine" -> e, ...|>`, e one of `"GroebnerPerFactor"`,
`"GroebnerQBasis"`, `"Hermite"`, `"KauersLex"`, `"Trager"`.

### Trager`GroebnerLogPart

**`Trager\`GroebnerLogPart[f, x]`** (unreleased) decides whether the integral of `f` --
an algebraic function of `x` over Q: a rational function of `x` times radical powers
on a curve `Y^m = G(x)`, plus a rational part; several components, nested radicals
and several radicands are reduced to that (below) -- is elementary, by Groebner bases, and returns the record of the
decision. It completes Kauers' heuristic. Kauers searches the reduced basis of `J^k`
for a generator, for `k` up to a fixed bound. That search can miss a generator that is
not a basis element. It also has no proved stopping `k`, and per-value residue
divisors are not Trager's Q-basis divisors. The procedure:

1. **One-point model.** The curve is used as is when `G` is squarefree and
   `gcd(m, deg G) = 1`. Then there is one place `P` at infinity, it is rational, and
   `Q[x, Y]/(Y^m - G)` is the integral closure. Otherwise a rational root `a` of `G` of
   multiplicity prime to `m` is moved to infinity (`x = a + 1/z`). Any other curve
   gets the one-point model of `Trager\`OnePointModel` (below) at a rational place off
   the residue divisors, in a frame where the differential is regular at infinity
   (the curve itself, or an ordinary point moved to infinity). A curve with no
   rational place found is **twisted**: for the first rational `a` with `G(a) != 0`
   off the poles of the differential, `c1` the m-th-power-free part of `G(a)` and
   `theta = c1^(1/m)`, the curve `Y1^m = G/c1` (`Y = theta Y1`) has the rational place
   `(a, r)`. Over `Q(theta)` the two curves are isomorphic and `c Y dx = theta (c Y1 dx)`,
   with `c Y1 dx` a differential over Q, so its decision is the decision of the
   integral: the verdict and certificate carry over, and the antiderivative is `theta`
   times that of `c Y1 dx` with `Y1 = Y/theta`. This is the book's construction over a
   place of degree `m` with descent of the generator (Lemma ch18:lem:descent), done
   once for the curve. The `"Model"` record then carries `"Twist" -> {G, Y -> theta Y}`
   and `"Curve"` is the twisted curve. (`y^2 = -x^2 - 1` has no rational point at all;
   `(3 - x^2)^(31/2)`, `x^6/((2 + x^4) (2 x^4 - 3)^(3/4))`, ... none within the search.)
2. **Weighted order.** `x` and `Y` have pole orders `m` and `deg G` at `P`. The weight
   matrix `{{m, deg G}, {0, 1}}` (residue-field generators in a lower block) orders
   the monomials `x^a Y^b`, `b < m`, by pole order, and their weights are distinct.
3. **Criterion.** Let `f` be the least element of the reduced basis of an ideal `a`.
   Then `a` is principal iff `w(f) = dim O/a`, and then `a = f O`. Negative
   coefficients go through `g = Prod A_i^(N b_i)`. Its divisor is `N B + C`, where `C`
   is the conjugate places, so the closed form of the ideal quotient `g O : I(N B)` is
   `I(C)`. `N delta` is principal iff `I(N A) I(C)` is, and then `u = f/g`. On a
   one-point model `g` is the least element of `I(N B)` (`div g = N B + C - w(g) P`)
   and the tested ideal is the quotient `(g I(N A) : I(N B)) = I(N A) I(C)`.
   A residue place over the `x` of `P` (another place over `x = a`, a pole of the
   generators' denominators `(x - a)^k`) is reached by local expansion: `Y` is lifted
   to `(x - a)`-adic precision raised by the denominators' degree, and each generator
   `u_i = num_i/den_i`, regular there, is `(num_i(x, Phi)/s_i)/(den_i/s_i)` with `s_i`
   the part of `den_i` at those roots, an exact quotient (`gbOPContract`). This
   closes what was declined as `"PlaceConflict"`.
4. **Stages.** On a one-point model of positive genus the `"PerFactor"` stage runs at
   the model's place `P` (v0.7397; only the `"QBasis"` stage ran there before): the order
   of `Delta(gamma) - kappa P` is found by reduction modulo two primes with `P` as a
   reference place of its own (an ordinary rational place `(a0, y0)`, kept ordinary and
   off the residue places and the frame centre at every prime used; a rational branch
   place is the frame root), then `I(N_q Delta(gamma))` has the weighted test in `O_P`. A
   place at infinity of the model's chart, an infinite order or a failed test gives no
   verdict, and the `"QBasis"` stage decides. `x/Sqrt[x^4 + 10 x^2 - 96 x - 71]` (two
   places at infinity) is decided there with the orders `{8, 4}`, in 0.1 s. In genus 0 every divisor of
   degree 0 is principal (Riemann-Roch), so `N_q = 1` with no order search and the
   `"PerFactor"` stage runs on the one-point model too: it is complete there and never
   builds the field of all residues (`1/((x - 2^(1/3)) Sqrt[x^2 + 1])`: a degree-6
   residue polynomial, past 300 s in the `"QBasis"` stage, 14 s now). The `"PerFactor"` stage takes one factor `q` of the residue polynomial
   at a time, over `Q(gamma)`. It tests the per-value divisor `Delta(gamma) - kappa P`
   once, at its only possible order. If every factor passes, its answer or certificate
   is final; otherwise it gives no verdict. The `"QBasis"` stage is complete. It groups
   the factors whose roots are tied by Q-linear relations, found by LLL on the
   numerical residues. A spurious relation only merges groups, and a group's
   certificate is rerun with all factors together. Then, for each Q-basis divisor
   `delta_j = A_j - B_j`:
   - it computes the only possible order `N_j` by reduction at two good primes, and
     unequal prime-to-pq parts are a `"NonTorsion"` certificate;
   - it runs one weighted test at `N_j`, and failure is a `"NotPrincipal"` certificate.

   When the field of all residues is larger than the field of one residue, the stage
   first tries Trager's trace functionals over `Q(gamma)` (`"Stage" -> "Trace"`). Any
   Q-linear functional maps the Q-basis divisors to a torsion divisor when the
   integral is elementary, so one of infinite order is a `"NonTorsion"` certificate
   (`"Functional" -> "Trace"`), and no splitting field is needed. A group whose field
   may have degree above `"GroebnerFieldDegreeMax"` (default 720) is a `"Decline"`,
   `"Reason" -> "ResidueFieldTooLarge"`.
5. **Remainder.** It computes `r - Sum_j (beta_j/N_j) du_j/u_j` exactly. This is zero
   (`"Elementary"`) or a nonzero holomorphic differential (`"NonzeroRemainder"`).

The record keys:

| Key | Content |
|---|---|
| `"Curve"`, `"Model"` | `{Y^m == G}`; `<|"Type" -> "Cab", "Frame", "Variables", "Relation", "Weights", "WeightMatrix"|>`, or the `"OnePoint"` record of `Trager\`OnePointModel` |
| `"Residues"`, `"QBasis"` | all residues; a Q-basis `beta_j` of their span (also after the `"PerFactor"` stage, which never builds the field of all residues: computed for the record, `Missing["NotComputed"]` past `"GroebnerFieldDegreeMax"`) |
| `"Divisors"` | `{A_j, B_j}` as lists `{residue, multiplicity}` (`"PerFactor"`: `{{gamma, 1}}, {{Infinity, kappa}}`) |
| `"Ideals"`, `"Orders"` | the bases of `I(N_j A_j)`, `I(N_j B_j)`; the `N_j` |
| `"Bases"`, `"Weights"`, `"Degrees"` | the reduced basis of the tested ideal; its least pole order; its degree |
| `"Generators"`, `"LogPart"` | `u_j`; `Sum_j (beta_j/N_j) Log[u_j]` in `x` and the radical |
| `"AlgebraicPart"`, `"Remainder"`, `"Antiderivative"` | the Hermite part; the holomorphic remainder; the whole antiderivative (with the rational part) |
| `"Verdict"`, `"Certificate"` | `"Elementary"` / `"NotElementary"` / `"Decline"`; `{"Principal", ...}`, `{"NonTorsion", <|"Primes" -> {p, q}, "OrdersModP" -> {n_p, n_q}, ...|>}` (both primes and both reduction orders), `{"NotPrincipal", ...}`, `{"NonzeroRemainder", ...}`, `{"PoleAtInfinity", ...}` |
| `"Engine"`, `"Stage"`, `"Reason"` | `"GroebnerPerFactor"`, `"GroebnerQBasis"`, `"Hermite"`; the deciding stage; the reason of a decline |

The values use the fixed symbols `Trager\`Y`, `Trager\`z`, `Trager\`t` (residue-field
generator) and `Trager\`Z`. Two runs give the same record. The package loads itself on
the first call. Option `"Stages" -> {"QBasis"}` skips the per-factor stage.

The routines under their algorithm names:
- **`Trager\`ResidueDivisorIdeals[f, x]`** (or `[f, x, k]`) gives the Q-basis divisors
  as ideal pairs `{I(k A_j), I(k B_j)}`. The ideal of `e Delta(alpha)` is
  `<A^e, Y - Phi_e>`, with `Phi_e` the Hensel lift of `Y`.
- **`Trager\`WeightedOrder[m, G, x]`** gives the model and its weight matrix, or `None`.
- **`Trager\`PrincipalGenerator[gens, model]`** gives the criterion as
  `<|"Basis", "Generator", "Weight", "Degree", "Principal"|>`. The three-argument
  Hermite-form test `Trager\`PrincipalGenerator[F, B, I]` is unchanged.
- **`Trager\`GroebnerTorsionOrder[f, x]`** gives the two-prime order of each Q-basis
  divisor.

| Input | Result |
|---|---|
| `Trager\`GroebnerLogPart[Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1)), x, "Stages" -> {"QBasis"}]` | `"Orders" -> {3}`, `"Weights" -> {6}`, `"Degrees" -> {6}`, `"Generators" -> {(10 - 6 x + 12 x^2 + x^3 - 6 Y - 6 x Y)/(x - 2)^3}` (the order-3 divisor `2P`, `P = (2, 3)`, that the lexicographic search declined up to `k = 16`) |
| the odd part of `D[Log[(y - x - 2)^3/((y - 2 x + 1) (y - 3 x + 4)^2)], x]`, `y = Sqrt[x^3 - 2]` | `"PerFactor"` declines (residues `±1/2, ±1, ±3/2`, each per-value divisor of infinite order); `"QBasis"`: `beta = 1/2`, `N = 1`, `"Elementary"` |
| `Trager\`GroebnerLogPart[5/((x - 3) Sqrt[x^3 - 2]), x]` | `"NotElementary"`, `{"NonTorsion", <|"Primes" -> {7, 11}, ...|>}` |
| `Trager\`GroebnerLogPart[1/((x - 2) Sqrt[x^3 + 1]), x]` | `"NotElementary"`, `{"NonzeroRemainder", ...}` (torsion, `N = 6`, nonzero holomorphic remainder) |
| `Trager\`GroebnerLogPart[Sqrt[x^2 + 1]/(x^4 + 1), x]` | `"Elementary"` on the one-point model at `y/x -> 1` (Kauers' Example 2; genus 0, `O_P = Q[u1]`, `u1 = (x + y)/2`), `"Orders" -> {1, 1}` |
| `Trager\`GroebnerLogPart[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x]` | `"Elementary"`, `"Orders" -> {8}`, `"Weights" -> {8}`, `"Degrees" -> {8}` (one-point model at `(-1, 6)` after the ordinary point `0` is moved to infinity; semigroup `<2, 3>`) |
| `Trager\`GroebnerLogPart[(3 x - 3 (1 + x^3)^(1/3))/(2 (1 + x^3)^(2/3)), x]` | `"Elementary"`, two `"Components"` (the `y` part on the C_ab model at the branch point `-1`, the `y^2` part on a one-point model) |

**Several components and other radicals.** An integrand `Sum_i c_i(x) yh^i` with
several nonzero `c_i` is decided one component at a time: the integral is elementary
iff the integral of each component is (over `Q(zeta)` the components are the
eigencomponents of `yh -> zeta yh`, and an elementary integral projects onto an
elementary integral of each; Liouville's theorem does not depend on the constant
field). The record then has `"Components"` (one record each) and the summed
`"Antiderivative"`; a certificate is `{"Component", <|"Component" -> i, "Certificate" -> ...|>}`.
Nested radicals go through `Unnest` (`x = phi(u)` rational; an antiderivative maps
back, and is verified; a certificate transfers when the field is the same) and
several radicands through the Kummer split (each Kummer piece through one radical;
a piece alone in its class that is not elementary certifies `f`), as in Trager's
pipeline; the record has `"Reduction"` (`{"Unnest", u -> ...}` or `"Kummer"`).
**Algebraic constants (Galois descent).** An integrand over a number field
`K = Q(constants)` is reduced to integrands over Q, and the record has
`"Reduction" -> {"ConstantField", <|"Basis" -> {e_j}, "Substitution" -> x -> lambda u + mu|>}`:
1. When a radicand `b(x)` has coefficients outside Q, an affine change
   `x = lambda u + mu` with `b(lambda u + mu) = kappa b~(u)`, `b~` over Q, for every
   radicand: `mu` the translation killing the subleading coefficient (or 0) and
   `lambda` a root of a coefficient ratio, a translation alone and a real root first
   (`x - 2^(1/3) = u`; `x^3 + Sqrt[2] = Sqrt[2] (u^3 + 1)` at `x = 2^(1/6) u`). Then
   `b^q = (kappa^(1/n))^(q n) (b~^(1/n))^(q n)` as algebraic functions, and the answer
   maps back with `b~^(1/n) = b^(1/n)/kappa^(1/n)`.
2. The integrand `g = Sum_j e_j g_j`, `e_j` the tower basis of the field of its
   coefficients and `g_j` over Q (the denominator made free of the primitive element
   by its adjugate; the split is checked numerically).
3. `Integral g` is elementary iff every `Integral g_j` is: an automorphism `sigma` of
   `Qbar` fixes the `g_j`, so an elementary `g` makes every `sigma(g) = Sum_j sigma(e_j) g_j`
   elementary, and the matrix `(sigma(e_j))` is invertible. Each `g_j` is decided over
   Q; a certificate for one is `{"Component", ...}` for `f`; the antiderivatives
   combine and the sum is verified by `PossibleZeroQ`.

**Rational integrands** are the genus-0 case: Hermite reduction and Czichowski's
Groebner basis of `(D, A - t D')` for the logarithmic part
(`Integrate\`CzichowskiLogPart`), `"Engine" -> "Czichowski"`, `"Stage" -> "Rational"`
(with algebraic constants after the descent above). A component `c(x) yh^i` whose
radical is rational up to a locally constant `rho` (`Sqrt[x^2 (x^3 + 1)] Sqrt[x^3 + 1]/x`)
is `rho` times a rational integral.

Still declined, with the reason in `"Reason"`: `"ConstantField"` when no affine
change of `x` with a constant twist moves the curve to Q (`y^2 = x^3 - Sqrt[1 + Sqrt[2]] x + 1`,
whose j-invariant is not rational; a model over the number field would be needed),
or a nested radical with constants in the outer radicand; `"Compositum"` (a Kummer
class with several monomials: a general plane curve) and `"NestedRadicals"` (Unnest
does not flatten it), both because the residue ideals `<A^e, Y - Phi_e>` assume `Y`
is a radical (Trager's multiplication-matrix ideals of a general plane curve are not
connected to the one-point models); `"ResidueFieldTooLarge"`; and `"Integrand"`
(not algebraic, `Sqrt[x]^Sqrt[2]`). Time-outs are one-point models of genus 4 to 12
(`K = 3g + 1` Riemann-Roch spaces) and residue polynomials whose splitting field the
`"QBasis"` stage must build on a curve of genus 1.

### Trager`OnePointModel

**`Trager\`OnePointModel[y^m == G, {x, y}]`** (unreleased) is a one-point model of the
curve `y^m = G(x)` (`G` over Q, `y^m - G` absolutely irreducible and reduced): the
ring `O_P` of the functions whose only poles are at one rational place `P`, presented
so that the weighted-order criterion of `Trager\`GroebnerLogPart` applies. A C_ab
curve is its own model (`"Type" -> "Cab"`). Any other curve:

1. **The place.** A rational place at infinity when `m | deg G` and `lc(G)` is an
   `m`-th power (in `z = 1/x`, `y1 = y/x^(deg G/m)` the ordinary point `(0, lc^(1/m))`),
   else the first rational ordinary point `(a, y0)`, `G(a) = y0^m != 0`, among the
   rationals of height up to `tragerOption["OnePointPlaceSearch"]` (24), else a
   rational root `a` of `G` of multiplicity `r` prime to `m` (one totally ramified
   place: `x - a = c t^m`, `Y = t^r W(t)`, `L(K P)` from the ideal `P^(-K)`). Inside
   `Trager\`GroebnerLogPart` the ordinary point avoids the residue places when it can;
   otherwise `P` may be one of them, and the criterion decides the part of each
   divisor off `P` (`delta' - (deg delta') P`, whatever `deg delta'`). A residue place
   over the same `x` as such a `P` is a decline (`"PlaceConflict"`; the record's `"Reason"` reads `"Decline"`).
2. **Riemann-Roch.** `L(K P)`, `K = 3 g + 1`, is the part regular at infinity of the
   fractional ideal `(x - a)^(-K) <(x - a)^K, H_K>` (`H_K = (Y^m - Phi^m)/(Y - Phi)`,
   `Phi` the Hensel lift of `y0`), from the integral basis normalised at infinity. Its
   dimension `K + 1 - g` is asserted.
3. **The semigroup.** Row reduction of the Laurent pole parts at `P` gives one
   function of each pole order that is a non-gap; the `g` gaps are asserted. The
   minimal generators `n_1 < ... < n_s` (all `<= 3g`) give `u_i -> phi_i`, constant
   term 0 at `P`, scaled to a primitive integral numerator over a primitive
   denominator (`x + y`, not `(x + y)/2`).
4. **Miura's relations.** The order is the weight `w(u_i) = n_i`, ties broken by the
   exponent of `u_s`, then `u_(s-1)`, ..., `u_2`. The least monomial of each weight is
   standard; each minimal non-standard monomial `mu` has the relation
   `mu = Sum c_s sigma_s + c_0` read off the Laurent expansions (what is left in
   `L(0)` is the value at `P`), verified on the curve. These are the reduced Groebner
   basis of the kernel of `Q[u] -> O_P` (asserted: its leading monomials are exactly
   the non-standard ones), and standard monomials have distinct pole orders.

The record: `"Type" -> "OnePoint"`, `"Curve"`, `"Place"`, `"PlaceDegree"` (1),
`"Genus"`, `"Semigroup"`, `"Gaps"`, `"Conductor"`, `"Variables"` (`Trager\`u1`, ...),
`"Functions"`, `"Weights"`, `"Relations"`, `"WeightMatrix"`, `"StandardMonomials"`.
Option `"Place"` chooses the place: `Infinity` or `{Infinity, c}` (`y/x^(deg G/m) -> c`),
`{a, b}` (an ordinary point) or `{a, 0}` (a rational branch point of multiplicity prime
to `m`: the C_ab model of `x = a + 1/z`, `y = Y/z^k` when that curve is C_ab, as
`Trager\`GroebnerLogPart` frames it, with `"Chart"`). A curve with no rational place
found is a Decline record, `"NoRationalPlace"`: the
construction over `K(P)`, `deg P > 1`, with the descent of the generator, is not
implemented. Inside the decision, a residue ideal reaches `O_P` as the kernel of
`O_P -> F[x]/(M)`, `u_i -> phi_i(x, Phi) mod M` (`<M, Y - Phi>` the ideal of the
divisor off `P` and off the branch points), computed by the Buchberger-Moeller
algorithm, and the ideal quotient `(g a : b)` the same way.

| Input | Result |
|---|---|
| `Trager\`OnePointModel[y^3 == 1 + x^3, {x, y}]` | `"Place" -> {x -> Infinity, y/x -> 1}`, genus 1, `"Semigroup" -> {2, 3}`, `"Functions" -> {u1 -> x^2 + x y + y^2, u2 -> -1 + x^3 + x^2 y + x y^2}`, `"Relations" -> {7/3 - u1^3/3 + 3 u2 + u2^2}` |
| `Trager\`OnePointModel[y^3 == 1 + x^3, {x, y}, "Place" -> {-1, 0}]` | the C_ab model at the branch place: `"Chart" -> {z -> 1/(1 + x), Y -> y/(1 + x)}`, `"Relation" -> Y^3 - 3 z^2 + 3 z - 1`, `"Weights" -> {3, 2}` |
| `Trager\`OnePointModel[y^2 == x^2 + 1, {x, y}]` | genus 0, `"Semigroup" -> {1}`, `"Functions" -> {u1 -> x + y}`, `"Relations" -> {}` (the place `infinity_+`; `"Place" -> {Infinity, -1}` gives `u1 -> x - y`) |
| `Trager\`OnePointModel[y^2 == x^6 + x + 1, {x, y}]` | `"Place" -> {x -> Infinity, y/x^3 -> 1}`, genus 2, `"Semigroup" -> {3, 4, 5}`, four relations |
| `Trager\`OnePointModel[y^2 == -x^2 - 1, {x, y}]` | `"Decline"`, `"NoRationalPlace"` |

Tests: `tests/test_groebner_logpart.c`.

**Tracing the algorithm: `Trager`$VerboseLevel` (unreleased: Trager verbose).** Setting
`Trager`$VerboseLevel` prints the run of Trager's algorithm, stage by stage, as
`Method -> "Trager"`, `"TragerKauers"` or the Automatic cascade's Trager stages run it,
so that the run can be followed as in Trager's thesis.

- `False` or `0` (the default): nothing is printed. Every trace site holds its arguments
  (`tragerVerbose`, `HoldRest`), so nothing is computed either. On a battery of 30 Trager
  integrands the total CPU time is the same before and after the wiring, within noise.
- `True` or `1`: one header per stage with its key results, indented by the descent depth
  (nested `TragerIntegrate` calls, Kummer pieces, unnested images, constant splits), with
  the CPU seconds since the previous line. The stages are: the route (`xPowerReduce`,
  `KummerSplit`, `Unnest` with its change of variable, the general engine, the parameter
  and constant-field routes), the canonical form, each component's curve `Y^m = G` with its
  genus and `curveBasis` `{d, s, delta}`, `regularAtInfinityQ` and `shiftCurve`,
  `hermiteReduce`, `componentResiduePolynomial` (R(Z) and its factors), the choice of
  log-part construction, each divisor with its torsion order (genus 0: principal;
  otherwise the two good primes, the orders modulo each, the order N) and its generator,
  Kauers' ideal `J_q` and its least principal power, the exact verification, the
  back-substitutions (unshift, Kummer back, Unnest back), every presentation pass with
  what it kept (`realForm`, `collectLogArgs`, `presentLogs`, `PresentRootSums` with the
  continuity repair), and the answer with the total CPU time. A value longer than 240
  characters is cut to its first 200 and its leaf count.
- `2`: also the intermediate objects, every value in full: the factors of `G`, the divisor
  ideals (Hermite form and denominator) and their generators, the divisor specs, every good
  prime tried and the baby-step giant-step search modulo each, failed parameter
  specialisations, the integral basis of the general record, the sub-steps of `presentLogs`,
  the real jumps of the ArcTans before and after the continuity repair, and every
  `PossibleZeroQ[D[F, x] - f]` check with the leaf count of `F`.
- A failure is printed where it is thrown: its class (`NonElementary`, `Decline`,
  `Incomplete`, `Unimplemented`, `Internal`), its reason (for `NonElementary`, the
  certificate) and the stage after which it was thrown.

The output is `Print` on stdout, an opt-in diagnostic rather than a message, so `Quiet`
does not silence it. The answer is the same at every level. The general-curve engine
traces the same way: `Block[{Trager`$GeneralCurves = True, Trager`$VerboseLevel = True},
Trager`Private`tragerIntegrateGeneralSurface[f, x, "Trager"]]` prints the radical atoms,
the primitive element theta and the curve F(x, y), then the general record (genus, delta,
E, the shift), the Hermite reduction, the residue norm and R(Z), and the log part.

An excerpt of the level-1 trace of
`Integrate[Sqrt[4 - (x - 1) (Sqrt[x^2 + 4] - x)]/Sqrt[x^2 + 3], x, Method -> "Trager"]`
(`w`, `z`, `Y`, `Z` are the run's fresh symbols):

```
  Trager: TragerIntegrate   [0.003 s]
      integrand = Sqrt[4 - (-1 + x)*(-x + Sqrt[4 + x^2])]/Sqrt[3 + x^2]
    Trager: route: Unnest (UnnestRadicals: Moebius flattening, Euler parametrisation of a conic)   [0.005 s]
        image g(u) = (2*Sqrt[(8 + 4*w + 2*w^2)/w^2]*(1 - (-4 + w^2)/(2*w^2)))/Sqrt[(16 + 4*w^2 + w^4)/w^2]
        back = ... w -> x + Sqrt[4 + x^2] ...
      Trager: route: KummerSplit (f = Sum g M)   [0.004 s]
          Kummer classes = 1
        Trager: canonical form (Validate.m): f = Sum a_i(x) y^i, y^n = g   [0.002 s]
            y = Sqrt[8 - 4*w + 2*w^2]
        Trager: curve Y^m = G (Reduce.m, Genus.m, Basis.m)   [0.001 s]
            genus = 0
            curveBasis {d, s, delta} = {{1, 1}, {0, (-1 + w)/(4 - 2*w + w^2)}, {0, 1}}
        Trager: regularAtInfinityQ False -> shiftCurve: x = a + 1/z, Y = Y1 z^(-k)   [0.001 s]
            a = 1
            k = 1
            G(z) = 2 + 6*z^2
        Trager: hermiteReduce (Hermite.m)   [0.002 s]
            algebraic part v = -(Y/(1 + z))
        Trager: componentResiduePolynomial (Residues.m)   [0.001 s]
            R(Z) = 1 - (5*Z^2)/2 + Z^4
            factored = {{2, -1}, {-2 + Z^2, 1}, {-1 + 2*Z^2, 1}}
        Trager: torsion   [0.006 s]
            genus 0: every degree-0 divisor is principal, N = 1
        Trager: route   [0.025 s]
            construction = Orbit
        Trager: verification: r - Sum (orbit log terms) = 0 exactly (kauersResidual)   [0.012 s]
        Trager: presentation: presentLogs   [0.034 s]
            kept: 235 -> 102 leaves
      Trager: Kummer back: the pieces' answers summed   [0.062 s]
    Trager: back-substitution (Unnest back)   [0.001 s]
    Trager: verification of the presented answer in x   [0.032 s]
        PossibleZeroQ[D[F, x] - f] = True
  Trager: descent returns   [0.000 s]
      value = -1/2*(Sqrt[4 - (-1 + x)*(-x + Sqrt[4 + x^2])]*(4 - 2*(x + Sqrt[4 + x^2]) + ... <<221 leaves>>
      total CPU seconds = 0.473
```

### Tracing the integration methods: `$VerboseLevel` (unreleased: method verbose levels)

Four more methods trace their runs the way `Trager`$VerboseLevel` does, each under its own
symbol in its package's context:

| Symbol | Method |
|---|---|
| `Bertrand`$VerboseLevel` | `Method -> "Bertrand"` and the cascade's Bertrand stage |
| `GeneralisedGoursat`$VerboseLevel` | `Method -> "GeneralisedGoursat"` and its cascade stage |
| `GeneralisedGunther`$VerboseLevel` | `Method -> "GeneralisedGunther"` and its cascade stage |
| `LaurentReduction`$VerboseLevel` | `Method -> "LaurentPolynomialReduction"` |
| `ParallelMixed`$VerboseLevel` | `Method -> "ParallelMixedTower"`, its cascade stage and the special-function stage |

All five share Trager's semantics. They also share its code:
`src/internal/algebraic/MethodVerbose.m` (package `MethodVerbose``) holds the printing,
nesting, clock and elision. Each method keeps a few `HoldRest` wrappers that pass the
method's name and the value of its level symbol. Trager's own helpers (`tragerVerbose`,
`tragerVerboseNest`, ...) are now wrappers on the same functions, under their old names.

- **Levels.**
  - `False` or `0` (the default): nothing is printed. Every trace site holds its arguments,
    so nothing is computed either. The off cost of a site is two comparisons:
    `v =!= False`, and no enclosing traced run.
  - `True` or `1`: one header per stage with its key results and the CPU seconds since the
    previous line, indented by depth.
  - `2`: also the intermediate objects. GeneralisedGoursat and GeneralisedGunther then print
    every internal `stage[...]` with its value and leaf count.
- **Elision.** Below level 2, a value longer than 240 characters is cut to its first 200
  characters and its leaf count. A package's private symbols print without their context:
  `x$67`, not ``GeneralisedGoursat`Private`x$67``.
- **Failures.** A decline or a certificate prints its class, its reason and the stage it
  came after.
- **Total.** The outermost level ends with the value returned and the total CPU seconds.
- **Output.** Output is `Print`, so `Quiet` does not silence it. The answer is the same at
  every level.

**Nesting.** While a traced method runs, its level is inherited by every method it calls
(`MethodVerbose`$TraceActive`). So another method's machinery prints its sub-stages under
the caller's, indented one level more and printed once, without that method's flag:

- Trager's presentation pipeline under `GuntherPresent`.
- Trager's verification of a Bertrand candidate.
- A Trager descent called from ParallelMixedTower's Kummer pieces.

Bertrand runs on Trager's machinery: `canonicalForm`, `realForm`, and the failure protocol
`throwDecline` / `throwNonElementary`. So `Trager`$VerboseLevel` used to trace it in the
cascade. Bertrand's entry (`btDescent`) now turns Trager's flag off for the run, and
Bertrand is traced only by `Bertrand`$VerboseLevel`. Trager's flag still traces nothing of a
GeneralisedGunther run: Trager's presentation pipeline traces itself only inside a traced
run.

**GeneralisedGoursat.** The run prints, in order:

- The classification: Sqrt / Cbrt / Qrt, the radicand, the eigencomponents.
- For each component, its Hermite reduction.
- The symmetry reduction:
  - for a square root, Goursat's involutions as Moebius maps `S(t)`, each with its conic
    descent `X(t)`, the uniformiser and the reduced rational integrand;
  - the order-3 substitution when j = 0;
  - for a cube root, the Hessian-root uniformisers;
  - for a fourth root, the binomial uniformisers.
- The residual's Hermite reduction and its kind (zero, second kind: a certificate, or third
  kind), and the second level.
- The chain-rule verification of the deferred answer (`Verify.m`).
- The rational integrals (`RatInt.m`) and the map back to `x`.
- Under `GoursatPresent`, the presentation candidates with their leaf counts, which ones
  verify, and the continuity repair.

The answered case below is `Integrate[(t^2 - 1)/((t^2 + 1) Sqrt[t^4 + 1]), t, Method -> "GeneralisedGoursat"]`
at level 1 (excerpt):

```
  GeneralisedGoursat: classification (Q(x, R^(1/n)))   [0.002 s]
      type = Sqrt
      R = 1 + t^4
  GeneralisedGoursat: Hermite reduction (Hermite.m): F dt/y^k = d(A y^(n-k)) + (P + N/Ds) dt/y^k   [0.001 s]
      A = 0
      reduced P + N/Ds = (-1 + t^2)/(1 + t^2)
  GeneralisedGoursat: Goursat involution (Moebius map) S(t) = (N t - M)/(L t - N)   [0.001 s]
      S(t) = t^(-1)
      order = 2
      anti-invariant part F_m = (-1 + t^2)/(1 + t^2)
      descent X(t) = (1 + t^2)/t
  GeneralisedGoursat: conic descent: Integral G(x) dx/v on v^2 = Q(x), x = X(t), uniformised (euler)   [0.002 s]
      Q(x) = -2 + x$67^2
      uniformiser m(t, y) = (-1 - t^2 + y$3)/t
      reduced rational integrand rho(m) = 2/(2 + m$67^2)
  GeneralisedGoursat: Hermite reduction of the residual and its kind   [0.000 s]
      kind = zero (elementary)
  GeneralisedGoursat: verification (Verify.m): chain rule on the deferred answer   [0.005 s]
      verified = True
  GeneralisedGoursat: reduced rational integral (RatInt.m, route Integrate)   [0.002 s]
      antiderivative = Sqrt[2]*ArcTan[m$67/Sqrt[2]]
  GeneralisedGoursat: map back: the rational integrals in the uniformisers, read in x   [0.000 s]
      antiderivative = Sqrt[2]*ArcTan[(-1 - t^2 + Sqrt[1 + t^4])/(Sqrt[2]*t)]
  GeneralisedGoursat: GoursatIntegrate returns   [0.000 s]
      total CPU seconds = 0.016
  GeneralisedGoursat: presentation candidate   [0.005 s]
      leaves = 31
      verified = True
  GeneralisedGoursat: GoursatPresent returns   [0.000 s]
      value = -(Sqrt[2]*ArcTan[(Sqrt[2]*t)/(1 + t^2 + Sqrt[1 + t^4])])
```

`1/Sqrt[t^3 - 1]` prints `kind = second-kind (not exact, no residues: a certificate of
non-elementarity)`. `1/Sqrt[t^5 + 1]` prints `Decline thrown`, `reason = unsupported
radicand` and the stage it came after.

**GeneralisedGunther.** The run prints, in order:

- The field (`Field.m`): the radical, the base field (Q, Q(params) or Q(theta)) and the
  eigencomponents.
- For each twist j: the polynomial radicand, the Hermite step, a Moebius map for a pole at
  infinity, and the residue polynomial's factors with their degrees.
- For each fibre, the integer N:
  - for n >= 3, the Riemann-Hurwitz bound with its terms;
  - for n = 2, the good primes, the orders `N_p` and the valuation test of Corollary 6.6.
- The Padé reconstruction of `u = A/(B y^j)` that succeeded (level 2 adds each N that did
  not).
- The remainder, the answer construction and the verification.
- Under `GuntherPresent`, the passes of Trager's pipeline, indented, then the kept form.

The answered case below is `Integrate[(x - 1)/((x + 2) Sqrt[x^3 - 1]), x, Method -> "GeneralisedGunther"]`
at level 1 (excerpt):

```
  GeneralisedGunther: residues: the factors a(z) of the residue polynomial (lambda = residue^n)   [0.001 s]
      factors = {4 + gz}
  GeneralisedGunther: orders modulo good primes (n = 2)   [0.043 s]
      good primes = {5, 7, 11}
      N_p = {3, 3, 3}
  GeneralisedGunther: Corollary 6.6 valuation test   [0.000 s]
      torsion compatible = True
  GeneralisedGunther: Pade reconstruction (Pade.m) of u = A/(B y^j) at N = 3   [0.004 s]
      A = -2/3 + (4*x)/3 - (2*x^2)/3
      B = 1
  GeneralisedGunther: verification: PossibleZeroQ[D[F, x] - f] (x complex)   [0.008 s]
      verified = True
  GeneralisedGunther: GuntherIntegrate returns   [0.000 s]
      value = RootSum[4 + #1^2 &, (Log[(-2/3 + (4*x)/3 - (2*x^2)/3)/Sqrt[-1 + x^3] - #1]*#1)/6 &]
    Trager: presentation: realForm (presentReal)   [0.012 s]
        kept: 49 -> 44 leaves
    Trager: presentation: collectLogArgs   [0.013 s]
        kept: 44 -> 21 leaves
  GeneralisedGunther: GuntherPresent returns   [0.000 s]
      value = (-2*ArcTan[(3*Sqrt[-1 + x^3])/(-1 + x)^2])/3
```

A decline prints the class and the reason of the throw. For example, `1/Sqrt[x^3 + 1]`
prints `No (not a reduced sum of pullbacks) thrown`, `reason = holomorphic remainder is
non-zero`.

**Bertrand.** The run prints, in order:

- The hyperelliptic model (`Model.m`): `f`, the genus, `w`. For an even degree it also
  prints the Weierstrass point moved to infinity and the odd model.
- The Hermite reduction `U`, `P`, `Q`.
- The log part. Either:
  - the per-orbit construction (each orbit's field and order), with the trace certificate;
    or
  - the Q-basis construction: `R(Z)`, the residue field, the residues and their Q-basis,
    and the basis divisors in Mumford representation `{A, B}`.
- Torsion by Cantor arithmetic: the good primes and the Weil bounds, then for each divisor
  the order at the first prime and the candidate order at the second.
- Each generator `u + v w`.
- The residual check.
- The candidates with their leaf counts, and their verification (Trager's check, indented
  under Bertrand).
- The continuity repair.

The non-elementary case below is `Integrate[1/((x - 2) Sqrt[x^3 + 1]), x, Method -> "Bertrand"]`
at level 1 (excerpt):

```
  Bertrand: hyperelliptic model (Model.m): f0 = A + B w, w^2 = f squarefree   [0.001 s]
      f = 1 + x^3
      genus = 1
  Bertrand: basis divisors E_i in Mumford representation {A, B} (A | B^2 - f)   [0.001 s]
      E = {{-2 + x, 3}}
  Bertrand: torsion by Cantor arithmetic (Torsion.m): good primes (first two fix the order, the rest screen it)   [0.002 s]
      primes = {5, 7, 11, 13, 17}
  Bertrand: torsion order of E_1   [0.004 s]
      order at p1 (p = 5) = 6
      candidate order (killing it at p2 = 7; Infinity: none) = 6
  Bertrand: generator of n E (LogPart.m: half-gcd of A^n and the Hensel lift; N(u + v w) = c A^n)   [0.008 s]
      u = -270 + 162*x - 324*x^2 - 27*x^3
      v = 162 + 162*x
  Bertrand: residual check: P/(Q w) - Sum c dLog = T/w at g + 1 points   [0.000 s]
      T vanishes = False
  Bertrand: NonElementary thrown   [0.000 s]
      reason = a nonzero holomorphic differential remains after the logarithmic part
      after stage = residual check: P/(Q w) - Sum c dLog = T/w at g + 1 points
  Bertrand: BertrandIntegrate returns   [0.000 s]
      total CPU seconds = 0.020
```

**ParallelMixedTower.** The run prints, in order:

- The pre-passes: `u = x^k`, a kernel substitution, the Kummer split.
- The mixed tower built: its transcendental generators with their derivatives, the
  algebraic generator `y^m = q`, and its height. The integrand is shown as a pair on the
  tower.
- Then, one level deeper, each solve on a tower:
  - the rung of the retry ladder;
  - the analysis: determined logarithms, RootSum logands, special logands, units and
    S'-units;
  - the ansatz: the denominator, the degree bounds and whether they are proved, the special
    exponents, the candidate logarithms and special logands, and the unknown count;
  - the linear system: its size, the route, the solve CPU seconds, and whether it was
    solved;
  - the solution;
  - the real form of the logarithmic part.
- The verification, with the branch unit `u` such that `D[F] = u f`.
- For a certificate, its confirmation by an independent decider.
- A decline or certificate, with its reason. A Liouville certificate names the non-constant
  residue and its prime.

The answered case below is `Integrate[Sqrt[x + Sqrt[x]], x, Method -> "ParallelMixedTower"]`
at level 1 (excerpt):

```
  ParallelMixedTower: mixed tower built (BuildTower, structure theorem)   [0.004 s]
      transcendental generators = {u28}
      derivatives D g = {1/(2*u28)}
      algebraic generator = y^2 = u28 + u28^2
      height (generators + radical) = 2
    ParallelMixedTower: ansatz (Step 15, Algorithm 6): V = Sum c_k monomial/D, plus gamma_i Log[unit_i] + beta_i Log[special_i]   [0.002 s]
        denominator D = 1
        degree bounds = {3}
        bounds proved (Prop. 8.11) = True
        unknowns = 9 (8 coefficients, 1 unit logs, 0 special logs)
    ParallelMixedTower: linear system (over one number field: AnsatzSystem, exact row reduction)   [0.003 s]
        size = 9 equations x 9 unknowns
        solve CPU seconds = 0.003
        result = solved
    ParallelMixedTower: solution   [0.000 s]
        rational part V = {0, (-3 + 2*u28 + 8*u28^2)/12}
        log coefficients gamma, beta = {1/8}
  ParallelMixedTower: verification: PossibleZeroQ[D[F, x] - u f], x complex, u in {1, -1, I, -I}   [0.006 s]
      unit u = 1
  ParallelMixedTower: ParallelMixedTower returns   [0.000 s]
      value = (Sqrt[Sqrt[x] + x]*(-3 + 2*Sqrt[x] + 8*x))/12 + Log[1 + 2*Sqrt[x] + 2*Sqrt[Sqrt[x] + x]]/8
      total CPU seconds = 0.022
```

The other cases print as follows:

- `E^x/x` prints `NonElementary returned`, `reason = the residue ... at the prime x is not a
  constant`, and then `certificate stands`.
- A tower that cannot be built prints `Decline returned`, `reason = tower construction
  failed`.

The `"Verbose" -> True` option of `ParallelMixed`ParallelIntegrateMixed` is unchanged. It is
the separate, SymPy-comparable trace of the research code.

Tests: `bertrand_verbose_tests`, `goursat_verbose_tests`,
`integrate_gunther_verbose_tests` and `parallelmixedtower_verbose_tests` (integrate-family).
Each checks four things:

- nothing is printed when the trace is off, including under Trager's flag;
- the stage headers of answered, certified and declined cases;
- the level-2 objects;
- the answers are the same at levels 0, 1 and 2.

### Integrate`Bertrand

`Integrate[f, x, Method -> "Bertrand"]` (and `Integrate\`Bertrand[f, x]`, which
returns the failure lists instead of leaving the call unevaluated) integrates a
rational function of `x` and one square root `Sqrt[b(x)]`, `b` in Q(x), by
Bertrand's algorithm (L. Bertrand, *On the implementation of a new algorithm for
the computation of hyperelliptic integrals*, ISSAC '94). It is Risch-Trager
specialised to the hyperelliptic curve `y^2 = f(x)`, with the Jacobian handled in
Cantor's Mumford representation `[a, b]` (polynomial gcds instead of Trager's
matrices of polynomials). Source: `src/internal/bertrand/` (8 files, `bt`-prefixed,
on Trager's field layer). Decision predicate: `Bertrand\`ElementaryIntegralQ[f, x]`.

**Scope.** One square root over Q(x) whose squarefree part `f` has degree >= 3
(genus >= 1). Out of scope, it declines (`{"failed", reason}`) and the cascade
moves on to Trager: genus 0, other radicals, several radicands, symbolic
parameters, algebraic or complex constants.

**Nested radicals (v0.6984).** A nested radical (`Sqrt[x^3 + Sqrt[x]]`,
`Sqrt[1 + (1 + x^2)^(5/2)]`) first goes through Trager's unnesting pre-pass
(`src/internal/algebraic/Unnest.m`): exact rational changes of variable
`x = phi(u)` (the Moebius flattening, the Euler parametrisation of a conic) turn it
into flat radicals in `u`. When the image is again one square root of genus >= 1,
Bertrand integrates it, the answer is mapped back through the literal generators
and returned only when `PossibleZeroQ[D[F, x] - f]` confirms it. A certificate for
the image is reported (`"after unnesting the radicals: ..."`) only when the change
of variable keeps the integrand's field, as in Trager. An image of genus 0, or a
nesting the pre-pass cannot flatten, is a decline. In the Automatic cascade the early
Bertrand stage ("08a") still excludes nested radicals. They reach Bertrand at the
nested-radical stage "16a", before Trager (v0.6985, below).

**Algorithm.**
1. *Model.* `integrand = A + B w`, `w^2 = f` squarefree (`w = Y/s` for `Y^2 = s^2 f`).
   `A` is integrated as a rational function. Degree `2g + 1` is Bertrand's setting
   (one place at infinity). For degree `2g + 2`, a root `a` of `f` goes to infinity
   (`x = a + 1/t`, `w = W/t^(g+1)`): a rational root when there is one, otherwise a
   root `theta` of the lowest-degree irreducible factor, and the rest of the
   pipeline runs over Q(theta).
2. *Hermite reduction*, specialised: one extended gcd per squarefree layer of the
   denominator, branch places included (`d(C w / V^k)`). Then the place at infinity
   is reduced with `d(x^k w)`. A leftover of degree `g .. 2g - 1` is a pole of order
   `>= 2` at infinity, a second-kind certificate.
3. *Residues* `R(z) = S(z^2)`, with `S(W) = Res_x(W Q'^2 f - P^2, Q)`. The residue
   field and the integer Q-basis come from Trager's `residueField` and `qBasis`; over
   Q(theta), the absolute field of the norm is used. The residues come in pairs
   `+-r`, and the places of `-r` are the conjugates of those of `r`. So each basis
   divisor is `D_i = E_i - sigma(E_i)`, with `E_i` effective and semi-reduced, built
   by Hensel lifting and CRT. No reduction is needed in characteristic 0.
4. *Torsion order* of each `E_i`, by Cantor's composition and reduction over
   GF(p).
   - The order `o1` at the smallest good prime comes from baby-step giant-step with
     a geometrically grown bound, `O(Sqrt[order])`, capped by the Weil bound.
   - Reduction is injective on torsion at an unramified `p > 2`, so a torsion
     divisor has order `o1 p1^a`, for the least `a` with `(o1 p1^a) E = 0` at `p2`.
     If no `a` up to `log_p1` of the Weil bound works, that is a certificate.
   - The candidate must also vanish at 3 further screening primes. One that does not
     is refuted, which is also a certificate. This stops a coincidental candidate
     from reaching the characteristic-0 generator, whose cost grows with `n`.
   - The paper's two-order comparison is `btCombineOrders`, corrected: the paper
     strips the wrong prime from each order.
   - When the field of all residues is large (the product of the factorials of the
     factor degrees of `R` exceeds 8, Trager's rule), Trager's per-orbit
     construction runs first, over `Q(alpha)` for each irreducible factor `q` of `R`.
     It gives `RootSum[q, alpha |-> alpha/n Log[(u + v w)/(u - v w)]]`, halved for an
     even `q`.
   - An orbit divisor of infinite order is not a certificate by itself. Trager's
     trace certificate is tried next, over the field of one residue. The complete
     Q-basis construction is the fallback.
5. *Generator.* `n E_i` is principal iff one extended Euclidean algorithm on
   `(A^n, B_n)`, with `B_n` the square root of `f` mod `A^n`, stops at a remainder of
   degree `<= n deg A / 2` whose cofactor gives `u + v w` with `u^2 - f v^2 = c A^n`.
   The degree bounds force the stopping index, so failure proves `n E_i`
   non-principal. This replaces the paper's `NTimesDivi`, which carries the
   function through `n` Cantor steps. The log term is
   `beta_i/n Log[(u + v w)/(u - v w)]`, or `2 beta_i/n Log[u + v w]` when the norm is
   constant.
6. *Verification.* The remainder minus the log part must be exactly 0 over the
   residue field. When the construction is right this residual is `T/w` with
   `deg T <= g - 1`, so it is tested at `g + 1` integer points, and a nonzero value
   is confirmed by the full normal form. Otherwise it is a holomorphic differential `T/w`,
   `deg T <= g - 1`, which is a certificate; any other shape is an internal error.
   The assembled answer is presented as the smaller of the two equivalent log forms
   (ratio, or `2 c Log[u + v w] - c Log[norm]`), with Trager's `realForm` for
   complex residues. It is checked with `PossibleZeroQ[D[F, x] - f]` before it is
   returned. An answer with an `ArcTan` then goes through the continuity repair the
   radical engine, GeneralisedGoursat and GeneralisedGunther share
   (`RootSumPresent\`PresentContinuous`, 4 CPU s, `btOption["RepairTime"]`): the
   real form of a conjugate log pair, `ArcTan[x Sqrt[1 + x^3]/(x - 1)]`, jumped by
   `Pi` at `x = 1` where the integrand is smooth, and is now
   `ArcTan[(1 - x - x Sqrt[1 + x^3])/(1 - x + x Sqrt[1 + x^3])]`, verified again
   (adversarial fixes B, unreleased). An answer that keeps a `RootSum` (an orbit term
   over a complex residue field) goes through `RootSumPresent\`PresentRootSums`
   instead (`btOption["RootSumTime"]`, 10 CPU s): its small `RootSum`s written as
   real terms and repaired. In the cascade each pass gets at most what is left of
   `$BertrandCascadeBudget`, and an answer that `RootSumPresent\`RealJumps` still sees jump
   (an `ArcTan`, or `c Log[a]` with `c` not real crossing the cut of `Log`) is declined, so the
   later stages answer; `Method -> "Bertrand"` keeps it.

**Generator budget** (v0.7397). One generator of `n E` (the Hensel lift and the half-gcd of
degree `n deg A`) has at most `btOption["GeneratorTime"]` (30) CPU seconds; past them the
run declines with the multiple and the degree of the field. Appendix A.1,
`(39 x^2 + 9 x - 1)/Sqrt[x^6 + 4 x^4 + 10 x^3 + 4 x^2 - 4 x + 1]`, has no rational
Weierstrass point: its model is over a field of degree 6, and `78 E` there gives
`{"failed", "the generator of 78 E over a field of degree 6 was not built within 30 CPU
seconds ..."}` in 30 s, where it did not return in minutes. With `"Cascade"` it declines at
once (`no rational Weierstrass point`), and the Trager stage answers.

**Examples** (the paper's Sec 3):

| input | output |
|---|---|
| `Integrate[(5x^9-5x^6+9x^5-5x^4-x^2+1)/((x^5-x^2+x-1) Sqrt[x^5+x-1]), x, Method -> "Bertrand"]` | `2 Sqrt[-1 + x + x^5] + Log[(x - Sqrt[-1 + x + x^5])/(x + Sqrt[-1 + x + x^5])]` |
| `Integrate[(2+21x^5+12x^2+5x^4+2x-3x^3)/(2 x Sqrt[x^3+1]), x, Method -> "Bertrand"]` | `(-1 + x + 3 x^2) Sqrt[1 + x^3] - 1/3 Log[x^3] + 2/3 Log[1 - Sqrt[1 + x^3]]` |
| `Integrate[1/((x^2+1) Sqrt[x^5-x-1]), x, Method -> "Bertrand"]` | unevaluated, `Integrate::nonelem` (orders 5 mod 3 and 71 mod 5) |
| `Integrate[(x^2-1)/((x^2+1) Sqrt[x^4+1]), x, Method -> "Bertrand"]` | `-ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]` (a root over Q(theta)) |
| `Integrate[x/Sqrt[x^4-1], x, Method -> "Bertrand"]` | `1/2 Log[x^2 + Sqrt[-1 + x^4]]` (a rational root) |
| `Integrate[1/(2 Sqrt[x^2+10x-96 Sqrt[x]-71]), x, Method -> "Bertrand"]` | `1/8 Log[10001 + 3124 x - 1408 x^(3/2) + ... + Sqrt[-71 - 96 Sqrt[x] + 10 x + x^2] (781 - 528 Sqrt[x] + ...)]` (nested, unnested by `x = u^2`) |
| `Integrate[1/Sqrt[x^3+Sqrt[x]], x, Method -> "Bertrand"]` | unevaluated, `Integrate::nonelem` (first kind after unnesting) |

The genus-9 example of the paper's Sec 3.3 takes 0.11 s (Trager 0.38 s; the paper
reports 20 s for its Maple implementation and 4350 s for Maple's Trager). Benchmark
269 (`benchmarks/269-hyperelliptic-bertrand/`) compares it with Trager and
GeneralisedGoursat on one corpus.

#### Bertrand`BertrandData

`Bertrand\`BertrandData[f, x]` runs the stages of Bertrand's algorithm on `f` and
returns their results as an Association instead of an antiderivative
(`src/internal/bertrand/Data.m`). Keys, each present only when its stage ran:

| Key | Value |
|-----|-------|
| `"Genus"`, `"Curve"`, `"w"` | genus, the squarefree radicand `f` (`w^2 = f`), `w` in the integrand's radical |
| `"RationalPart"`, `"B"` | integrand = `RationalPart + B w` |
| `"OddModel"`, `"ModelVariable"` | `F(t)` of the odd model `W^2 = F(t)` and `t` (`f` and `x` for odd degree) |
| `"WeierstrassPoint"`, `"Transformation"`, `"WeierstrassPolynomial"` | the root `a` moved to infinity and `x -> a + 1/t` (`Infinity`, `None` for odd degree); the irreducible factor `a` is a root of, when `a` is not rational |
| `"Hermite"` | `{U, P, Q}`: `B w dx = d(U w) + P/(Q w) dx` on the model |
| `"ResiduePolynomial"`, `"ResidueField"`, `"Residues"`, `"QBasis"` | `R(Z)`, `"Q"` or the field's minimal polynomial, the residues, their Q-basis |
| `"Divisors"` | the basis divisors `E_i` in Mumford form `{A, B}` |
| `"GoodPrimes"`, `"OrdersModP"`, `"CandidateOrders"` | the good primes, `<|p -> order of E_i mod p|>` per divisor, the only possible order `n_i` (`Infinity`: none, or refuted at a further prime) |
| `"Generators"`, `"LogCoefficients"` | `{u, v}` with `u + v w` of divisor `n_i E_i` (`None` when not principal), and `beta_i/n_i` |
| `"Verdict"`, `"Reason"` | `"Elementary"`, `"NonElementary"`, `"Declined"` or `"Failed"`, with the reason |

Two differences from the integrator: the log part is always the Q-basis
construction (no per-orbit construction first), and the order of each `E_i` is
computed at every good prime. Field elements are explicit algebraic numbers, and no
symbol of a `Private` context appears (`t` and `Z` are minted by `Unique` in the
caller's context).

```
In[1]:= d = Bertrand`BertrandData[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x];
In[2]:= {d["Divisors"], d["CandidateOrders"], d["Verdict"]}
Out[2]= {{{t3, -1}}, {16}, Elementary}
In[3]:= d = Bertrand`BertrandData[1/((x^2 + 1) Sqrt[x^5 - x - 1]), x];
In[4]:= {First[d["OrdersModP"]][3], d["CandidateOrders"], d["Verdict"]}
Out[4]= {5, {Infinity}, NonElementary}
```

Tests: `tests/test_bertrand_data.c`.

### Integrate`Bronstein

`Integrate[f, x, Method -> "Bronstein"]` (and `Integrate\`Bronstein[f, x]`)
integrates an elementary function built from rational operations, logarithms,
exponentials and ONE radical `y = P^(1/n)`, where the radicand `P` involves the top
transcendental monomial θ of the tower. Examples are `Sqrt[x + Log[x]]`,
`(x + E^x)^(1/3)` and `Log[1 + E^x]^(1/3)`. This is M. Bronstein, *Integration of
elementary functions*, J. Symbolic Computation 9 (1990) 117–173, Part 2,
restricted to n-th roots. The design is in `src/internal/bronstein/BRONSTEIN_PLAN.md`.

**Hand-offs.** Other integrands are routed elsewhere:
- one without a radical goes to `Integrate\`RischTranscendental`;
- one without a Log/Exp kernel goes to `Method -> "Trager"`;
- one whose radicand is a Möbius function of x is changed to the variable
  `u = P^(1/n)`, which removes the radical.

All of these are verified like the main path.

**Tangents as hypertangent monomials (v0.6929).** An integrand whose trigonometric content
is `Tan`/`Cot` of one argument and/or `Tanh`/`Coth` of one argument (even powers of
`Sec`, `Cos`, `Csc`, `Sin`, `Sech`, `Cosh` are first written through them) is integrated
with `t = Tan[u]` (`D t = u' (1 + t^2)`) or `t = Tanh[u]` (`D t = u' (1 - t^2)`) as a
monomial of the tower, before any `TrigToExp` (`src/internal/bronstein/Hypertangent.m`):
- radical-free: `Integrate\`RischTranscendental` on the native integrand (its C
  hypertangent tower, Bronstein §5.10), certificate from `Risch\`ElementaryIntegralQ`;
- a radical `y^n = b(x)` below the tangent (Shape B): the component method over the
  hypertangent θ — Hermite at the normal places and Rothstein–Trager over `Q(x)(y)`
  (derivation-generic), the *reduced* part at the special places (one Risch DE
  `D b + (s - m λ(α)) b = w` per pole order, over `k(i)` at `t = I` for `Tan`, at `t = ±1`
  for `Tanh`), and the *polynomial* part (coefficients by division above degree 1, the
  `t^1` equation a consistency condition, `t^0` one level down);
- one tangent kernel and nothing else of x (`Sqrt[Tan[x]]`, `Tanh[x]^(1/3)`): the
  substitution `t = Tan[u]`, the algebraic integral in t, back-substituted.

The answer is in `Tan`/`Tanh`/`Log`/`ArcTan` and verified by `PossibleZeroQ[D[F, x] - f]`.

**The rest of the tangent cases (v0.6932).** Before the tower, identities keep it a tower
of monomials (the structure theorem): `Tan[n w]` beside `Tan[w]` is written as a rational
function of `Tan[w]` (`Tan[x] Tan[2 x]`, `Tan[x/2] Tan[x]`, `Tanh[x] Tanh[3 x]`); `Tanh[v]`
whose `E^(2 v)` depends on the exponentials and logarithms of f (`Tanh[x] E^x`,
`Tanh[Log[x]]`) becomes `(E^(2 v) - 1)/(E^(2 v) + 1)`, while an independent one
(`Tanh[x] E^(x^2)`) stays a monomial; sines and cosines of even total degree go through
the tangent (`Sin[x] Cos[x] -> Tan[x]/(1 + Tan[x]^2)`); a complex constant is split off,
`f = A + I B` with `A`, `B` over the real field, elementary iff both are (complex
conjugation is an automorphism commuting with `D`), so a certificate for either part is
one for f. Then:
- Shape A with the tangent θ in the radicand and more of x (`D[x Sqrt[Tan[x]], x]`,
  `D[Sqrt[x + Tan[x]], x]`): the algebraic part natively, `D b + s b = c` over `k(θ)` by
  `Risch\`RischDECertified` with the tangent at the top of its tower (`s` has θ-degree 1
  when θ divides the radicand: its NoCancel3 / `PolyRischDECancelTan` case);
- several tangents in Shape B (`Sqrt[x] Tan[x] Tanh[x]`, a tangent below a `Log`/`Exp`
  top): the component method at every hypertangent level;
- a radical in the tangent's argument on a genus-0 curve (`Tan[Sqrt[x]]^2`,
  `x Tan[Sqrt[1 + x^2]]`): the rational parametrisation, with `Tan[u(t)]` native in t;
- a logarithm or exponential of a tangent (`Log[Tan[x]]`, `E^Tan[x] Sec[x]^2`): the C
  integrator (radical-free) or the kernel substitution in `t = Tan[u]`;
- everything else with a radical (a logarithmic part in Shape A, `Sqrt[Tan[x] + Tanh[x]]`,
  a genus-1 radical in an argument, a radical beside `E^Tan[x]`): the **Moebius
  exponential** — every `Tan[u]` as `i (1 - θ)/(1 + θ)`, θ = `E^(2 i u)` (`Tanh[u]` as
  `(θ - 1)/(θ + 1)`, θ = `E^(2 u)`). With `t = Tan[u]`, θ = `(1 + i t)/(1 - i t)`, so
  `k(i)(t) = k(i)(θ)` as differential fields (Bronstein, *Symbolic Integration I*,
  p. 166; the C integrator already does this for a split tangent top): the special
  places `t = ±i` are θ's 0 and ∞, where the exponential case's Puiseux expansions and
  residues ([B] Def 2.21, Prop 2.17–2.22) decide. Its certificates are ones for f (the
  rewrite is an identity, and elementarity over `k(i)` and `k` agree); its answers are
  written back in the tangents, `E^(2 n i u) -> ((1 + i t)/(1 - i t))^n`, and presented
  real (`(F + σF)/2` and Trager's real form), each verified.
The `TrigToExp` front end remains for what none of these decides.

**Fix (v0.6931).** The polynomial part over a hypertangent read `b_2` from a table that
held only `b_0, b_1` when the polynomial had degree 0, so `Missing[...] =!= 0` made the
`t^1` condition fail: `D[Sqrt[x] Tanh[x]^2/(1 + Tanh[x]^2), x]` (elementary) was
certified non-elementary in v0.6929.

| Input | Result |
|---|---|
| `Integrate[Tanh[1/x]^3/x^2, x, Method -> "Bronstein"]` | `(-2 Log[Cosh[1/x]] + Tanh[1/x]^2)/2` (was in `E^(2/x)`) |
| `Integrate[Tan[x]^3, x, Method -> "Bronstein"]` | `(2 Log[Cos[x]] + Tan[x]^2)/2` |
| `Integrate[Sqrt[Tan[x]], x, Method -> "Bronstein"]` | `ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + ArcTan[1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + Log[1 - Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2]) - Log[1 + Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2])` |
| `Integrate[Tan[x]/(2 Sqrt[x]) + Sqrt[x] Sec[x]^2, x, Method -> "Bronstein"]` | `Sqrt[x] Tan[x]` |
| `Integrate[Sqrt[x] Tan[x]^2, x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (the `t^1` condition) |
| `Integrate[Sqrt[x] Cos[x]^2, x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (the reduced part's Risch DE over `k(i)`) |
| `Integrate[(x Sec[x]^2 + 2 Tan[x])/(2 Sqrt[Tan[x]]), x, Method -> "Bronstein"]` | `x Sqrt[Tan[x]]` (was `x Sqrt[(-I + I (Cos[2 x] - I Sin[2 x]))/(1 + Cos[2 x] - I Sin[2 x])]`) |
| `Integrate[(1 + Sec[x]^2)/(2 Sqrt[x + Tan[x]]), x, Method -> "Bronstein"]` | `Sqrt[x + Tan[x]]` |
| `Integrate[x Sqrt[Tan[x]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (Moebius exponential: residue at a special place) |
| `Integrate[Tan[Sqrt[x]]^2, x, Method -> "Bronstein"]` | `-x + 2 Log[Cos[Sqrt[x]]] + 2 Sqrt[x] Tan[Sqrt[x]]` |
| `Integrate[D[Sqrt[x] Tan[x] Tanh[x], x], x, Method -> "Bronstein"]` | `Sqrt[x] Tan[x] Tanh[x]` (was in `E^(-2 x)` and `E^((-2 - 2 I) x)`) |
| `Integrate[Tan[x] Tan[2 x], x, Method -> "Bronstein"]` | `(-2 x - Log[-1 + Tan[x]] + Log[1 + Tan[x]])/2` |
| `Integrate[E^x Sech[x]^2 + E^x Tanh[x], x, Method -> "Bronstein"]` | `E^x Tanh[x]` |
| `Integrate[Log[Tan[x]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (was undecided) |
| `Integrate[E^Tan[x] Sec[x]^2, x, Method -> "Bronstein"]` | `E^Tan[x]` |
| `Integrate[I + Tan[x], x, Method -> "Bronstein"]` | `I x - Log[Cos[x]]` |

**Splits, tried when the single tower is out of reach.** Both are exact, so a split's
answer is verified and its certificate is one for `f`:
- *Galois components* (v0.6645). Several independent square roots (`Sqrt[x]` beside
  `Sqrt[1 + x]`) are split into the eigencomponents `c_e Prod Sqrt[b_i]^e_i`; f is
  elementary iff every component is (theory note §E8).
- *Support groups* (v0.6647). The terms of `Expand[f]` are grouped by the radicals
  they contain, at any depth (inside a `Log` or an exponential too), and, when a group
  is still undecided, by their `Log`/`Exp` kernels instead. Every group elementary: the
  sum of the answers. Exactly one group certified and the others elementary: f is not
  elementary (linearity; §E9). Two or more non-elementary groups: `Integrate::incomplete`
  (*several non-elementary support groups*). A group the methods cannot decide leaves
  f's own reason unchanged.
- *A free square root* (v0.6648). A square root `Sqrt[b]` that occurs only outside
  every `Log`, exponential and other radical, and is independent of the other radicals,
  splits f into `(f + σf)/2` and `(f - σf)/2` (`σ: Sqrt[b] -> -Sqrt[b]`). f is elementary
  iff both are (§E8 over the field of everything else; §E9). Tried when the support groups
  leave two non-elementary groups or a group undecided.

**A radical at the bottom of the tower (Phase 5; M1 v0.6651, M2 v0.6689, L1 v0.6690, L2
v0.6692).** When the radical `y = b(x)^(1/n)` sits inside a logarithm or an exponential, with
further monomials above it (`Log[x + Sqrt[1 + x^3]]`, `E^(x Sqrt[1 + x^3])`, `Log[1 + x
Sqrt[1 + x^3]]`), the integrand lies in a tower `Q(x)(y)(t_1)...(t_s)`. It is decided there by
transcendental Risch over the curve (theory note E1, E2). The method takes any number of
monomials. Each level's Risch DE, limited integration and logarithmic-derivative problems
reduce to the level below, ending in Trager's algorithm and the Risch DE on the curve. For
example, `Integrate[Log[x] Log[1 + x] E^(x Sqrt[x^3 + 1]), x, Method -> "Bronstein"]` is
certified non-elementary, while `D[Log[x] Log[x + Sqrt[1 + x^3]] Log[1 + x Sqrt[1 + x^3]], x]`
integrates. Still declined, with `Integrate::incomplete`:
- a dependent kernel with a nonzero constant offset (`Log[2 x + 2 y]` beside `Log[x + y]`;
  theory E2off);
- constants other than rationals;
- the radical in the middle of the tower;
- a logarithmic-derivative witness that needs an n-th root at level >= 2.

`E^x/Sqrt[1 + x^2] + (x Log[x] + Sqrt[2 + x^2] Log[x + Sqrt[2 + x^2]])/(x Sqrt[2 + x^2])`
has a radical inside a logarithm and a second radical, so no single tower holds it; the
groups are `E^x/Sqrt[1 + x^2]` (certified) and the rest (`Log[x] Log[x + Sqrt[2 + x^2]]`),
so it is not elementary.

**Pipeline.** The integrand is split into its components `a_i y^i`, each one on its
curve `Y^m = G(θ)` over `k = Q(x)(lower monomials)`. Trager's thesis, Appendix A,
shows that `f` is elementary iff every component is.

1. **Hermite reduction** at the normal places: the system (S) of [B] pp.132–134 in
   the component's one coordinate.
2. **Reduction at the special places** of an exponential θ (θ = 0, ∞): one Risch DE
   in k per leading coefficient ([B] Prop 2.18).
3. **Residues** at the normal places, with the resultant criterion ([B] Prop 2.9).
   Residues at θ = ∞ for a logarithm (Def 2.10), and at θ = 0, ∞ for an
   exponential (Def 2.21).
4. **Residue divisors** over `k(t)` (`t` generating the residues) by Trager's ideal
   arithmetic, on a rational-function coefficient field. Places above the special
   points are moved to finite ones by `θ = a + 1/u`.
5. **Torsion orders by specialization.** x and the lower monomials are set to
   rationals that preserve the curve's shape, and Trager's mod-p order is
   computed there. Principality of `N δ` is then tested generically.
6. **The log part** `Σ (β_j/N_j) Log[u_j]`, projected to the component's weight. For
   a square root this is `(β/(2N)) Log[u/σ(u)]`.
7. **The algebraic part.** This is the Risch DE `D b + s b = c` over `k(θ)`, with
   `s = DG/(mG)`. It is solved by `Risch\`RischDECertified`, and for a logarithmic θ
   by the top-down polynomial solve of [B] Prop 2.15.

Every certificate is a theorem of [B]/[T] applied to a decided sub-step: a Risch DE
"NoSolution" from the certified solver, `Risch\`ElementaryIntegralQ` False, an
infinite-order divisor at a good specialization. Every antiderivative is checked
by `PossibleZeroQ[D[F, x] - f]` before it is returned.

**Implementation incomplete (v0.6545).** Every stop that is neither an answer nor
a certificate is one of three kinds, and only the first two are reported:

| Kind | Meaning | Result | Message |
|---|---|---|---|
| Incomplete | outside one simple radical extension, and not decided by the general engine below either (several transcendental constants, a `Root` object) | `{"implementation incomplete", reason}` | `Integrate::incomplete` |
| Unimplemented | inside it, on a branch of the algorithm not written yet (trigonometric kernels, algebraic or complex constants, a radical in the middle of the tower, ...) | `{"implementation incomplete", reason}` | `Integrate::incomplete` |
| Decline | a non-elementary function in the input (`Erf`, `Abs`, ...), an approximate number, a resource bound | `{"failed", reason}` | none |

`Integrate::incomplete` reads *The integrand f was not decided in x: implementation
incomplete (reason).* It is issued by `Method -> "Bronstein"` and `Method ->
"Trager"`, and by the Automatic cascade when every stage declined and the integrand
is algebraic over an elementary tower but outside the decided class
(`Bronstein\`BronsteinScope[f, x]` classifies it without integrating). It is held
like `Integrate::nonelem`: never printed when a later stage answers or proves
non-elementarity, never inside a definite integral, silenced by `Quiet` and caught
by `Check`. Several radicals that generate a cyclic Kummer group are one simple
radical in disguise (`Sqrt[x]` with `(x + 1)^(1/3)` is `y^6 = x^3 (x + 1)^2`), so
they are in scope, not Incomplete. The completion campaign drives the
Unimplemented sites to zero; `make check-bronstein-completeness` lists them, with
the uncertain steps of the C Risch DE, against a ratchet that only moves down.

**Proof witnesses (v0.7758).** A certificate site that can state the hypotheses
of the theorem it applies attaches a *witness*: the objects the theorem is
applied to, and the list of facts it takes as given ("tower of monomials",
"Hermite reduction", "generic parameters"). Before a certificate leaves the
Trager or Bronstein package it is replayed by an independent checker
(`src/internal/trager/Witness.m`), which shares no code with the deciders beyond
the kernel's arithmetic: its own tower derivation, its own normal/special split,
its own resultant and constancy test. A rejected witness is reported as an
internal error (`{"failed", "internal: certificate witness rejected ..."}`), an
unfinished check as `Integrate::incomplete`; neither is ever "not elementary".
`Trager\`$LastCertificate` records the last certificate with its witness and the
check; `Bronstein\`CheckCertificate[w]` (or `[]` for the last one) replays a
witness. Kinds so far: the resultant criterion on a radical component ([B] Prop
2.6, 2.9) and relays of inner certificates (a Kummer piece, the algebraic base,
a good specialisation), which replay the inner witness. The sites still without
a witness are listed by `make check-certificate-witnesses`, a ratchet that only
moves down.

| Input | Result |
|---|---|
| `Integrate[Sqrt[Log[x] + Sqrt[Log[x]]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (general engine) |
| `Integrate[Sqrt[Log[x] + Sqrt[E + Pi + Log[x]]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::incomplete` (whether `E` and `Pi` are independent is not known) |
| `Integrate[Sqrt[x] + Sqrt[x + 1], x, Method -> "Bronstein"]` | `(2 x^(3/2) + 2 Sqrt[1 + x] + 2 x Sqrt[1 + x])/3` (Galois components, v0.6645) |
| `Integrate[E^Sqrt[1 + x^3] + Log[x + Sqrt[2 + x^2]]/x, x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (general engine, on the sum as a whole) |
| `Integrate[Sin[x] Sqrt[Log[x]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (certified through the trigonometric front end) |
| `Integrate[Erf[x] Sqrt[Log[x]], x, Method -> "Bronstein"]` | unevaluated, no message |

**Algebraic functions at any level of the tower (the full algorithm).** When the
single-radical routes report an integrand incomplete, the general engine decides it
(`src/internal/bronstein/General*.m`; theory: Part G of
`docs/notes/bronstein_extensions.tex`). It implements Theorems 1 and 2 of Bronstein's
1990 paper for any algebraic function, on top of a tower, below it, or inside a
logarithm or an exponential:

- nested radicals and several independent radicals: `Sqrt[Log[x] + Sqrt[Log[x]]]`;
- radicals inside a kernel: `Log[1 + Sqrt[Log[x]]]`, `E^Sqrt[x + Sqrt[x]]`;
- general powers: `x^Sqrt[2]`, `x^x`, `Log[1 + x]^Sqrt[x]`;
- circular and hyperbolic functions and their inverses, through exponentials;
- constants in Q, radicals of rationals, `I`, and symbolic parameters;
- transcendental constants: `2^x Sqrt[1 + 2^x]`, `x^Pi`, `Sqrt[Pi + Log[x]]`.

An answer is verified on the surface; `Integrate::nonelem` is a proof. With one constant
that is provably transcendental (`Pi`, `E`, `Log[2]`, `E^Sqrt[2]`) both verdicts are
possible. With several (`E` and `Pi`, `Log[2]` and `Log[3]`), or one of another kind
(`Cosh[1]`), an unknown relation could make a certificate false, so only answers are
returned. A certificate that depends on the sign of a parameter (`Sqrt[a^2]`) is
withdrawn. There is no verdict when the order of a divisor class over an algebraic
coefficient field is needed.

| Input (`Method -> "Bronstein"`) | Result |
|---|---|
| `Log[1 + Sqrt[Log[x]]]/x` | `Sqrt[Log[x]] - Log[x]/2 - Log[1 + Sqrt[Log[x]]] + Log[x] Log[1 + Sqrt[Log[x]]]` |
| `E^x/(4 Sqrt[1 + E^x] Sqrt[1 + Sqrt[1 + E^x]])` | `Sqrt[1 + Sqrt[1 + E^x]]` |
| `E^Sqrt[x + Sqrt[x]]` | unevaluated, `Integrate::nonelem` |
| `x Log[1 + Sqrt[Tan[x]]]` | unevaluated, `Integrate::nonelem` |

In the Automatic cascade the engine is a stage of its own (`"BronsteinGeneral"`), after
the substitution stages and before ParallelMixedTower, for the outermost integral only,
under `$BronsteinCascadeBudget`; ParallelMixedTower may then offer a smaller answer.
``Bronstein`$GeneralCurves`` (`Automatic`) set to `True` sends every integrand of the
method to this engine, and `False` switches it off.

**Symbolic parameters (Phase 4.4 step 5, v0.6578).** `Method -> "Bronstein"` takes
symbolic parameters with the same semantics as Trager (see `### Integrate\`Trager`):
a symbol other than `x` that is not a `System\`` constant is a transcendental
constant with derivative 0. The constant field is C = Q(a, b, ...), and every
verdict is exact over C:
- an antiderivative holds for every parameter value outside a proper
  Zariski-closed set;
- "not elementary" holds for every value outside a countable set.

The parts that change:
- every coefficient field is `Q(params)(x, lower monomials)`;
- the certified Risch DE takes the parameters as constants
  (`Risch\`RischDECertified[f, g, x, {kernels}, {params}]`);
- the linear systems for the constants of the algebraic part and of limited
  integration are solved over Q(a), with an exact zero test;
- a constant κ in Q(a) at a special place builds its places over Q(a)(κ^(1/m));
- residues of degree ≥ 2 over Q(a) are taken one Galois orbit at a time and
  presented as `RootSum`s;
- torsion at the normal and the special places is decided by specialising the
  parameters too, at a good point, then specialising x and the lower monomials
  (E4.4 composed with E3).

The checks with a numeric sample (the κ branch differences and the sign patterns)
give no certificate when a parameter is present. They decline instead.

| Input | Result |
|---|---|
| `Integrate[Sqrt[a + Log[x]]/x, x, Method -> "Bronstein"]` | `2/3 (a + Log[x])^(3/2)` |
| `Integrate[E^x/Sqrt[E^(2 x) + a], x, Method -> "Bronstein"]` | `-Log[-E^x + Sqrt[a + E^(2 x)]]` |
| `Integrate[1/Sqrt[E^(3 x) + a], x, Method -> "Bronstein"]` | an antiderivative (genus 1, special place at E^x = 0) |
| `Integrate[Sqrt[a + Log[x]], x, Method -> "Bronstein"]` | `Integrate::nonelem` |
| `Integrate[(x + a)/(x Sqrt[x + Log[x]]), x, Method -> "Bronstein"]` | `Integrate::nonelem` (elementary at a = 1 only: the exceptional set) |
| `Integrate[1/Sqrt[1 + a E^x + E^(3 x)], x, Method -> "Bronstein"]` | `Integrate::nonelem` (special-place divisor of infinite order) |

Not yet supported:
- parameters together with Q(i) or radical constants
  (`Bronstein:parameters-with-constants`);
- a radical of a parameter (`Sqrt[Sqrt[a] + Log[x]]`);
- a log term over an extension of Q(a) of degree ≥ 3 that is not binomial, outside
  the per-orbit construction (`Pipeline:parameter-field-value`).

In the Automatic cascade, parametric integrands reach the Trager stage by default
and the Bronstein stage only on request (`Integrate\`$CascadeParameters`, see
"Trager and Bronstein in the Automatic cascade" below).

**Front-end rewrites (v0.6547).** Each is a pointwise identity, so the answer is
verified against the user's own integrand. The proofs are in
`docs/notes/bronstein_extensions.tex`, E6a–E6c.

- **One radical in disguise.** Several radicals with a cyclic Kummer group are
  written as one radical `B^(1/N)`, for example `Sqrt[x]` and `(x + 1)^(1/3)` as
  `(x^3 (x + 1)^2)^(1/6)`. The rewrite uses only `rho_i^d_i = b_i`. The answer is
  mapped back to the user's radicals (`B^(1/N) -> Sqrt[x] (x + 1)^(1/3)`), so it
  holds on every branch.
  - Since v0.6549, radicals that agree with one radical only up to a locally
    constant sign (`Sqrt[x^2 (x + 1)]`, `Sqrt[x + 1]`) are integrated one sign
    region at a time. The answer carries the indicators `(1 +- eps)/2`.
  - Radicals that agree only over a larger constant field (`Sqrt[2 x]`,
    `Sqrt[x]`) are one radical over Q(Sqrt[2]) since v0.6564.
  - Since v0.6567, square roots that occur only as a product (`Sqrt[x - 1]
    Sqrt[x + 1]`, which `TrigToExp` writes for `ArcCosh[x]`) are merged as
    `eps Sqrt[x^2 - 1]`. A square root of a negative multiple of another
    radicand is written as `Sqrt[-x] = eps I Sqrt[x]`. Both go through the sign
    split, and the answer is presented over the user's radicals when that form
    verifies: `Int ArcCosh[x]/Sqrt[x^2 - 1] = Sqrt[x - 1] Sqrt[x + 1]
    Log[x + Sqrt[x - 1] Sqrt[x + 1]]^2/(2 Sqrt[x^2 - 1])`.
  - A sign taken only on a branch cut never certifies:
    `Sqrt[x + 1] Sqrt[1/(x + 1)]` is 1 on every open set.
- **Exponents with a log part.** `E^(x + Log[x]/2)` is `Sqrt[x] E^x` and
  `E^(Log[a]/3)` is `a^(1/3)`. Before, they were a new monomial or a decline.
- **Reducible logarithms.** `Log[x^2]` beside `Log[x]` is `2 Log[x] + kappa`,
  with `kappa = Log[x^2] - 2 Log[x]` locally constant. The integrand is expanded
  in `kappa`, and the answer carries it explicitly.
  - Example: `Int Log[x^2] Sqrt[Log[x]]/x = 4/5 Log[x]^(5/2) + 2/3 Log[x]^(3/2) (Log[x^2] - 2 Log[x])`.
  - A non-elementary coefficient is a certificate, because on each region
    `kappa` is 0 or a transcendental constant (Hermite–Lindemann).
  - Since v0.6567, several reducible logarithms are decided when every
    `kappa` is a rational multiple of `2 Pi I`, as for `Log[x^2] - 2 Log[x]`
    and `Log[x^3] - 3 Log[x]`. On a region the integrand is a polynomial in the
    one transcendental number `2 Pi I` (Lindemann). Other cases, such as
    `Log[2] + 2 Pi I m`, would need Schanuel's conjecture and stay undecided.
    So does a reducible logarithm in a denominator.

| Input | Result |
|---|---|
| `Integrate[Sqrt[x] (x + 1)^(1/3), x, Method -> "Bronstein"]` | `Integrate::nonelem` (Chebyshev's case, certified) |
| `Integrate[(Sqrt[x] + (x + 1)^(1/3))/(x (x + 1)), x, Method -> "Bronstein"]` | an antiderivative in `Sqrt[x]`, `(x + 1)^(1/3)` |
| `Integrate[E^(x + Log[x]/2)/x, x, Method -> "Bronstein"]` | `Integrate::nonelem` (`E^x/Sqrt[x]`) |
| `Integrate[(Log[x^2] - 2 Log[x]) Sqrt[Log[x]], x, Method -> "Bronstein"]` | `Integrate::nonelem` |
| `Integrate[(Log[x^2] - 2 Log[x]) (Log[x^3] - 3 Log[x]) Sqrt[Log[x]], x, Method -> "Bronstein"]` | `Integrate::nonelem` (v0.6567) |
| `Integrate[ArcCosh[x]/Sqrt[x^2 - 1], x, Method -> "Bronstein"]` | an antiderivative with the sign `Sqrt[x - 1] Sqrt[x + 1]/Sqrt[x^2 - 1]` (v0.6567) |

**Trigonometric integrands (v0.6554).** Trigonometric and hyperbolic functions
and their inverses are rewritten by `TrigToExp` and integrated over Q(i); the
answer is verified, and shown in trigonometric form when that form verifies too.
For example, `Integrate[Sqrt[Tan[x]], x, Method -> "Bronstein"]` is an
antiderivative, and `Integrate[Sqrt[Sin[x]], x, Method -> "Bronstein"]` prints
`Integrate::nonelem`.

**The real ArcTan form of a transcendental part (v0.6588).** `TrigToExp[ArcTan[w]]`
is `I/2 (Log[1 - I w] - Log[1 + I w])`: two logarithms over Q(i), a tower the
transcendental Risch integrator may not decide. A radical-free part (after any
rational parametrisation of the radical) is first integrated on its real form:
`Log[1 ± I w] -> Log[1 + w^2]/2 ± I ArcTan[w]` for every such logarithm with `w`
free of complex constants. That identity holds for `|Im w| < 1`, an open set
containing the real line, so an answer or a certificate of the real form is one
of the integrand. The real form goes to `Integrate`RischTranscendental`, then to
ParallelMixedTower (its package entry, for at most 20 s: a `Method -> "Bronstein"`
call holds the heavy-method region, in which the `Integrate`ParallelMixedTower`
builtin declines). An answer is written back in the logarithms and verified
against the integrand; anything else falls through to the old route.
`Integrate[x^2 ArcTan[Sqrt[x]]^3, x, Method -> "Bronstein"]` goes from
`Integrate::incomplete` after 19 s to `Integrate::nonelem` in 0.3 s (x = u^2, then
`2 u^5 ArcTan[u]^3`, Prop. 9.2(b) of ParallelMixedTower).

**Complex constants (v0.6551).** Gaussian-rational constants are in scope: the
constant field is Q(i). For example, `Integrate[Sqrt[x + I]/x, x, Method ->
"Bronstein"]` and `Integrate[1/Sqrt[E^(2 I x) + 1], x, Method -> "Bronstein"]`
are antiderivatives. Torsion questions over Q(i) on curves of positive genus
are not decided yet: they report `Integrate::incomplete`. Trigonometric
functions (through `TrigToExp`) and other number fields are next.

**Special places on curves of positive genus (v0.6548).** A log part with residues
at `theta = infinity` (a logarithm) or `theta = 0, infinity` (an exponential), on a
curve of genus at least 1, is decided:
- the order of the residue divisor is found by specialisation and reduction
  modulo two primes, with the special places included;
- `N delta` is then tested for principality.

For example, `Integrate[1/(x (1 + Log[x]^3)^(1/3)), x, Method -> "Bronstein"]` is
an antiderivative. The theory is E3 in `docs/notes/bronstein_extensions.tex`.
| `Integrate[Sqrt[x + Sqrt[x]]/x^2, x]` | closed by an earlier stage, no message |

**Shape B: the radical below the tower (v0.6527).** In Shape B the radicand
`b(x)` is rational in x, so `y = b^(1/n)` sits under the Log/Exp monomials. This is
the transcendental Risch algorithm over the algebraic base `k0 = Q(x)(y)`.

- **Kernel arguments free of y (the component method, `BaseAlgebraic.m`).** Each
  component `a_i y^i` lies in a space `k(θ)·Y` that D preserves, because
  `D(βY) = (β' + sβ)Y` with `s = G'/(mG)`. Per component, with θ the top
  monomial:
  - Hermite reduction at the normal places;
  - Rothstein–Trager over the field k0. The residue criterion of [B] Prop 2.9
    gives the certificate, and the logands are gcds in `k0[θ]` (`K0.m`);
  - for the polynomial part, one Risch DE `β' + (s + jη')β = e_j` over k per
    coefficient, solved by the certified C solver. The weight rules out
    constants, so there is no limited integration;
  - the `θ^0` coefficient: the same method one level down, ending in Trager's
    `TragerIntegrateCurve`.
- **A kernel argument containing the radical, on a genus-0 curve.** A Möbius
  radicand, or the square root of a quadratic with a rational point (Euler's
  substitution through it), is parametrised rationally, `Q(x)(y) = Q(u)`. The
  transcendental algorithm in u then decides. The answer is written back in
  `Q(x)(y)` canonically (`brCurveCanon`).
- **A kernel argument containing the radical, genus ≥ 1** (the curve-monomial
  case, `BaseCurve.m`, v0.6528). The integrand is `Q(x)(Y)(θ)` with one
  `θ = Log[h]` or `E^h`, where `h ∈ Q(x)(Y)` involves Y. This is the
  transcendental algorithm over the field k0, with every coefficient operation done
  modulo `Y^m − G`:
  - Hermite reduction over `k0[θ]`;
  - Rothstein–Trager with `R(z) = Res_θ(a − z Dd, d)` reduced into k0;
  - for an exponential θ, the Risch DE on the curve, `b' + j h' b = e_j`
    (`RDEAlgebraic.m`: [B] Part 3 bounds, then undetermined coefficients; a
    certified "no solution" is a proof);
  - for a logarithmic θ, limited integration over k0 through Trager.

  Bronstein's ISSAC'91 example closes:
  `∫ [((5x⁴+2x−2)/x²)(1 + 1/√(x³+1)) + x/√(x³+1)] E^(x√(x³+1)) dx =
  (2 + 2√(x³+1)) E^(x√(x³+1))/x`. `E^Sqrt[1+x^3]` and `Log[x + Sqrt[1+x^3]]`
  are certified non-elementary. Such a kernel over or under another monomial
  declines.

| Input | Output |
|---|---|
| `Integrate[D[Log[x] Sqrt[1 + x^3], x], x, Method -> "Bronstein"]` | `Sqrt[1 + x^3] Log[x]` |
| `Integrate[D[Log[Log[x] + Sqrt[1 + x^3]], x], x, Method -> "Bronstein"]` | logs over `k0` |
| `Integrate[E^x/Sqrt[1 + x^2], x, Method -> "Bronstein"]` | `Integrate::nonelem` (no solution of the coefficient Risch DE) |
| `Integrate[Log[x] Sqrt[1 + x^3], x, Method -> "Bronstein"]` | `Integrate::nonelem` |
| `Integrate[Log[x] Log[x + Sqrt[x^2 + 2]], x, Method -> "Bronstein"]` | closed after Euler's substitution |

**Declined by this route** (the general engine takes them, see above):
- nested radicals;
- two radicands;
- a monomial above θ that depends on it;
- trigonometric kernels;
- a kernel containing the radical over or under another monomial;
- residues at special places on a curve of positive genus;
- algebraic constants at special places beyond `κ^(1/m) u` (u ∈ k), except over `Q(x)`.

| Input | Output |
|---|---|
| `Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), x, Method -> "Bronstein"]` ([B] p.134) | `-2/Sqrt[x + Log[x]]` |
| `Integrate[(3 (x + E^x)^(1/3) + (2 x^2 + 3 x) E^x + 5 x^2)/(x (x + E^x)^(1/3)), x, Method -> "Bronstein"]` ([B] p.158) | `3 x (E^x + x)^(2/3) + 3 Log[x]` |
| `Integrate[1/(x Sqrt[Log[x]^2 + 1]), x, Method -> "Bronstein"]` | `-Log[Log[x] - Sqrt[1 + Log[x]^2]]` |
| `Integrate[E^x/Sqrt[E^(2 x) + 1], x, Method -> "Bronstein"]` | `-Log[-E^x + Sqrt[1 + E^(2 x)]]` |
| `Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x, Method -> "Bronstein"]` ([B] p.139) | `Integrate::nonelem` (resultant criterion) |
| `Integrate[Sqrt[Log[x]], x, Method -> "Bronstein"]` | `Integrate::nonelem` (no algebraic part) |
| `Integrate[5/(x (Log[x] - 3) Sqrt[Log[x]^3 - 2]), x, Method -> "Bronstein"]` | `Integrate::nonelem` (residue divisor of infinite order) |

**Tracing the algorithm: `Bronstein`$VerboseLevel` (unreleased: Bronstein/Risch verbose).**
Setting `Bronstein`$VerboseLevel` prints the run of Bronstein's algorithm stage by stage, as
`Method -> "Bronstein"`, `Integrate`Bronstein` or the Automatic cascade's Bronstein stage runs
it. Its levels, format and cost are those of `Trager`$VerboseLevel` (under `Integrate`Trager`):

- `False` or `0` (the default): nothing is printed and nothing is computed (the trace sites
  hold their arguments). Any value other than `True` or a positive integer is off.
- `True` or `1`: one header per stage with its key results and the CPU seconds since the
  previous line, indented by depth: the front end (the native tangent route, the
  trigonometric rewrite, the splits along radicals, reducible logarithms or signs, the kernel
  substitution), the tower (each monomial with its kind, its kernel and the derivation, the
  radical `y^n = b`, the shape and theta), the integration by shape, the canonical form over
  `k(theta)`, coordinate 0 by the Risch algorithm, each component's curve `Y^m = G` and its
  integral basis `{d, s, delta}`, Hermite reduction at the normal places, the reduction at the
  special places, the residue polynomial `R(z)` with the resultant criterion, the residues at
  the special places, the residue field and Q-basis, each residue divisor with its torsion
  order and principality, the log part, the algebraic part `D b + s b = r`, the parametric and
  limited-integration problems, the exact identity of each component, the verification, the
  presentation and the answer with the total CPU time. A value longer than 240 characters is
  cut to its first 200 and its leaf count.
- `2`: also the intermediate objects, every value in full: the front-end routes that do not
  apply, the generators of the principal divisors, Trager's level-2 objects (every good prime
  and order search), the Risch algorithm's level-2 lines.
- A failure prints its class, its reason (a `NonElementary` certificate) and the stage after
  which it was thrown.

**Nesting.** Bronstein builds on Trager's machinery and on the transcendental Risch algorithm.
It is built on the trace shared by the integration methods
(`src/internal/algebraic/MethodVerbose.m`, under the name `Bronstein`), and follows its nesting
rule: while a traced method runs, every method it calls inherits its level
(``MethodVerbose`$TraceActive``) and prints once, indented beneath it, under its own name. So the
torsion search, a nested `TragerIntegrate`, the presentation passes, coordinate 0, every `Integrate`RischTranscendental`
and every Risch differential equation (`Risch`RischDECertified`: its degree bound, the SPDE case,
the cancellation or non-cancellation case, the result) print beneath Bronstein's stages without
the other flags being set; no flag is raised. Every line is printed once, under the package
whose code ran: `Bronstein:`, `Trager:`, `Risch:` (the C trace reads the inherited level and the
enclosing depth, below). Setting `Trager`$VerboseLevel` as well adds nothing. The trace is `Print` output (an opt-in
diagnostic, not a message: `Quiet` does not silence it), and the answer is the same at every
level. The helpers are `brVerbose`, `brVerboseNest`, `brVerboseValue`, `brVerboseRoute`,
`brVerboseTrager`, `brVerboseCheck` and `brVerboseTower` in `src/internal/bronstein/Common.m`,
one-line call sites at the stage boundaries of `Pipeline.m`, `LogPart.m`, `Residues.m` and
`AlgebraicPart.m`. Shape B (the radical below the tower) prints its tower, the shape and its
answer, with its Risch DEs beneath; its component method has no trace sites of its own yet.

The level-1 trace of `Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), x, Method ->
"Bronstein"]` ([B] p.134; `brT1` is the run's monomial `Log[x]`, `Y` the curve generator):

```
  Bronstein: BronsteinIntegrate   [0.000 s]
      integrand = (1 + x)/(Sqrt[x + Log[x]]*(x^2 + x*Log[x]))
      x = x
  Bronstein: tower (Tower.m, [B] Sec 1): k = Q(x)(t_1..t_r), theta, y^n = b   [0.006 s]
      brT1 = Log[x]   (Log)
      derivation = {x -> 1, brT1 -> x^(-1)}
      radical {b, n} = {brT1 + x, 2}
      shape = A
      theta = brT1
  Bronstein: integration by shape A   [0.001 s]
      radical over theta: per-component pipeline
  Bronstein: canonical form over k(theta) (Curve.m): f = Sum_i a_i yh^i, yh^n = g   [0.001 s]
      n = 2
      g = brT1 + x
      yh = Sqrt[brT1 + x]
      a_i = {0, (1 + x)/(brT1^2*x + 2*brT1*x^2 + x^3)}
  Bronstein: coordinate 0: Int a_0 by the transcendental Risch algorithm   [0.000 s]
      value = 0
      leaves = 1
  Bronstein: component 1 (yh^1): curve Y^m = G over k(theta)   [0.001 s]
      m = 2
      G = brT1 + x
      s (Y = yh^i/s) = 1
      exact = True
  Bronstein: curve record and integral basis (brCurve; Trager's curveBasis Y^i/d_i over k[theta])   [0.001 s]
      D Y = s Y, s = (1 + x)/(2*brT1*x + 2*x^2)
      content, primitive part of G = {1, brT1 + x}
      basis {d, s, delta} = {{1, 1}, {0, (2*brT1 + 2*x)^(-1)}, {0, 1}}
    Bronstein: Hermite reduction at the normal places (Hermite.m, [B] Sec 2.2): c = D b + s b + r   [0.005 s]
        b = -2/(brT1 + x)
        r = 0
    Bronstein: reduction at the special places (Special.m, [B] Sec 2.4)   [0.000 s]
        theta not an exponential: nothing to reduce
        r = 0
    Bronstein: log part (LogPart.m, [B] Sec 2.3, 2.5)   [0.000 s]
        terms {c, u, Norm u} = {}
        orbits = 0
        remainder (to the algebraic part) = 0
    Bronstein: algebraic part (AlgebraicPart.m, [B] Prop 2.15/2.18): D b + s b = r   [0.000 s]
        s = (1 + x)/(2*brT1*x + 2*x^2)
        r = 0
        result = {"Solution", 0}
    Bronstein: component 1 returns   [0.000 s]
        value = <|"Algebraic" -> -2/(brT1 + x), "RawLogs" -> {}, "Field" -> None, "OrbitD" -> None, "OrbitLogs" -> {}, "Logs" -> {}, "Y" -> brYc5|>
  Bronstein: verification of component 1 (exact: D(b Y + Sum c Log u) - c Y = 0 mod Y^m - G)   [0.000 s]
      identity = True
  Bronstein: antiderivative (shape A)   [0.001 s]
      F = -2/Sqrt[x + Log[x]]
      exact per-component identity (shape A) = True
    Trager: presentation: tragerParamPresent   [0.000 s]
        unchanged (no smaller form that verifies, or nothing to do)
    Trager: presentation: realForm (presentReal)   [0.000 s]
        unchanged (no smaller form that verifies, or nothing to do)
    Trager: presentation: tragerParamPresent   [0.000 s]
        unchanged (no smaller form that verifies, or nothing to do)
    Trager: presentation: collectLogArgs   [0.000 s]
        unchanged (no smaller form that verifies, or nothing to do)
    Trager: presentLogs: the identities of LogToArcTan.m   [0.002 s]
        unchanged (no smaller form that verifies)
    Trager: presentation: presentLogs   [0.000 s]
        unchanged (no smaller form that verifies, or nothing to do)
    Trager: presentable returns   [0.000 s]
        value = -2/Sqrt[x + Log[x]]
  Bronstein: presentation (Trager's presentable: real form, kept only when verified)   [0.000 s]
      unchanged
  Bronstein: BronsteinIntegrate returns   [0.000 s]
      value = -2/Sqrt[x + Log[x]]
      total CPU seconds = 0.022
```

A certificate, `Integrate`Bronstein[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x]` ([B] p.139),
ends with:

```
  ...
        b = 0
        r = (1 + brT2)^(-1)
    Bronstein: reduction at the special places (Special.m, [B] Sec 2.4)   [0.000 s]
        theta not an exponential: nothing to reduce
        r = (1 + brT2)^(-1)
    Bronstein: residue polynomial R(z) at the normal places (Residues.m, [B] Prop 2.6) and the resultant criterion (Prop 2.9)   [0.002 s]
        R(z) = 1 + 3*brT1 + 3*brT1^2 + brT1^3 + brT1^3*brZ15^3
        criterion = NonConstant: a coefficient of the monic R is not constant (certificate)
    Bronstein: NonElementary thrown   [0.000 s]
        reason = resultant criterion ([B] Prop 2.9): R(z) has non-constant coefficients
        after stage = residue polynomial R(z) at the normal places (Residues.m, [B] Prop 2.6) and the resultant criterion (Prop 2.9)
  Bronstein: BronsteinIntegrate returns   [0.000 s]
      value = {"not elementary", "resultant criterion ([B] Prop 2.9): R(z) has non-constant coefficients"}
      total CPU seconds = 0.013
```

### Trager and Bronstein in the Automatic cascade

**Root objects and Surd at the Trager gate (v0.7311).** The cascade's Trager gate
(`Integrate\`CascadeGateQ["Trager", f, x]`) admits `Root[p(#, x) &, k]` with p a
polynomial over Q in the slot and x, and `Surd[u, n]` with u rational over Q in x and
n >= 2. These are algebraic functions of x that the Trager stage integrates: a Root
object on the curve p(x, y) = 0, a Surd by the principal radical mapped back. Before,
every such integrand declined under Automatic (`Integrate::incomplete`, or for a Surd
no message at all) while `Method -> "Trager"` answered it:
`Integrate[Root[#^5 - # - x &, 1], x]` is `(5 x r + 2 r^2)/6` and
`Integrate[D[CubeRoot[x^2 - 1] x, x], x]` is `x Surd[x^2 - 1, 3]`. The admission is the
Trager gate's only: Bertrand and GeneralisedGunther still require radicals.

**Bertrand first (stage "08a", v0.6983).** On an integrand whose radicals are all
square roots of one radicand (`Integrate\`CascadeGateQ["Bertrand", f, x]`: the Trager
gate plus that condition; no parameters), Bertrand's method runs just before Trager,
under `$BertrandCascadeBudget` (default 10 s), as `Integrate\`BertrandCascade[f, x]`.
That call declines at once a curve that needs a model over a number field (an
even-degree radicand with no rational root). On benchmark 269 such curves were slower
than Trager on 55% of cases (median 0.8x) and accounted for 13 of Bertrand's 15
failures, while odd-degree and rational-root models were 3.1x and 2.4x faster.
`Method -> "Bertrand"` still takes them. An answer or a certificate ends the
elementary search there. A decline (genus 0, out of scope) or an expired budget
leaves the integrand to Trager, as before.

**GeneralisedGunther next (stage "08a+", unreleased).** Between Bertrand and Trager,
on an integrand whose radicals of x all have ONE radicand — `f r^(-m/n)`, `r` a
polynomial or rational function of x (`Integrate\`CascadeGateQ["GeneralisedGunther",
f, x]`: the Trager gate plus that condition; symbolic parameters only when
`Integrate\`$CascadeParameters` names `"GeneralisedGunther"`) — Günther's method runs
under `$GuntherCascadeBudget` (default 2 CPU s; a found answer is then presented for up
to 2 s). The gate is structural, so the package is not even loaded for any other
integrand. Why here: on benchmark 265 the method answers, in about 0.1 s each, 78
cases Trager does not (77 of them Trager time-outs at 30 s), and its declines cost a
median 0.03 s, so the stage is cheap where it fails and saves Trager's budget where it
succeeds. A verified answer with no `RootSum` ends the search. **A real answer beats a
`RootSum`, whatever their sizes**, so an answer that keeps a `RootSum` is only held:
Trager runs as before, and its answer is taken when it has fewer `RootSum`s; when
Trager's budget runs out, the held answer waits until the later stages and the resumed
Trager have run and is weighed against whatever closed the integrand then. The held
answer is returned (after the rest of its presentation, up to 6 s) only when nothing
with fewer `RootSum`s came after it, so no answer is lost. The method never asserts
non-elementarity, so a decline or an expired budget leaves the integrand to Trager
exactly as before (and a Trager certificate is still the cascade's only proof on this
class). The stage is skipped inside another heavy method's region, as the Trager
symbol is.

Both decision procedures run in the Automatic cascade of `Integrate[f, x]`, as
profile stages "08b Trager" and "08c Bronstein" (since v0.6521). They come after
the cheap specialised stages (`BronsteinRational`, the linear, quadratic and
linear-ratio radical stages, `ChebychevAlgebraic`, Fresnel, GammaPower) and before
the general search stages (the early Risch probe, `Linearity`, `Weierstrass`,
`DerivativeDivides`, `RischTranscendental`), which on these shapes only grind.
(Profile stage "15b" is `SpecialByParts`, "15c" `ExpRewrite`.)

**Gates.** Each stage runs only when a cheap structural gate passes.
`Integrate\`CascadeGateQ["Trager" | "Bronstein" | "BronsteinGeneral", f, x]` exposes the gates
(BronsteinGeneral: a radical of x and a transcendental kernel, anywhere):
- Trager: an x-dependent radical, and nothing but rational operations and rational
  powers, with no algebraic constant;
- Bronstein: only rational operations, rational powers, `Log` and `Exp`, no
  algebraic constant. Then either a radical whose radicand contains a `Log`/`Exp`
  kernel of x (Shape A), or, since v0.6529, a radical of x together with any
  `Log`/`Exp` kernel of x, in either nesting (Shape B: `Log[x] Sqrt[1 + x^3]`,
  `E^(x Sqrt[x^3 + 1])/x`).

**Nested radicals (stage "16a", v0.6945).** A radical inside another radical's base
fails the Trager gate above, so the cheap stages (`DerivativeDivides`,
`ChebychevAlgebraic`) keep closing the simple chains (`Sqrt[x + Sqrt[x]]`) in their own
forms. What they leave open reaches a second Trager stage, just before
ParallelMixedTower, through the unnesting pre-pass (`src/internal/algebraic/Unnest.m`).
Its gate is the Trager gate with the nesting allowed and radicals of rational numbers
(`Sqrt[2]`, `2^(1/3)`) admitted as constants. When Trager answers, ParallelMixedTower
gets 3 CPU seconds, and the smaller verified antiderivative (`LeafCount`) is returned.
When Trager declines, ParallelMixedTower runs as before. When its budget expires, the
decision is deferred as at "08b" (see **Budgets** below): ParallelMixedTower gets 10 CPU
seconds, Trager is resumed with no budget (with the general-curve engine on, as at this
stage), and ParallelMixedTower runs in full only if the resumed run declines too. A Trager
certificate is a proof for the integrand and ends the elementary stages, as at "08b".

**Algebraic constants (stage "18b").** An integrand of Trager's class with an algebraic
constant -- a radical of a rational number (`Sqrt[3]`, `2^(1/3)`) or a Gaussian rational
(`I`) -- and no nested radical fails every gate above (Trager's, Bertrand's and
GeneralisedGunther's engines in the cascade work over Q). Trager takes it through its
constant-field pre-pass (number fields and Q(i)) at a stage of its own, after every other
stage that answers -- GeneralisedGoursat, the resumed decision procedures, the deferred
ParallelMixedTower and ParallelMixedSpecial -- and before only the Meijer-G and table
look-ups. So it answers only what everything else left open:
`Integrate[Together[D[Log[1 - 2 Sqrt[x^3 - 2x^2]] + Sqrt[3]/2 Log[3 + x - 2 Sqrt[x^3 -
2x^2]], x]], x]` was returned unevaluated with no message. Under `$TragerCascadeBudget`; an
expiry is a decline (no unbudgeted resumption), and a certificate is announced as at
"08b". Placed at "16a" it took 78 of the first 82 constant-bearing integrands of benchmark
265 from GeneralisedGoursat (about twice the time, up to 26 times the size); just before
ParallelMixedSpecial, 3 of 20 two-log integrands over Q(`Sqrt[2]`, `Sqrt[3]`, `Sqrt[5]`, `I`),
in a form 8-17 times the size (Trager writes the combined constant field).

*Order of ParallelMixedTower and Trager (cascade order PMT).* ParallelMixedTower
already runs after both Trager stages on every integrand they admit; the only question
is what happens when Trager's budget runs out. The deferral above was measured on the
276 nested-radical algebraic integrands of the DDI Vol. 1 corpus, the general-curve
corpus and benchmarks 265/269, 60 s per case. In 33 of them (34 with the integrand
below) the nested stage's budget expired, and only those can change; 15 of the others
and a 62-case control (mixed transcendental–algebraic integrands from the DDI corpus
and the ParallelMixedTower tests, a FriCAS-corpus sample) gave the same answers in
both orders.

| On the 34 expiring cases | plain decline (before) | deferred (now) |
|---|---|---|
| answers, all verified | 4 | 15 |
| answers lost | — | 0 |
| total time | 1158 s | 1353 s |
| 60 s timeouts | 14 | 15 |

The 11 gains include `x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])` (Trager
needs 10.6 s, just over its 10 s budget; it took 45 s of ParallelMixedTower to decline
first and timed out at 40 s; now about 27 s quiet, up to 48 s under load, 760 leaves),
eight DDI integrals the resumed Trager decides in 10-40 s, and two (nested_11-i,
nested_17-ii-inst) that Trager answered just inside its budget on that run, which is
noise at the budget's edge. Several of these answers are large (up to 60800 leaves), but before
there was no answer at all. The cost is in declines. Three integrals that declined in
13-59 s now run to the 60 s limit in the resumed Trager, and four declines take 10-20 s
longer. A 3 s ParallelMixedTower probe, as at "08b", lost DDI chebychev_5-viii, which
ParallelMixedTower closes in 5 s, to a resumed Trager that ran to the limit. With 10 s
the probe keeps it.

Moving the full ParallelMixedTower run after an unbudgeted Trager on every expiry, with
no probe, would lose that answer. Running ParallelMixedTower in full first is what
timed out the integrand above. A structural gate (algebraic integrands to Trager first,
mixed ones to ParallelMixedTower first) is already the cascade's behaviour, because the
Trager gates admit algebraic integrands only.

*Bertrand first (v0.6985).* When the outer radicals (those whose base holds another
radical of x) are all square roots of one base, there are no parameters and no algebraic
constants (`Integrate\`CascadeGateQ["BertrandNested", f, x]`), the stage first runs
`Integrate\`BertrandCascade` under `$BertrandCascadeBudget`. A Bertrand answer takes
Trager's place, and ParallelMixedTower still gets its 3 CPU seconds to offer a smaller
form. A Bertrand certificate ends the elementary stages. A decline (genus-0 image, a model
over Q(theta), a nesting Unnest cannot flatten) or an expired budget hands over to
Trager. On the DDI nested probe the gate admits 72 cases. Bertrand answers 4 (0.01-0.03
s against Trager's 0.01-0.16 s) and certifies 1, and its 67 declines cost 0.15 s in all.
The time on slow nested integrals is elsewhere (DerivativeDivides, Linearity and the
ParallelMixedTower probe). On benchmark 269's B9 family this stage now takes about
0.05 s of Bertrand work plus the probe.

| Input | Before | Now |
|---|---|---|
| `Integrate[Sqrt[2 x^2 + Sqrt[4 x^4 + 3]], x]` | unevaluated | 169 leaves, 0.35 s |
| `Integrate[(Sqrt[2] x^3 - Sqrt[2 x^6 - 1])^(1/3), x]` | ParallelMixedTower grinds past 30 s | 3.9 s |
| `Integrate[1/(-2 x + Sqrt[4 x^2 + 3 x + 5])^(3/4), x]` | ParallelMixedTower grinds past 30 s | 0.2 s |
| `Integrate[Sqrt[1 + Sqrt[1 + x^2]], x]` | ParallelMixedTower, 66 leaves | the same 66 leaves (Trager's form: 262) |

**Budgets.** `$TragerCascadeBudget` and `$BronsteinCascadeBudget` hold the
CPU-time budget in seconds (default 10 each; `Infinity` removes it). The budget
only schedules the method; it never abandons it:
- When a budget expires, the cascade moves on to its later stages. GeneralisedGoursat,
  for one, closes in about a second pseudo-elliptic integrands that Trager needs
  minutes for.
- If none of the later elementary stages closes the integral, the method is resumed
  with no budget, before the special-function stages (`ParallelMixedSpecial`, Roach,
  the G&R table). Its elementary answer, or its certificate, is then the result.
- The resumed run happens only at the outermost `Integrate`. A speculative nested
  integration declines promptly, as before.
- After an expiry, ParallelMixedTower gets only 3 CPU seconds at its own stage
  (v0.6987). The method is then resumed, and ParallelMixedTower runs in full only if
  the resumed method also declines. Before, the full ParallelMixedTower run (about 45 s
  when it fails) came first and could use up the caller's time: on the 803-integral DDI
  corpus under a 60 s limit, `danger-d1-v-p`/`-m` (Trager answers in about 23 s) and
  `gg_13-ii` timed out and are now answered, none is lost, and the total time is 77 s
  lower. One answer is larger: `multmeth-m2-inst` comes back in 7 s instead of 29 s,
  but as Trager's 5171-leaf form instead of ParallelMixedTower's 348 leaves.
- The nested-radical stage "16a" defers its expiry the same way (cascade order PMT),
  with a 10 s ParallelMixedTower probe. Its resumed run keeps the general-curve engine
  on. Before, its expiry was a plain decline and the full ParallelMixedTower run came
  next (measurements under "Nested radicals" above).

Before v0.6744 an expiry was a plain decline. The cascade then returned unevaluated
what Trager or Bronstein decides in 10-40 s: 14 cases of benchmark 262 and 22 of 263.

**Certificates.** A certificate from either stage has two effects:
- the stages that can only answer elementarily (`ParallelMixedTower`, Goursat) are
  skipped;
- the special-function stages still run, since an Erf or elliptic form may exist.

The certificate's `Integrate::nonelem` is held. It is printed only if no later stage
answers.

**Parameters.** `Integrate\`$CascadeParameters` names the stages that accept an
integrand with symbolic parameters (free symbols other than x):
- the default is `{"Trager", "BronsteinGeneral"}`;
- `"Trager"`: the Trager stage, and Trager on the one-radical (Kummer) pieces inside
  `ParallelMixedTower`;
- `"BronsteinGeneral"`: Bronstein's full algorithm, after the substitution methods.
  `ParallelMixedTower` runs first, for at most 8 s, and its answer is taken;
- `"Bronstein"`: the early, single-radical Bronstein stage;
- `True`: every stage; `False`: none.

Answers and certificates are generic in the parameters. An antiderivative holds
for every value outside a proper Zariski-closed set (the zeros of the denominators
and leading coefficients met). `Integrate::nonelem` holds for every value outside
a countable set, which need not be Zariski-closed: an elliptic curve point of
infinite order over Q(a) can be torsion at infinitely many specialisations.
No certificate is given when a branch of the integrand depends on the sign of a parameter:
`a x + Sqrt[a^2 x^2]` is `2 a x` for `a > 0` and 0 for `a < 0` (x > 0).
``Bronstein`ParameterBranchFreeQ[f, x]`` is the test; it is also False when the function field
of `f` could not be built within 5 s.

`"BronsteinGeneral"` joined the default in v0.7656: on the 987 cases of benchmark 258
with a logarithm or an exponential it adds 161 antiderivatives and 197 certificates, with
no wrong answer or false certificate found. An integrand it cannot decide costs up to the
10 s of `$BronsteinCascadeBudget`.

The earlier default, `{"Trager"}`, was set by benchmark 258 (`benchmarks/258-parametric-ab`), 1661
parametric cases with each arm run with the setting off and on. At the Trager
stage, 239 cases improve: 187 new `Integrate::nonelem` certificates, 28 new
antiderivatives, 2 wrong answers corrected, the rest smaller or faster. There
are no new wrong answers or false certificates. Three are worse, after a quiet
rerun of the flagged rows: two antiderivatives get larger
(`x/(Sqrt[1 + a + x^4] (1 + x^2 + x^4))`, 107 to 280 leaves, and
`E^x (E^x - 2)/(Sqrt[2 + a + E^x] (1 - E^x + 2 E^(2 x)))`, 78 to 179), and one
takes 10 s instead of 0.05 s. At the Bronstein stage, about 450 improve, but about 110 answers come
out 5 to 500 times larger than the ones later stages give, because the tower
presentation over Q(a) is much bigger. So the early Bronstein stage stays opt-in.
`ParallelMixedTower` offers a parametric Kummer piece to its own integrator for
3 seconds before Trager. Where that integrator answers quickly its answer is the
compact one, and where it does not, it usually hangs.

| Input | Output |
|---|---|
| `Integrate[1/(x Sqrt[1 - x^3]), x]` | Trager's `1/3 Log[(-2 + x^3 + 2 Sqrt[1 - x^3])/x^3]` |
| `Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), x]` | `-2/Sqrt[x + Log[x]]` |
| `Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x]` | unevaluated, `Integrate::nonelem` |

#### Integrate`$LastCascadeStage

`Integrate\`$LastCascadeStage` names the stage that closed the last outermost
Automatic indefinite `Integrate[f, x]`. It is set only by the outermost frame (a
stage's sub-integrals do not change it), set to `None` when the pass starts (so a
run cut short leaves `None`), and left unchanged by a pinned `Method -> "..."`
call. When nothing answered and a stage proved the integrand non-elementary it is
`"<stage> (certificate)"`; `None` when neither.

The names are stable: unlike the profiler labels of
`MATHILDA_INTEGRATE_PROFILE` (`"08a Bertrand"`, ...), they carry no position
numbers. Most are the `Method -> "..."` name of the stage's algorithm.

| Stage | Name |
|-------|------|
| undefined-function integrand | `"Undefined"` |
| step factor `g(x) UnitStep[x - a]` | `"UnitStep"` |
| elliptic trig recogniser, inverse-trig sawtooth | `"EllipticTrig"`, `"InverseTrigSawtooth"` |
| rational functions | `"BronsteinRational"` |
| linear / quadratic / linear-ratio radicals | `"LinearRadicals"`, `"QuadraticRadicals"`, `"LinearRatioRadicals"` |
| Chebychev binomials (both slots) | `"ChebychevAlgebraic"` |
| Fresnel, Gaussian, Gamma power | `"Fresnel"`, `"Gaussian"`, `"GammaPower"` |
| Bertrand, GeneralisedGunther, early Trager, Bronstein | `"Bertrand"`, `"GeneralisedGunther"`, `"Trager"`, `"Bronstein"` |
| early Risch probe, recursive Risch | `"RischTranscendentalEarly"`, `"RischTranscendental"` |
| linearity, linear-argument substitution, Weierstrass | `"Linearity"`, `"LinearArgument"`, `"Weierstrass"` |
| derivative-divides | `"DerivativeDivides"` |
| CRC table, G&R table | `"CRCTable"`, `"GRTable"` |
| polylog ladders, holonomic, Bessel hypergeometric | `"PolyLogLadder"`, `"Holonomic"`, `"BesselHypergeometric"` |
| by parts (Log, special functions), exponential rewrite | `"LogByParts"`, `"SpecialByParts"`, `"ExpRewrite"` |
| Trager on nested radicals | `"TragerNested"` |
| Bronstein on algebraic functions at any level of the tower | `"BronsteinGeneral"` |
| ParallelMixedTower (probe or full) | `"ParallelMixedTower"` |
| Goursat | `"GeneralisedGoursat"` |
| resumed after an expired budget | `"TragerResumed"`, `"BronsteinResumed"`, `"TragerNestedResumed"`, `"TragerConstantsResumed"` |
| special functions (incl. the binomial 2F1) | `"ParallelMixedSpecial"` |
| Trager on algebraic constants | `"TragerConstants"` |
| Adamchik-Marichev Meijer G | `"Roach"` |

A held GeneralisedGunther answer that is finally returned reports
`"GeneralisedGunther"`. Tests: `tests/test_integrate_cascade_stage.c`.

### Integrate`GRTable

The Gradshteyn & Ryzhik table stage (`Method -> "GRTable"`, and the last
stage of the automatic indefinite and definite cascades) answers an integral from a table
of formulas from Gradshteyn & Ryzhik, *Table of Integrals, Series, and
Products*, 7th ed., chapters 2–7 and 17.  Every record is a book formula the
G&R oracle verified numerically (`tools/gr/verify.m`, two parameter
instantiations), that the Python cross-check (`tools/gr/pycheck.py`) does not
contradict, whose stated conditions survive the condition audit
(`tools/gr/condaudit.py`), and that `Integrate` did not already close.  The
table holds no formula `Integrate` already solves, so it never replaces a
general algorithm.  Called alone (v0.7402): `` Integrate`GRTable[f, x] `` and
`` Integrate`GRTable[f, {x, a, b}, Assumptions -> a] ``, which keep a
`ConditionalExpression` answer as the pinned method does (the cascade declines
one); unevaluated when no record matches.

- **Records** live in `src/internal/GRTables/` (`Indefinite.m`,
  `DefHalfLine.m`, `DefWholeLine.m`, `DefUnit.m`, `DefTrig.m`, `DefOther.m`),
  generated by `tools/gr/build_table.py`; the engine is
  `src/internal/GRTable.m`.  Nothing is read at startup: the engine loads on
  the first query and each file on the first query of its interval class.
  The engine's names live in `GRTable`Private``, the records' symbols (the
  book's parameter names) in `GRTable`R``, so no record parameter can
  collide with an engine variable.
- **Matching** is unification, not one rule per formula: each maximal
  `x`-free subterm of the record's integrand becomes a slot, optional inside
  `Times`, `Plus` and power exponents, so `x^(5/2)/((2 + x)^3 (5 + x)^3)`
  matches `x^(nu - 1)/((beta + x)^mu (gamma + x)^rho)`.  The record's
  parameters are solved from the slot equations; a power slot has several
  roots (`a^4` gives `±a, ±I a`), and the principal one (real and positive
  for positive query symbols) is tried first.  Every record in the bucket is
  tried, and the unconditional answer with the most principal solution wins.
  Records are filed under a
  dispatch key (the heads of the integrand's `x`-dependent subterms and the
  interval ends), so a query reads one bucket.
- **Conditions**: each book condition is settled by `Refine` under the
  caller's `Assumptions` (or found among them).  A condition proved false is
  a decline; one left open is returned in a `ConditionalExpression` (pinned
  method only).  Book conditions are audited: `tools/gr/condaudit.py` samples
  points the stated conditions admit and compares the book's value with
  `NIntegrate`; a formula wrong there is corrected from first principles
  (`tools/gr/cond_fixes.tsv`) or left out.
- **Convention**: `Integrate[1/x, x]` is `Log[x]`, so the book's antiderivative
  `Log[Abs[u]]` is stored as `Log[u]`, integrand and value alike
  (`tools/gr/logconv.py`).
- **Parameter-point validation** (`tools/gr/grvalidate.{m,py}`, 2026-12-30).
  Every definite record with parameters is evaluated at points that satisfy
  its conditions and compared with `NIntegrate`: real points, complex points,
  and points near the boundary of the condition. At points that violate a
  condition, the integral should diverge or differ; agreeing there is only
  reported. Unlike the condition audit, a quadrature that does not converge
  is tested for divergence (a non-integrable power and log at an end or a
  pole; no decay at infinity, measured against the phase growth of an
  oscillating factor). A real integrand with a complex value also counts
  as wrong.
  - It found G&R 3.462.12b, whose transcribed condition admitted the pole of
    `(a x − b)^m` on the path: `Integrate[E^-x/(x + a), {x, 0, Infinity},
    Assumptions -> a < 0]` returned `E^a Gamma[0, a]` for a divergent
    integral.
  - First pass over 3132 records: 2778 OK, 178 flagged, 171 timed out
    (unchecked) and 5 with no decidable point.
  - Of the 178, 161 were wrong:
    - 8 are corrected by hand in `cond_fixes.tsv`, each with its derivation
      (3.462.12b, 3.232, 3.245, 3.769.3, 3.423.4, 3.512.1, 4.299.4, 6.512.10);
    - 84 are restricted to where they were verified, in
      `audit/grvalidate.fix`: real parameters, a parameter nonzero, or one
      positive;
    - 69 are left out, in `audit/grvalidate_wrong.tsv`.
  - The other 17 were false alarms of an early divergence test.
  - The table now holds 3676 records.
- **Self-check**: a definite answer is compared with `NIntegrate` (3 s
  budget). Since 2026-12-30 a symbolic answer is checked at a generic point
  of the assumptions and the open conditions; before, it was not checked.
  A real integrand on a real interval with a complex value is a decline.  An antiderivative is differentiated and compared
  with the integrand, at generic parameter values, at sample points on every
  real component of the integrand's real domain: both signs of `x` and several
  periods (`|x|` from 0.31 to 27.1), a point where the integrand is not real
  being outside that domain (`IntegralTableCheck`RealLineQ`,
  `src/internal/IntegralTableCheck.m`, shared with the CRC table and the
  verification tools).  A failed check is a decline.  Sampling `0 < x < 1.5`
  alone had admitted G&R 2.621.1, `Int dx/Sqrt[Sin[2 x]]`, right on
  `(0, Pi/2)` and wrong on `(Pi, 3 Pi/2)`.
- **Real-line audit** (`tools/gr/branchaudit.py`, 2026-11-28): every
  indefinite record, and every definite record with a parameter end (an
  antiderivative in that end, checked inside the record's own conditions),
  passes that check.  It found 102 indefinite records whose elliptic amplitude
  the book writes as `ArcSin[g]` of a radical whose sign was dropped (2.464,
  2.571–2.621, 5.132–5.133; right on one half-period only), 2.284 (`Sqrt[c^2 ..]`
  for `c Sqrt[..]`), 2.841.2 (`Log[x + Sqrt[x^2 - a^2]]`, right for `x > a`
  only), 3.166.10 (even in `u` where the integral is odd) and 3.165.7 (needs
  `a > 0`).  Each was corrected from first principles, with the derivation in
  `tools/gr/value_fixes.tsv` / `cond_fixes.tsv`; for example 2.621.1 is now
  `EllipticF[2 ArcTan[Sqrt[Tan[a x]]], 1/2]/(Sqrt[2] a)`.
- `GRTable`Count[]` is the number of records loaded so far.

```
Integrate[x^(5/2)/((2 + x)^3 (5 + x)^3), {x, 0, Infinity}]
  (* G&R 3.197.1: (3 Sqrt[5] Pi)/(8 (725 + 229 Sqrt[10])) *)
Integrate[E^(a x^n)/x, x, Method -> "GRTable"]
  (* G&R 2.325.7: ExpIntegralEi[a x^n]/n *)
```

The corpus, triage and the book errors found are in
[`docs/design/gr_integrate_triage.md`](../../design/gr_integrate_triage.md).

### Integrate`CRCTable

`Integrate`CRCTable[f, x]` looks `f` up in the CRC Standard Mathematical
Tables (31st ed., 600+ formulas).  The rules live in
`src/internal/CRCMathTablesIntegrals.m`, internally on the head
`IntegrateTable`; `Integrate`CRCTable` is a thin wrapper around it.
The .m file is `Get`-loaded on the first invocation of the CRCTable
stage rather than at startup, so sessions that never call `Integrate`
pay nothing for the table.

Every recursive rule in the table carries an `IntegerQ[index] && index
> base` (or `< base`) guard sufficient to guarantee termination via
first-principles analysis of the reduction direction.  Without these
guards rules such as Formula 67 (the `1/(a + b x^2)^m` reduction, guarded
`IntegerQ[m] && m > 1`) would diverge on negative or non-integer `m`.  As
defence in depth, every recursive call a rule makes goes through
`Integrate`CRCRec`, which counts the nesting depth of `IntegrateTable`
itself (a `Block`, so the count unwinds with the evaluation) and, past 256
levels, emits `Integrate`CRCTable::depth` and abandons the lookup (a
decline) rather than running into `$RecursionLimit`.  (Until 2026-11-28 the
cap counted re-entries into the C stage only, which the table's own
recursion never makes, so it bounded nothing.)

Every answer is checked before it is returned: its derivative must equal the
integrand at sample points on every real component of the integrand's real
domain, both signs of `x` and several periods (`IntegralTableCheck`, the
check the G&R table runs too).  A disagreement is a decline.  The audit that
introduced the check (`tools/gr/branchaudit.py crc`, every case of
`tests/CRCIntegralsCorpus.m`) corrected, from first principles, the rules
right for `x > 0` only: `ArcSec[x/c]` for the `x^2 - c^2` forms (Formulas
171, 172, 178, 181, ...; now `ArcTan[Sqrt[x^2 - c^2]/c]`), the `ArcSec`/`ArcCsc`
integrals (now in `w = Sqrt[1 - 1/(a^2 x^2)]`, with a reduction rule for
`x^k/w`), Formula 141 (`2 Sqrt[u v]/(k u)`), `1/(x Sqrt[a + b x + c x^2])`
for `a < 0` (an `ArcTan`), and Formula 422 (`1/Sqrt[a + b Tan[c x]^2]`, wrong
on every other period).

The table covers the inverse-trig and inverse-hyperbolic families
(Formulas 427–464 and their `427h`–`464h` analogs) among many others.
Rules whose denominator carries a *squared* coefficient
(`Sqrt[1 ∓ a^2 x^2]`, `(1 ± a^2 x^2)`) bind that coefficient linearly as
`a_` via `c_ + a_. x_^2` and recover the linear coefficient as `Sqrt[±a]`
on the RHS (with a `Condition` linking it to the numerator coefficient) —
the matcher does not invert a square, so `a_^2` in a pattern will not
bind. Some more elaborate multi-argument `/;`-guarded rules still do not
fire; this is a separate issue tracked under the matcher work.

### Integrate`Undefined

`Integrate`Undefined[f, x]` integrates expressions that are rational in
**undefined functions** `u[x]` and their derivatives, following Kelly
Roach, "Indefinite and Definite Integration" (1992), §1.7 ("Undefined
Functions").  Each undefined function value `u[g]` and its derivative
tower `u'[g], u''[g], …` is treated as a differential-field generator;
the integrand is reduced by recognising integration-by-parts /
total-derivative structure in the top generator.  A single inner call to
the rational integrator over a substituted generator symbol subsumes
Roach's polynomial, fraction, and log parts (so `1/u -> Log[u]`,
`1/u^2 -> -1/u`, and `a/(a^2+u'^2) -> ArcTan` all fall out).  Composite
arguments are handled via the chain rule (`g' = D[g, x]`).  A logarithm of
an unknown-function expression, `Log[eta]`, is itself recognised as a
transcendental generator and reduced by parts
(`Integrate[C L + D, x] = G L - Integrate[G L' - D, x]` with
`G = Integrate[C, x]`, `L' = eta'/eta`), with self-referential resolution
for perfect powers (`Integrate[Log[f] f'/f, x] = Log[f]^2/2`).  The stage
is gated to only run when `f` contains an undefined-function derivative or
such a logarithm; genuinely non-elementary integrands (e.g. `f'[x] g'[x]`,
`f'[x]^2`) are left unevaluated, with a cycle guard preventing the by-parts
recursion from looping.  `Protected`.

Known limitations: transcendental generators other than `Log` (e.g.
`ArcTan[eta]`, `Exp[eta]` with `eta` containing an unknown function) are
not yet recognised; nested unknown arguments `f[g[x]]` (with `g` itself
undefined) are deferred.

```mathematica
In[1]:= Integrate[x f'[x] + f[x], x]
Out[1]= x f[x]

In[2]:= Integrate[f'[x] g[x] + f[x] g'[x], x]
Out[2]= f[x] g[x]

In[3]:= Integrate[f'[x]/f[x], x]
Out[3]= Log[f[x]]

In[4]:= Integrate[(f'[x] g'[x] - f[x] g''[x])/(f[x]^2 + g'[x]^2), x]
Out[4]= -ArcTan[Derivative[1][g][x]/f[x]]

In[5]:= Integrate[2 x f'[x^2], x]            (* composite argument *)
Out[5]= f[x^2]

In[6]:= Integrate[(f[x] - x f[x] + f[x] Log[x f[x]] + x f'[x])/f[x], x]
Out[6]= -1/2 x^2 + x Log[x f[x]]            (* Log[eta] generator *)

In[7]:= Integrate[Log[f[x]] f'[x]/f[x], x]
Out[7]= 1/2 Log[f[x]]^2                     (* self-referential by-parts *)
```

### Integrate`DerivativeDivides

`Integrate`DerivativeDivides[f, x]` integrates **by substitution** — the
classical "derivative-divides" method (Moses' SIN, Maxima's `diffdiv`).  It
recognises an integrand of the shape `f(x) = c · h(u(x)) · u'(x)`, reduces the
problem to `Integrate[h[u], u]`, and back-substitutes `u -> u(x)`.
Implemented in `src/calculus/integrate_derivdivides.c`.

Candidate kernels `u(x)` are every distinct subexpression of `f` that depends
on `x`, except `x` and `f` themselves (the C analogue of
`Cases[Union[Level[f, {0, Infinity}]], e_ /; !FreeQ[e, x]]`).  The one exception
is an exponential `f = E^(c x + d)`, which is its own kernel (quotient `1/c`), so
`E^x` closes as `c E^x` does.  Two
complementary strategies are tried per kernel, each followed by a
**verification gate** `PossibleZeroQ[D[result, x] - f] === True` (numeric
sampling; as of 2026-06-09 the former rigorous `Simplify` confirm was dropped —
it cost ~1.1 s of `trigrat` normalization on the radical-trig cases for no gain
over the sampler):

1. **Direct quotient** — `q = Cancel[Together[f / D[u(x), x]]]`, then
   `q /. u(x) -> u`; accepted when free of `x`.  Cheap, emits no diagnostics,
   handles transcendental compositions (`x Exp[x^2]`), and **selects the
   correct radical branch inherently** (no squaring).  Tried first.
   `Cancel[Together[...]]` can merge a sum kernel into a larger sum (with
   `u(x) = 1 + (1 + x) Log[x]^2`, the quotient is
   `1/(1 + (1 + x) Log[x]^2 + u(x)^(2/3))`), so when `q /. u(x) -> u` leaves
   `x`, the substitution is made first, `(f //. u(x) -> u)/(u'(x) //. u(x) -> u)`,
   and then cancelled.  Before v0.6760 whether a substitution was found could
   depend on a constant factor: the same integrand closed with a factor `1/3`
   (whose quotient kept `u(x)` inside a product) and not without it.

2. **Eliminate / Solve** — builds the differential relation
   `Eliminate[{Dt[y] == f Dt[x], u == u(x), Dt[u == u(x)]}, {x, Dt[x]}]`,
   solves for `Dt[y]`, and reduces each branch with `Factor //@ `,
   `PowerExpand` and `Cancel[. / Dt[u]]`.  It closes integrands the direct
   strategy cannot — including **radical substitutions** like
   `u = Sqrt[Tan[x]]` (reducing `Integrate[Sqrt[Tan[x]], x]` to the rational
   integral `2 u^2/(1 + u^4)`), and cases where `Cancel` canonicalises
   `1/Cos[x]` to `Sec[x]`, breaking the syntactic substitution.  Because the
   algebraisation can square radicals and invert functions, `Solve` returns
   several branches; the verification gate is what **selects the branch that
   differentiates back to `f`**.  This strategy runs in the Automatic cascade as
   well as under the explicit method (its Eliminate `::ifun` / `::alg`
   diagnostics are muted while the integrator drives it).  Because it is
   heavyweight (~0.1–1 s per kernel), as of 2026-06-09 it runs **only on the
   outermost integrand** — reduced sub-integrals are finished by the direct
   strategy and the rest of the cascade.

   **Degree gate.** When `f` and `u(x)` are algebraic in `x` (rational
   operations and rational powers only), a kernel is declined before its
   relation is computed if the reduced integrand `g = f/u'` has a higher
   algebraic degree over `Q(u)` than `f` has over `Q(x)`. The degree of `f` is
   bounded by `D`, the product of its radical indices. The degree of `g` is the
   degree in `G` of the squarefree eliminant of `{G == g, 17/11 == u(x)}`,
   which is a zero-dimensional elimination on one fibre and costs a few ms.
   That substitution would make the integral harder, and its full relation is
   the expensive part. On
   `x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])` (`D = 4`), eight of
   the eleven kernels have degree 8–16. Their Eliminate calls ran for minutes
   at more than 1 GB, or their `Solve` + `Cancel` steps took 13–16 s each. The
   explicit method now declines in about 2 s. Transcendental integrands are not
   gated.

The reduced integral re-enters the full `Integrate`, so substitutions compose.
`Integrate` takes a **`TimeConstraint`** option (default **3**, `Infinity` for no
budget; `Options[Integrate]`). It gives this stage a CPU-time deadline, armed
once per top-level evaluation (`integrate_arm_budget` hands it to the stage) and
shared by every nested descent, which bounds the kernel and branch loops and the
`Eliminate`/`Solve` calls; the cascade itself also keeps its own per-candidate
(0.5 s) and per-stage (3 s) CPU budgets. It is **not yet a hard bound** — a single
long-running evaluation inside another stage can overrun it — and it is deliberately
**not** allowed to abandon the rest of the cascade: doing so was measured to cost
eight closes in 125, because the stages after the expensive one are cheap
(ParallelMixedTower 0.27 s, ParallelMixedSpecial 0.34 s mean) and are often the
ones that actually close the integrand. An explicit `Method -> name` is a
deliberate request for the full search and carries no budget unless you pass
`TimeConstraint` yourself.

Where the time actually goes, measured from inside the cascade with
`MATHILDA_INTEGRATE_PROFILE=1` over 25 integrands `Integrate` cannot close: the
eight cheap exact stages ahead of this one cost **0.0%** (0.14 s in total), while
the linearity split is **43.5%** and this stage **47.3%** — 90.8% in two stages,
both because they recurse speculatively into the whole cascade (per `Plus` term and
per candidate kernel respectively, and the cascade runs at every depth). So the
cascade is ordered correctly; the cost is the fan-out.

Three guards keep the recursion finite and cheap: an **integrand memo** that
short-circuits any integrand (canonicalised by renaming the integration variable
to a fixed sentinel) already attempted in the current top-level descent — this
breaks circular substitution chains and collapses overlapping subproblems that
would otherwise fan out exponentially (e.g. `Integrate[x Sin[x^2], x]`); the
**outermost-only** restriction on the Eliminate/Solve search above; and a hard
depth backstop (8) with per-call fresh substitution symbols.  Strict: returns
unevaluated when no substitution closes the integral.  `Protected`.

Known limitations: kernels must appear **literally** in `f` (so `Tan[x]`,
which Mathilda keeps atomic rather than `Sin[x]/Cos[x]`, exposes no `Cos[x]`
kernel — such integrands are handled by the transcendental Risch stage instead); the reduced
integral must itself close under the other methods.

```mathematica
In[1]:= Integrate[Sin[x] Sqrt[1 - Cos[x]], x]      (* direct, correct branch *)
Out[1]= 2/3 (1 - Cos[x])^(3/2)

In[2]:= Integrate[1/(x Log[x]), x]
Out[2]= Log[Log[x]]

In[3]:= Integrate[Sin[x]/Cos[x]^2, x, Method -> "DerivativeDivides"]
Out[3]= Sec[x]                                      (* via Eliminate/Solve *)

In[4]:= Integrate`DerivativeDivides[2 x Exp[x^2], x]
Out[4]= E^x^2

In[5]:= Integrate[Sqrt[Tan[x]], x]                  (* u = Sqrt[Tan[x]] *)
Out[5]= ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + ArcTan[1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2]
          - Log[1 + Tan[x] + Sqrt[2] Sqrt[Tan[x]]]/(2 Sqrt[2])
          + Log[1 + Tan[x] - Sqrt[2] Sqrt[Tan[x]]]/(2 Sqrt[2])

In[6]:= Integrate[Sqrt[Cot[x]], x]                  (* u = Sqrt[Cot[x]] *)
Out[6]= -ArcTan[-1 + Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2] - ArcTan[1 + Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2]
          - Log[1 + Cot[x] - Sqrt[2] Sqrt[Cot[x]]]/(2 Sqrt[2])
          + Log[1 + Cot[x] + Sqrt[2] Sqrt[Cot[x]]]/(2 Sqrt[2])
```

### Integrate`LinearRadicals

`Integrate`LinearRadicals[f, x]` integrates a **rational function of `x` and
radicals `(a x + b)^(m/n)` that share one linear argument** by the classical
rationalising substitution `u = (a x + b)^(1/n)`, where `n = LCM` of the radical
denominators.  Implemented in `src/calculus/integrate_linrad.c`.

It first scans `f` for every `Power[base, p/q]` with `q > 1`: each `base` must be
a degree-1 polynomial in `x` and all must be the **same** linear form `a x + b`
(distinct bases — e.g. `Sqrt[x] + Sqrt[x+1]` — are rejected, as are radicals of a
non-linear argument such as `Sqrt[x^2+1]`).  With `x = (u^n - b)/a` and
`dx = (n/a) u^(n-1) du` the integrand becomes

```
Integrate[f, x] = (n/a) Integrate[ R[(u^n - b)/a, u^M1, u^M2, ...] u^(n-1), u ],
                  Mk = mk n / nk,
```

a **rational function of `u`** that `Integrate`BronsteinRational` closes exactly.
The radical substitution reuses `poly_subst_radical_to_gen` (shared with the
algebraic-factoring path); after the substituted integrand is confirmed rational
in `{x, u}`, the reduced integral re-enters the full `Integrate` and the result
is back-substituted `u -> (a x + b)^(1/n)`.  Unlike the heuristic methods, the
result is **not** put through a `Simplify[D[result, x] - f] === 0` gate: the
substitution is an exact bijection that introduces no branch issues, so the
antiderivative is correct by construction once the rational sub-integral closes.
(Skipping the gate also avoids a prohibitively expensive — and on integrands with
symbolic parameters, non-terminating — `PossibleZeroQ`/`Simplify` over the
symbolic-radical residue.)  A depth guard (8) and per-call fresh substitution
symbols keep the recursion finite and collision-free.  Strict: returns
unevaluated when `f` is not of this form or the reduced integral does not close.
`Protected`.

```mathematica
In[1]:= Integrate[1/Sqrt[x + 1], x]
Out[1]= 2 Sqrt[1 + x]

In[2]:= Integrate[Sqrt[x]/(1 + Sqrt[x]), x]
Out[2]= -2 Sqrt[x] + x + 2 Log[1 + Sqrt[x]]

In[3]:= Integrate[1/(1 + x^(1/3)), x, Method -> "LinearRadicals"]
Out[3]= -3 x^(1/3) + 3/2 x^(2/3) + 3 Log[1 + x^(1/3)]

In[4]:= Integrate[Sqrt[2 x + 3]/x, x, Method -> "LinearRadicals"]
Out[4]= 2 Sqrt[3 + 2 x] - 2 Sqrt[3] ArcCoth[Sqrt[3 + 2 x]/Sqrt[3]]
```

### Integrate`QuadraticRadicals

`Integrate`QuadraticRadicals[f, x]` integrates a **rational function of `x` and
square roots `(a x^2 + b x + c)^(m/2)` that share one quadratic argument** by a
classical **Euler substitution**.  Implemented in
`src/calculus/integrate_quadrad.c`.

It scans `f` for every `Power[base, p/q]` whose `x`-dependent `base` is a
degree-2 polynomial: each must be a **square root** (`q == 2`) and all must be
the **same** radicand `rad = a x^2 + b x + c` (a cube root such as
`(x^2+1)^(1/3)`, a radical of a cubic such as `Sqrt[x^3+1]`, or distinct
radicands are rejected; a purely linear radical belongs to
`Integrate`LinearRadicals`).  Substituting the radicals to a fresh symbol `y`
(`rad^(p/2) -> y^p`, via `poly_subst_radical_to_gen`) must leave a rational
function of `{x, y}`.

To keep the antiderivative **real-valued**, exactly **one** substitution is
chosen by the sign of the leading coefficient `a` (and, when `a < 0`, of the
discriminant `b^2 - 4 a c`) — the routine does *not* try all three Euler forms:

| Condition | Euler substitution | Image `y = Sqrt[rad]` |
|-----------|--------------------|-----------------------|
| `a > 0` | first | `Sqrt[a] x + u` |
| `a < 0` and `b^2 - 4 a c > 0` | third | `(x - alpha) u`, with `alpha` a real root |
| `a` symbolic | first (best-effort `a > 0` branch) | `s x + u`, `s` an opaque stand-in for `Sqrt[a]` |

For numeric `a < 0` a real radicand requires real roots, so the third
substitution subsumes the second (the `c > 0` form).  Each branch yields
`x = X(u)`, `dx = X'(u) du` and the radical image above; the rationalised
integrand `f dx /. {y -> ..., x -> X}` re-enters the full `Integrate` and the
result is back-substituted `u -> U(x)`.  As with `Integrate`LinearRadicals`, the
Euler substitution is an exact bijection on the relevant domain, so the result
is **not** put through a `Simplify[D[result, x] - f] === 0` gate — it is correct
by construction once the rational sub-integral closes.  A depth guard (8) and
fresh per-call substitution symbols keep the recursion finite.  Strict: returns
unevaluated when `f` is not of this form or the reduced integral does not close.
`Protected`.

**Symbolic leading coefficient (v0.6159).**
- *Closed form first.* A polynomial-over-`Sqrt[rad]` integrand with a symbolic
  `a` takes the closed-form path `qr_direct`. The result is collected over
  `Sqrt[rad]` and its `Log`:
  `Integrate[Sqrt[a x^2 + b x + c], x] == ((b + 2 a x) Sqrt[rad])/(4 a) +
  ((4 a c - b^2) Log[b + 2 a x + 2 Sqrt[a] Sqrt[rad]])/(8 a^(3/2))`.
  A cancelled `Log` vanishes, so `(k x + c)/Sqrt[1 - (k x + c)^2]` gives
  `-Sqrt[1 - (c + k x)^2]/k`. This case used to decline to the Euler form, whose
  second quadrature does not close.
  `MATHILDA_QR_SYMBOLIC_EULER` restores that decline for A/B testing.
- *Opaque stand-in in the Euler substitution.* When the Euler substitution does
  run with a symbolic `a`, it uses an opaque symbol `s` for `Sqrt[a]`. The
  `u`-integral is exact for every `s`, so the result is back-substituted with
  `s -> PowerExpand[Sqrt[Factor[a]]]`, any square root of `a`.
  - Before: `Sqrt[a^2]`, `(a^2)^(3/2)` and `a^3` were mixed together, which hid
    a repeated factor from the rational integrator.
  - Consequence: `Integrate[Sqrt[(a x + c)^2 - 1], x]` silently **lost its `Log`
    term**, and a `b`-scaled radicand gave a bogus `RootSum`.
- *Degree test on the expanded radicand.* The radicand's degree is read after
  expansion, so `1 - (c + k x)^2` is recognised as quadratic. Before, it scored
  degree 0, and the later stages spent 110 s failing on it.
- *A generic `s` is not every `s` (unreleased).* The `u`-integral is exact for
  a generic `s`, not at `s^2 = a`: the antiderivative of
  `(-1 - 2 x - r)/(-1 + 2 x + 2 x^2 - r + x r)`, `r = Sqrt[-1 + 2 x + 2 x^2]`,
  divides by `Sqrt[-128 + 96 s^4 - 32 s^6]`, which is 0 at `s = Sqrt[2]`. The
  stage answered `Indeterminate` (with `Power::infy`), and so did Automatic.
  The specialisation `s -> Sqrt[a]` is now made quietly (hidden from `Check[]`
  too), and an `Indeterminate` or infinite value declines the stage; the
  cascade's differentiation check drops any other wrong specialisation.

```mathematica
In[1]:= Integrate[1/Sqrt[x^2 + 1], x]
Out[1]= ArcSinh[x]

In[2]:= Integrate[1/Sqrt[1 - x^2], x]
Out[2]= ArcSin[x]

In[3]:= Integrate[1/Sqrt[a x^2 + 1], x]               (* symbolic leading coeff *)
Out[3]= -Log[-Sqrt[a] x + Sqrt[1 + a x^2]]/Sqrt[a]

In[4]:= Integrate[1/Sqrt[x^2 - 1], x, Method -> "QuadraticRadicals"]
Out[4]= Log[2 x + 2 Sqrt[-1 + x^2]]
```

### Integrate`LinearRatioRadicals

`Integrate`LinearRatioRadicals[f, x]` integrates a **rational function of `x`
and radicals `((a x + b)/(c x + d))^(m/n)` that share one linear-fractional
(Möbius) argument** by a rationalising substitution.  Implemented in
`src/calculus/integrate_linratiorad.c`.

It scans `f` for every `Power[base, p/q]` (`|q| > 1`) whose `base` depends on
`x`; all such bases must be **structurally identical** and `n = LCM` of the
radical denominators (distinct bases are rejected).  Unlike
`Integrate`LinearRadicals` / `Integrate`QuadraticRadicals`, the base is **not**
required to be a polynomial — it is the ratio
`Times[a x + b, Power[c x + d, -1]]`, which is exactly what partitions this
method from those two (their scans demand a polynomial base, so a ratio radical
falls through to here).  The shared base is canonicalised with
`Cancel[Together[.]]` and the Möbius coefficients read off its numerator
(`a, b`) and denominator (`c, d`); the denominator must be genuinely linear
(degree 1 — a constant denominator is `Integrate`LinearRadicals`' job) and the
map non-degenerate (`a d - b c != 0`).

With `m = n` the substitution `u = ((a x + b)/(c x + d))^(1/m)` inverts the
Möbius map,

```
x  = (d u^m - b)/(a - c u^m),
dx = m (a d - b c) u^(m-1)/(a - c u^m)^2 du,
```

and the radicals rewrite to `u` (`r^(p/q) -> u^(p m/q)`, via
`poly_subst_radical_to_gen`).  The result must be rational in `{x, u}`; the
rationalised integrand re-enters the full `Integrate` and the antiderivative is
back-substituted `u -> ((a x + b)/(c x + d))^(1/m)`.  As with the other radical
stages, the Möbius substitution is an exact bijection on the relevant domain, so
the result is **not** put through a `Simplify[D[result, x] - f] === 0` gate — it
is correct by construction once the rational sub-integral closes.  A depth guard
(8) and fresh per-call substitution symbols keep the recursion finite.  Strict:
returns unevaluated when `f` is not of this form or the reduced integral does
not close.  `Protected`.

```mathematica
In[1]:= Integrate[1/Sqrt[(x + 1)/(x - 1)], x]
Out[1]= (2 Sqrt[(1 + x)/(-1 + x)])/(-1 + (1 + x)/(-1 + x)) - 2 ArcTanh[1/Sqrt[(1 + x)/(-1 + x)]]

In[2]:= Integrate[1/Sqrt[(2 x + 1)/(x + 3)], x, Method -> "LinearRatioRadicals"]
Out[2]= -(5 Sqrt[(1 + 2 x)/(3 + x)])/(-4 + (2 (1 + 2 x))/(3 + x)) + (5 ArcTanh[Sqrt[(1 + 2 x)/(3 + x)]/Sqrt[2]])/(2 Sqrt[2])
```

### Integrate`Weierstrass

`Integrate`Weierstrass[f, x]` integrates a **rational function of the
trigonometric kernels** `Sin/Cos/Tan/Cot/Sec/Csc[x]` — or the **hyperbolic
kernels** `Sinh/Cosh/Tanh/Coth/Sech/Csch[x]` — by the continuous Weierstrass
substitution of Jeffrey & Rich (*The Evaluation of Trigonometric Integrals
Avoiding Spurious Discontinuities*, ACM TOMS 20(1), 1994).  Added 2026-06-09.

Algorithm: substitute `u = Tan[x/2]` (`u = Tanh[x/2]` for hyperbolic), turning
`f` into a rational function of `u`; integrate that (recursing through
`Integrate`BronsteinRational`); back-substitute; and — for the trigonometric
case — add the secular correction `K Floor[(x - b)/p]` (`b = Pi`, `p = 2 Pi`)
that removes the spurious jump discontinuities the classical substitution
introduces at the poles of `Tan[x/2]` (odd multiples of `Pi`).  The jump `K` is
the difference of the one-sided limits of the `u`-antiderivative at `±Infinity`;
if that limit diverges (a *genuine* singularity of the integrand) no correction
is applied.  A `TrigExpand` pre-pass reduces multiple/sum-angle arguments
(`Cos[2 x]`, `Cosh[x] Cosh[2 x]`, ...) to kernels of the bare variable.

The limits are taken term by term from the leading behaviour of each `ArcTan`
and `Log` argument (rational in `u`): `ArcTan[L |u|^d]` tends to
`(Pi/2) sigma(L)` and `Log[L |u|^d]` is `Log[L] + d Log[|u|]`.  So (since
2026-11-28) logarithms that diverge separately but whose `Log[|u|]`
coefficients cancel give a finite limit -- `Integrate[Tan[x]/(1 + Tan[x]), x]`
no longer keeps a jump of `-Pi` at `x = Pi` -- and symbolic coefficients give a
symbolic correction: `sigma(L) = Sign[L]/Sqrt[Sign[L^2]]` is the sign of a real
`L` and the sign of `Im[L]` for an imaginary one, so
`Integrate[1/(a + b Cos[x]), x]` carries a `Floor` term and is continuous at the
poles of `Tan[x/2]` for every real `a`, `b` (`a^2 > b^2` and `a^2 < b^2` alike).

The correction is shared (`integrate_jeffrey_backsub_correction`): any
back-substitution `u = Tan[a x + c]` or `u = Cot[a x + c]` wraps at the poles of
its kernel the same way, and `DerivativeDivides` applies it to such a kernel
(`Integrate[Sec[x]^2/(2 + Tan[x]^2), x, Method -> "DerivativeDivides"]` gains
`Pi Floor[(x - Pi/2)/Pi]/Sqrt[2]`).  The cascade's post-pass that unwinds
`ArcTan[Tan[w]] -> w` in a `DerivativeDivides` answer keeps a corrected answer
continuous: when the answer carries `Floor` terms it uses the exact identity
`ArcTan[Tan[w]] = w - Pi Floor[w/Pi + 1/2]` and merges that `Floor` with the
correction's (arguments differing by an integer), so
`Integrate[Sin[x]^2/(1 + Sin[x]^2), x]` reached through a `u = 2 x` substitution
is `x - ArcTan[Sqrt[2] Tan[x]]/Sqrt[2] - Pi Floor[(2 x - Pi)/(2 Pi)]/Sqrt[2]`,
not the form with an extra `Pi Floor[...]` that jumped by `Pi` at `x = Pi/2`.

**Hyperbolic case needs no `Floor` correction**: `Tanh[x/2]` is a smooth,
strictly monotone bijection `R -> (-1, 1)` with no poles, so the substitution
introduces no spurious discontinuity — the back-substituted antiderivative is
already continuous (genuine singularities such as `Cosh[x] = 2` are real poles
and are correctly left in place).

The substitution is an exact identity, the rational sub-integral is closed by a
verified integrator, and `Floor' = 0` almost everywhere, so the result is
**correct by construction** — no differentiate-back gate is applied (and the
`Floor` term would defeat symbolic `D` anyway).  In the Automatic cascade only
genuine rational integrands (a kernel in a denominator) are intercepted, so
polynomial trig such as `Integrate[Sin[x], x]` keeps its cleaner table form; the
explicit `Method -> "Weierstrass"` has no such gate.  Strict: returns unevaluated
when `f` is not a rational function of the trig/hyperbolic kernels of `x` (e.g.
`x` outside a kernel, a kernel of a nonlinear argument, mixed trig + hyperbolic,
or a radical of a kernel).  `Protected`.

```mathematica
In[1]:= Integrate[3/(5 - 4 Cos[x]), x]               (* paper eq. (10) *)
Out[1]= 2 Pi Floor[(-Pi + x)/(2 Pi)] + 2 ArcTan[3 Tan[1/2 x]]

In[2]:= Integrate[1/(2 + Cos[x]), x]                 (* continuous form *)
Out[2]= (2 Pi Floor[(-Pi + x)/(2 Pi)])/Sqrt[3] + (2 ArcTan[Tan[1/2 x]/Sqrt[3]])/Sqrt[3]

In[3]:= Integrate[1/(2 + Cosh[x]), x]                (* hyperbolic: no Floor *)
Out[3]= (2 ArcTanh[Tanh[1/2 x]/Sqrt[3]])/Sqrt[3]
```

### Integrate`Elliptic

`Integrate`Elliptic[f, {x, a, b}]` (optionally `Assumptions -> ...`) evaluates
the definite integral of `R(x, Sqrt[P(x)])` -- `R` rational, `P` a squarefree
cubic or quartic with exact coefficients -- over a real interval (`a`, `b` may
be `±Infinity`; a reversed interval is negated) in closed form with
`EllipticF`, `EllipticE`, `EllipticPi`, `EllipticK` (parameter `m = k^2`) plus
elementary terms (`ArcTan`, `ArcTanh`, `Log`, radicals).  Returns unevaluated
when it cannot.  `Protected`.  Source: `src/calculus/integrate_elliptic.c`.

Accepted integrands:
- every half-integer power `g^(k/2)` of a rational function `g` of `x`, as
  long as all of them share ONE squarefree kernel `P` (so `Sqrt[(z^2-1)/(9-z^2)]`
  is `(z^2-1)/Sqrt[(z^2-1)(9-z^2)]`, and `Sqrt[(5-z)(z-2)(z-3) z^3]` is
  `z Sqrt[(5-z)(z-2)(z-3) z]` on the interval); a radical in a denominator
  (`(1 + y)/(2 x + y)`) is rationalised, and a purely rational part is passed
  to `Integrate`;
- `P` with four real roots, two real roots and a complex pair, two complex
  pairs, or a cubic (three real roots or one); `P` must factor over `Q` into
  pieces of degree <= 2, or have its irreducible cubic/quartic roots in
  radicals (`x^4 + 1`, `x^3 - 2`);
- `P` of one sign on the interval (a negative `P` gives an `I` factor); poles
  of `R` real and off the closed interval, of any order.

Method:
1. **Normalise** to `A(x) + W(x)/Sqrt[P(x)]` with `P > 0` on the interval.
2. **Even form.**  `P = pi Q1 Q2` with real quadratic forms whose root pairs
   do not interlace (a cubic's fourth root is `Infinity`); the real Moebius map
   `x = (al t + be)/(ga t + de)` sending `0`, `Infinity` to the common harmonic
   pair of `Q1`, `Q2` (the roots of their Jacobian) makes both even in `t`:
   `dx/Sqrt[P] = (al de - be ga) dt/Sqrt[pi (A1 + B1 t^2)(A2 + B2 t^2)]`.  Of
   the two non-interlacing pairings of four real roots, both are tried and the
   simpler result kept (a rational harmonic pair gives rational parameters).
3. **Hermite reduction** in `t` leaves `Int dt/Sqrt`, `Int t dt/Sqrt`,
   `Int t^2 dt/Sqrt`, `Int dt/((t - tau) Sqrt)` and an algebraic part.
4. **Carlson.**  `s = t^2` turns the even parts into a cubic with three real
   linear factors `s, A1 + B1 s, A2 + B2 s` (DLMF 19.29.4, 19.29.7, 19.29.8)
   and the odd parts into a quadratic radical (`R_C` or an explicit
   logarithm); where the even/odd split puts a removable pole inside the
   range, both parts are Cauchy principal values.
5. **Legendre form** exactly (DLMF 19.25.5-19.25.14 for `R_F`, `R_D` with its
   special argument largest/middle/smallest, `R_J`; 19.20.14 for a negative
   `R_J` parameter; 19.2.17-19.2.20 for `R_C`).
6. **Verification.**  The 30-digit value of the closed form must agree to a
   relative `10^-20` with a 90-digit double-exponential quadrature of `f`
   (step sizes 1/32 and 1/64 must agree first); otherwise the stage declines.
   Internal probes are muted (no messages leak, `Check[]` is not tripped).

```
In[1]:= Integrate`Elliptic[Sqrt[(z^2 - 1)/(9 - z^2)], {z, 1, 2}]
Out[1]= -1/2 Sqrt[15] + 3 EllipticE[ArcSin[3 Sqrt[6]/8], 8/9] - EllipticF[ArcSin[3 Sqrt[6]/8], 8/9]/3

In[2]:= Integrate`Elliptic[1/((z + 14) Sqrt[(z - 1) ((z - 13)^2 + 81)]), {z, 2, Infinity}]
Out[2]= (-10 ArcTan[3] + 10 ArcTan[3 (-64 + 5 Sqrt[303])/71]
         + 3 Sqrt[10] EllipticF[ArcSin[7 Sqrt[2/101]], 9/10] + 3 Sqrt[10] EllipticK[9/10])/(450 Sqrt[6])

In[3]:= Integrate`Elliptic[1/((z - 5) Sqrt[(z^2 + 1) (z^2 - 4)]), {z, -Infinity, -3}]
Out[3]= ArcTanh[25/(3 Sqrt[273])]/Sqrt[546] - Sqrt[5] EllipticF[Pi/4, 1/5]/21
         + 4 EllipticPi[21/125, Pi/4, 1/5]/(105 Sqrt[5])
         + (Log[4/5] - Log[17 + Sqrt[273]] + Log[47 + 2 Sqrt[546]])/(2 Sqrt[546])

In[4]:= Integrate`Elliptic[x^2/Sqrt[(x + 1) (3 - x) (x^2 - 2 x + 2)], {x, -1, 3}]
Out[4]= 2 Sqrt[5] EllipticE[4/5]
```

Declines: a root of `P` or a pole inside the interval, a pole at an endpoint,
`deg P` not 3 or 4, two radicals with different kernels, symbolic
parameters, complex poles, irreducible factors whose roots need `Root`
objects (casus irreducibilis), a divergent integral.  When the harmonic pair
of `Q1`, `Q2` is irrational the output carries nested radicals (correct, but
not denested).

#### Trig radicals of a sign-changing radicand (v0.6540)

`Integrate[(A + B Cos[k x])^(+-1/2), x]` and `(A + B Sin[k x]^2)^(+-1/2)`
factor the radicand as `S (1 - m Sin[phi]^2)`. `Sqrt[S]` comes out only when
`S > 0` is provable; otherwise the antiderivative carries the locally constant
ratio `Sqrt[base]/Sqrt[base/S]`, so it differentiates back on every interval
where the radicand keeps its sign. `Cos[u] (A + B Cos[u])^(-1/2)` reduces to the
two kernel forms. A degenerate base with `S == 0` (`A + B == 0` for the cosine
form, `A == 0` for `Sin^2`) has no elliptic kernel -- `Sqrt[1 - Cos[x]]` is
`Sqrt[2] Abs[Sin[x/2]]` -- and the recogniser declines it (it had divided by
`S` and returned `Indeterminate`, pre-empting the cascade):
`Integrate[Sqrt[1 - Cos[x]], x] = -2 Sqrt[1 - Cos[x]] Cot[x/2]`.

```
Integrate[Sqrt[-Cos[x]], x]       (* 2 Sqrt[-Cos[x]] EllipticE[x/2, 2]/Sqrt[Cos[x]] *)
Integrate[Sqrt[Cos[x]], x]        (* 2 EllipticE[x/2, 2] *)
```

The special-function stage (ParallelMixedSpecial) verifies an answer at its
samples and also at spread points where the integrand is defined. When the
answer and the integrand differ by a locally constant factor (one whose
derivative vanishes, e.g. `Sqrt[x] Sqrt[x^2 - 1]` against `Sqrt[x^3 - x]`), the
answer is multiplied by that factor:
`Integrate[1/Sqrt[x^3 - x], x]` is
`2 Sqrt[1 - x] Sqrt[x] Sqrt[1 + x] EllipticF[ArcSin[Sqrt[x]], -1]/Sqrt[x^3 - x]`,
valid on all four intervals.

#### DiffUnderInt: exact readers, boundary limits, numeric confirmation (v0.6543)

- The inner families read an exponent or a partial-fraction base by
  `Coefficient[e, v, k]`, which silently drops a term of another degree. Each
  reader now requires `e` to be a polynomial of the expected degree
  (`-2 nu x^2 - mu x^4` is not a Gaussian; `-a/x^2 - mu x^2` is not
  `-mu x^2`), and a partial-fraction denominator's `v`-free cofactor is split
  off before its base is read (`(-1 + p q)(1 + p q)(p^2 + x^2)^2` is a constant
  times `(p^2 + x^2)^2`, not a quartic base).
- Repeated quadrature pins `I^(j)(p0)`, `j >= 1`, as the one-sided limit (from
  the side of the region) of `J_j(p)`, not as the integral of the derivative at
  `p0`: differentiation under the integral sign fails at a boundary point where
  the convergence is not uniform. When `J_j(p)` is out of reach the value at
  `p0` is used and the final result must agree with a quadrature at a generic
  interior point.
- A base point must lie in the closure of the assumed region for every assumed
  point (`a = 0` is no anchor under `0 < xi < 2 a`).

A definite result that carries `ComplexInfinity` or `Indeterminate` is no value:
a closed form valid off a set of parameter values (`Csc[nu Pi]` at integer `nu`)
leaves the integral unevaluated.

### InterpolatingFunction integrands

`Integrate[InterpolatingFunction[...][x], x]` returns the antiderivative as a
fresh applied `InterpolatingFunction[...][x]`, mirroring how
`D[InterpolatingFunction[...][x], x]` differentiates such objects.
Differentiation only bumps the object's derivative-order annotation; the
per-window evaluation kernels evaluate derivatives of order `>= 0` only and
cannot produce an antiderivative, so integration instead builds a genuinely new
interpolant (`src/calculus/integrate_interp.c`):

1. Read the grid x-coordinates from the object's stored table.
2. Sample the original function values `y_i = ifun[x_i]`.
3. Accumulate the antiderivative node values `F_0 = 0`,
   `F_i = F_{i-1} + Integrate_{x_{i-1}}^{x_i} ifun` by 5-point Gauss-Legendre
   quadrature (exact through degree 9 — i.e. the default/Spline/Hermite
   piecewise-cubic interpolants; very high explicit `InterpolationOrder` panels
   incur a small quadrature error).
4. Build a Hermite `InterpolatingFunction` through `{{x_i}, F_i, y_i}` — because
   the antiderivative's exact derivative is the original function, supplying
   `F'(x_i) = y_i` makes `D[Integrate[ifun[x], x], x]` round-trip to `ifun[x]`.

Only the 1-D, direct case (the applied argument is the integration variable
itself) is reduced; `Integrate[ifun[g[x]], x]` is not generally expressible as
an `InterpolatingFunction` and is left to the cascade above. The construction
also handles the derivative-annotated objects produced by `D` (integrating the
sampled derivative recovers the lower-order antiderivative). Computations use
machine doubles.

### Soundness gates on symbolic and tower stages (v0.458)

- **Symbolic-parameter residue families.** A pole's half-plane is classified at a sample point of the assumed region. The closed form is then re-derived with the poles classified at up to three further generic points of the same region, and it is withdrawn when they disagree. Radical root expressions can swap identities inside the region: `1/(1 + 2 a x^2 + b x^4)` across `a^2 = b`. A withdrawn value leaves the integral to the later stages.
- **ParallelMixedTower** (cascade and `Method -> "ParallelMixedTower"`) declines an integrand in which a kernel outside its elementary class (anything other than `Plus`, `Times`, `Power`, `Exp`, `Log`, trig, hyperbolic, their inverses and radicals) is applied to an x-dependent argument. Both it and the ParallelMixedSpecial cascade stage reject a result that mentions a symbol absent from the integrand. ParallelMixedSpecial also rejects `$Aborted`.
- **Trig towers (v0.6038).** BuildTower rewrites the trig functions of one argument through `t = Tan[a]` only when the reduction modulo `r^2 = 1/(1 + t^2)` leaves no `r` behind. A transcendental occurrence such as `E^Sin[x]` takes the half-angle `t = Tan[a/2]`; it used to give the tower `E^(r Tan[x])` with `r` free. TowerSpecialPlaces skips factors that carry no generator. `Integrate[E^Sin[x], x]` declines in 0.66 s, down from 10.2 s.

Regression coverage: `tests/test_mathar_regressions.c`; corpus: `tests/MatharDefiniteIntegralsCorpus.m`, `tests/MatharIndefiniteIntegralsCorpus.m`.

**v0.6033.**
- The exp-kernel rational reduction requires an integrand rational in its kernel.
- Differentiation under the integral sign carries the inner integral's ConditionalExpression condition to the answer (`Integrate[(x^a - 1)/Log[x], {x, 0, 1}]` is `ConditionalExpression[Log[1 + a], Re[1 + a] > 0]`).

- **Essential singularities in the exponent** (v0.6490). The contour-residue
  Gaussian and affine-exponent families and the Ramanujan Gaussian family now
  require the exponent to be a polynomial in x (`Exponent` reads only the top
  power, so `-x^2 - x^-2` had been read as `-x^2`):
  `Integrate[E^(-x^2 - 1/x^2), {x, 0, Infinity}]` was `Sqrt[Pi]/2`, now
  `BesselK[1/2, 2]` = √π/(2e²). A definite integral that every stage declines is
  retried once with its exponentials' exponents expanded and their x-free part moved
  into a constant factor: `Integrate[E^(-(x - 1/x)^2), {x, 0, Infinity}]` is
  `E^2 BesselK[1/2, 2]` = √π/2 (Cauchy–Schlömilch; previously `Sqrt[Pi] E^2/2`).

**Incomplete elliptic integrals and real branches (v0.6492).**
- ∫ c (A + B Sin[k x]²)^(±1/2) dx = c EllipticF/E[k x, −B/A]/(k √A) (or √A).
- ∫ c (A + B Cos[k x])^(±1/2) dx via Cos u = 1 − 2 Sin²(u/2).
- ArcTanh is put on its real branch (ArcTanh[1/g] for |g| > 1) by probing
  inside and outside (0, 1), with parameters sampled.
- ∫ dx/√Q with a negative leading coefficient and a discriminant of unknown
  sign uses the real ArcTan form.

**Wave 5 (2026-11).** Definite integrals of `Floor`, `Ceiling`, `IntegerPart`, `FractionalPart` and `Round` of an argument linear in `x` over a finite numeric range are split at the jumps (`Integrate[Floor[x], {x, 0, 3}]` is 3). A divergent even integrand over the whole line reports one `Integrate::idiv`, naming the user's interval.

### review_2 calculus fixes (unreleased: c-c2, c-c5, c-c6, c-c7)

- Piecewise definite integrals find transcendental breakpoints: a Solve root family spelled
  with `I` (`Log[3] + 2 I Pi C[1]`) contributes its real members; an undecided realness
  leaves the integral unevaluated. `Integrate[Abs[Exp[x] - 3], {x, 0, 2}] = -11 + E^2 + 6 Log[3]`.
- A convergence condition is reduced over the reals with each `Re[u]`, `Im[u]` an independent
  real variable, and an undecided phase class converges under decay or pure oscillation:
  `Integrate[Cos[a x]/(1 + x^2), {x, -Infinity, Infinity}]` carries `Im[a] == 0`.
- The King reflection looks for a simpler reflected sum in its exponential normal form;
  Simplify only for an integrand with an opaque kernel.
- `ArcSin[Sin[u]]`, `ArcCsc[Csc[u]]`, `ArcCos[Cos[u]]`, `ArcSec[Sec[u]]`, `ArcTan[Tan[u]]`,
  `ArcCot[Cot[u]]` (u linear in x) integrate to their continuous real antiderivatives, e.g.
  `Integrate[ArcSin[Sin[x]], x] = Sign[Cos[x]] ArcSin[Sin[x]]^2/2 + Pi^2 (1 - Sign[Cos[x]])/8`.
- The transcendental Risch stage declines an integrand whose exponential form exceeds 200000
  leaves (a deep trig nest: `Nest[Sin, x, 30]`).

- Indefinite: over a real variable (Assumptions / `$Assumptions` prove `Element[x, Reals]`),
  `Abs`, `Sign`, `Max`, `Min` of linear arguments integrate through `UnitStep` to the
  continuous real antiderivative (`Integrate[Abs[x], x, Assumptions -> Element[x, Reals]] =
  -x^2/2 + x^2 UnitStep[x]`); over a complex variable they stay unevaluated. (unreleased: c-c9)

## Integrate`ConvergenceCertificate

`Integrate`ConvergenceCertificate[f, {x, a, b}]` proves or refutes the
convergence of `Integrate[f, {x, a, b}]` and returns `True`, `False`, the
convergence condition, or `Undecided`.  It is the shared certificate every
closed-form definite method (SinPowerMonomial, RationalLog, TrigPower,
IntegralRepresentation, MeijerConvolution, the Beta divergence report)
consults before returning a value, because their formulas are analytic
continuations that stay finite where the integral diverges
(`src/calculus/integrate_converge.c`).  It is also the ONE certificate of
Symmetry (the odd value 0), King (a reflection across a pole) and the
Newton-Leibniz divergence test at a pole or an endpoint
(`integrate_conv_point`, the verdict at a single point): there is no second
convergence test.

- **Finite points** (each finite endpoint and each interior singularity --
  the real zeros of the base of a negative or non-integer power, of a `Log`
  argument, the poles of `Tan`/`Sec`/`Cot`/`Csc`, the argument of `BesselY` /
  `BesselK`): the leading order `f ~ C (x - c)^p Log^k`, from the first
  non-vanishing derivative of an analytic factor, the exponent of a power,
  `J_nu ~ z^nu` (`J_{-n} ~ z^n`), `Y_nu, K_nu ~ z^(-|Re nu|)` (`Log` at
  `nu = 0`).  Integrable iff `Re p > -1` (or `p = -1` with `k < -1`).
- **Points with no order** (the essential `0` of `E^(1/x)`, `Sin[1/x]`, a
  head the order analysis does not know, or a bound that decides nothing):
  one-sided limits, each a proof.  `|x - c|^(9/10) f` bounded proves
  absolute integrability; `(x - c) f -> L`, `L` a nonzero number or a directed
  infinity, proves divergence (`E^(1/x) x` diverges at `0` from above and
  converges from below).  At `Infinity` the pair is `x^(11/10) f` bounded and
  `x f -> L`.  An endpoint is approached from inside the interval, an interior
  point from both sides.
- **Singular points the walker cannot place** (a denominator that is not a
  polynomial, `1/(1 - 2 Cos[x])`): the Newton-Leibniz pole detector, which
  also sees poles inside a head's argument (`E^(1/x)`), complete when every
  head is a field operation, a trig ratio, or continuous where its argument
  is finite.
- **Infinity**: `f ~ x^P Log^K W`, with `W` the product of the exponential,
  trig and hyperbolic factors and the Hankel surrogates of the Bessel
  functions (`J ~ Cos[z - nu Pi/2 - Pi/4]`, `Y ~ Sin[...]`, `K ~ E^-z`).
  `TrigToExp[W]` is a sum of `C_j E^(H_j(x))`; terms with the same phase are
  combined (so `J0 J1` has no mean term), and each is decided by the real
  part of its leading coefficient: decay converges, growth diverges, and a
  pure oscillation of phase degree `d` converges iff `Re P < d - 1` (the
  non-oscillating term needs `Re P < -1`).  So `Sin[x]/x` and `E^(I x^2)`
  converge, `Sin[x]^2/x`, `J0(x)^2` and `x E^(I x^2)` do not.
- Undecided comparisons become the condition, reduced under `Assumptions`
  (`E^(-a x)` → `Re[a] > 0`, `E^(-x) BesselJ[nu, x]` → `Re[nu] > -1`,
  `E^(-p x) BesselJ[nu, a x]` → `Re[nu] > -1 && Im[a] < Re[p] && ...`).
  A bound that is not exact (a lower bound for an order, an upper bound for a
  growth) proves convergence but never divergence, so `False` is a proof.
- `"SideConditions" -> c`: conditions known to hold for the integrand's
  representation (`Re[a] > 0` for `(a + x^2)^-r`), used only to locate its
  singular points.
- A method that proves divergence records it; the definite cascade then
  emits `Integrate::idiv` and stops, so `Integrate[x^(a-1) (1-x)^(b-1), {x,
  0, 1}, Assumptions -> a < 0]` is unevaluated in milliseconds (it spent 67 s
  in the later stages before).

## Integrate`IntRationalLogPart

The Lazard-Rioboo-Trager logarithmic-part computation
(Bronstein, *Symbolic Integration I*, p. 51).

- `Integrate`IntRationalLogPart[A/D, x, t]` returns a list of
  `{Q_i(t), S_i(t, x)}` pairs encoding the integral as
  `Σ_i RootSum[Q_i(t)==0, t Log[S_i(t, x)]]`.
- `Integrate`IntRationalLogPart[A/D, x, t, RootSum -> True]` returns
  the symbolic `Sum[RootSum[Function[t, Q_i], Function[t, t Log[S_i]]]]`
  form directly.

The denominator `D` is assumed squarefree; the typical caller is
`Integrate`BronsteinRational` after Hermite reduction.

```mathematica
In[1]:= Integrate`IntRationalLogPart[1/(x^4+1), x, t]
Out[1]= {{1 + 256 t^4, 4 t + x}}

In[2]:= Integrate`IntRationalLogPart[1/((x-1)(x-2)), x, t]
Out[2]= {{1 - t^2, -3/2 - 1/2 t + x}}

In[3]:= Integrate`IntRationalLogPart[1/(x^2+1), x, t, RootSum -> True]
Out[3]= RootSum[Function[t, 1 + 4 t^2], Function[t, t Log[2 t + x]]]
```

## Integrate`CzichowskiLogPart

Czichowski's theorem (Bronstein, *Symbolic Integration I*, Theorem 2.6.1;
Czichowski 1995) as data: the logarithmic part of `∫ A/D dx` read off one
lexicographic Gröbner basis.

- `Integrate`CzichowskiLogPart[A, D, x]` and `[A, D, x, t]` (`t` defaults to
  the symbol `t`), for `A`, `D` polynomials in `x` over Q, `D` squarefree and
  `deg A < deg D`, return an Association:
  - `"Basis"` — the reduced lex (`x > t`) Gröbner basis `{P_1, ..., P_m}` of
    `{D, A - t D'}`, by increasing leading term, each element primitive over Z
    (`GroebnerBasis[{D, A - t D[D, x]}, {x, t}]`, computed natively by the
    FLINT engine);
  - `"Pairs"` — `{Q_i(t), S_i(t, x)}` with `Q_i = content_x(P_i)/content_x(P_(i+1))`
    (primitive over Z) and `S_i = pp_x(P_(i+1))` (monic in `x`), for every `i`
    with `deg Q_i >= 1`;
  - `"LogPart"` — `Sum_i RootSum[Q_i, # Log[S_i(#, x)] &]`, a linear `Q_i`
    written out as `c Log[S_i(c, x)]`;
  - `"Verified"` — `PossibleZeroQ[D[LogPart, x] - A/D]`.
- A common factor of `A` and `D` is cancelled first. Invalid input (a
  coefficient outside Q, `D` not squarefree, `deg A >= deg D`) stays
  unevaluated with ``Integrate`CzichowskiLogPart::args``.
- `Integrate[f, x, Method -> {"BronsteinRational", "LogPart" -> "Czichowski"}]`
  uses the same basis on each partial-fraction piece and never substitutes
  another log-part algorithm (`Integrate::czdec`).
- Attributes: `Protected`.

```
In[1]:= Integrate`CzichowskiLogPart[x^4 - 3 x^2 + 6, x^6 - 5 x^4 + 5 x^2 + 4, x]
Out[1]= <|"Basis" -> {1 + 4 t^2, -4 t - 3 x + 2 t x^2 + x^3},
          "Pairs" -> {{1 + 4 t^2, -4 t - 3 x + 2 t x^2 + x^3}},
          "LogPart" -> RootSum[1 + 4 #1^2 &, Log[-3 x + x^3 - 4 #1 + 2 x^2 #1] #1 &],
          "Verified" -> True|>

(* Czichowski's Example 3.2, corrected: the third basis element has 28 t,
   and the rational logarithm is Log[x^3 + 2 x + 1] *)
In[2]:= Integrate`CzichowskiLogPart[3 x^5 + 6 x^3 + 3 x^2 + 4 x + 3,
          x^6 + 3 x^4 + 2 x^3 + 2 x^2 + 3 x + 1, x]
Out[2]= <|"Basis" -> {1 + 2 t - 3 t^2 - 31 t^3 + 31 t^4,
            -4 - 27 t + 93 t^2 - 62 t^3 - 9 x + 9 t x,
            12 + 28 t - 62 t^2 + 31 t^3 + 18 x + 9 x^3},
          "Pairs" -> {{-1 - 3 t + 31 t^3, 4/9 + 31/9 t - 62/9 t^2 + x},
            {-1 + t, 4/3 + 28/9 t - 62/9 t^2 + 31/9 t^3 + 2 x + x^3}},
          "LogPart" -> Log[1 + 2 x + x^3]
            + RootSum[-1 - 3 #1 + 31 #1^3 &, Log[4/9 + x + 31/9 #1 - 62/9 #1^2] #1 &],
          "Verified" -> True|>

In[3]:= Integrate`CzichowskiLogPart[1, x^3 + x + 1, x, z]["LogPart"]
Out[3]= RootSum[-1 - 3 #1 + 31 #1^3 &, Log[4/9 + x + 31/9 #1 - 62/9 #1^2] #1 &]
```

## Integrate`TranscendentalLogPart

The transcendental (recursive-Risch) Lazard-Rioboo-Trager log part —
the monomial-extension generalisation of `Integrate`IntRationalLogPart`,
consumed by `Integrate`RischTranscendental` for frac-case integrands with
algebraic residues.

- `Integrate`TranscendentalLogPart[a, d, tau, z, Dd, g]` integrates the
  proper, squarefree-denominator fraction `a(tau)/d(tau)` of a
  transcendental monomial `tau` (= `Log[u]` or `E^u`), where `Dd` is the
  monomial derivation `D(d)`, `z` is the residue variable, and `g` is the
  residue-constant gate.  The residues are the roots of
  `Res_tau(a - z Dd, d)`; each squarefree factor with its log argument is
  converted to real `Log + ArcTan` form by Rioboo's `LogToReal`.  The gate
  `g` is either a **symbol** (single-kernel extension over `Q(x)`, residues
  required free of `x`) or a **List of symbols** (a tower proper part,
  residues required free of `x` and every lower tower variable
  `t_0, …, t_{L-1}` — i.e. constants of the whole tower derivation).
  Returns the antiderivative as a function of `tau` (the caller substitutes
  `tau -> kernel`), or unevaluated when the integral is not elementary in
  this form (a residue depending on a gate variable).  When `LogToReal`
  declines (a residue factor of degree ≥ 3), or its precondition fails (a factor
  with a non-real coefficient whose conjugate is not among the factors), the
  log part is `Sum_i RootSum[Q_i(z), z Log[S_i(z, tau)]]` (Bronstein §5.6: the
  residues may be algebraic), with each factor of degree 1 or 2 written out by
  its roots (v0.6593): `Integrate`TranscendentalLogPart[1, 1 + t + t^3, t, z,
  1 + 3 t^2, {u}]` is a RootSum, `[1, I + t, t, z, 1, {u}]` is `Log[I + t]`.
- **Partial log part (Bronstein Thm 5.6.1, the κ_D split).** When the
  residue resultant mixes constant- and non-constant-residue factors
  (`r = r_s · r_n`), the elementary constant-residue logs from `r_s` are
  still returned; the non-constant part `r_n` is reported as an
  unintegrated rational-function remainder. In that case the result is
  `Integrate`PartialLogPart[logs, remainder]` (an inert head), and
  `Integrate`RischTranscendental` surfaces it as
  `logs + Integrate[remainder, x]` — e.g.
  `Integrate[1/(x Log[x]) + 1/(x (Log[x]^2 - x)), x]` returns
  `Log[Log[x]] + Integrate[1/(x (Log[x]^2 - x)), x]` instead of declining
  the whole integral. Surfaced for **both** the primitive (logarithmic) and
  the hyperexponential (exponential) top monomials: the coupled path splits
  the simple part `h = h_s + h_n`, reconciles the constant-residue `h_s`
  through the §5.9 Laurent step (`P = h_s + r - D[L_s]`), and reports the
  non-constant `h_n` as the unintegrated remainder — e.g.
  `∫ E^x/(1+E^(E^x)) + 1/(x+E^(E^x)) dx` returns
  `E^x - Log[1+E^(E^x)] + Integrate[1/(x+E^(E^x)), x]`. Each partial is gated
  by an exact tower-variable diff-back, so a form the κ_D reconstruction cannot
  reconstruct exactly declines rather than shipping a wrong remainder.

```mathematica
(* 1/(x (Log[x]^2+1)): tau = Log[x], D(d) = (1+t)^2 *)
In[1]:= Integrate`TranscendentalLogPart[1, x + x t^2, t, z, 1 + 2 t + t^2, x]
Out[1]= ArcTan[t]
```

## Risch`ElementaryIntegralQ — the elementary-integrability decision

`Risch`ElementaryIntegralQ[f, x]` is the Bronstein decision predicate: it
decides whether `f` has an antiderivative expressible in **elementary** terms
(rational, exp, log, radical, and hence trig / inverse-trig).

- `True` — the recursive Risch integrator exhibits an elementary closed form
  (an existence proof; correct by construction).
- `False` — the decision procedure **proves** none exists, behind an exact
  certificate: the §5.6 residue criterion (Thm 5.6.1(ii): a non-constant
  residue in the simple part), a Chapter-6 Risch differential equation with no
  rational solution (via the complete base-field solver `rde_base` or the
  exact-degree-bound tower ansatz), the §5.8 `Dc ≠ 0` primitive certificate, or
  the **dilogarithm obstruction** in a polynomial-in-`Log` integrand — a
  θ^{≥1}-level residual that integrates to an x-dependent `ArcTan` (from an
  irreducible-quadratic log argument) has no elementary integral, e.g.
  `∫Log(1+x²)/(1+x²)` and hence `∫(3x+1) Log(x²+1)⁵`.
- **unevaluated** (with a `Risch`ElementaryIntegralQ::undec` message) — the
  verdict is outside the single differential-tower field scope (algebraic
  extensions, structures the tower builder rejects).

**Trigonometric integrands.** The `False` side decides trig / inverse-trig
integrands through the **same** Gaussian exponential tower the integrator uses:
the decision exponentializes with `TrigToExp` (and re-exposes any collapsed
`E^(c Log b)` general-power kernels, so `Cos[x Log x]` becomes `x^(±I x)` →
`E^(±I x Log x)`), then reads the residue / Risch-DE certificate off the tower.
So the classic trig special-function integrals now decide `False`: `∫Sin(x)/x`
(SinIntegral), `∫Sin(x²)` (FresnelS), `∫Cos(eˣ)` (CosIntegral), `∫Cos(x·Log x)`.

**The real tangent route (v0.6601, review F8).** A real integrand rational in one
`Tan[u]` and the exp/log kernels (`Sec`, `Cos`, … of `u` through
`Sec[u]^2 = 1 + Tan[u]^2`) is decided first over the hypertangent tower itself,
where the Risch DE runs Bronstein's `δ = 2` boxes (see `Risch`RischDECertified`).
`TrigToExp` would turn `E^Tan[u]` into the exponential of a rational function of
`E^(I u)`, which no tower holds. The route needs exactly one hypertangent level
and no Liouvillian primitive, because two tangents can be dependent; otherwise,
or when it is undecided, the exponential route runs. `∫E^Tan[u]`, `∫E^Tan[u] Tan[u]`
and `∫E^Tan[u]/u` decide `False`. `∫E^Tan[u] Sec[u]^2 = E^Tan[u]` and
`∫D[Cos[u]^2 E^Tan[u]] = E^Tan[u]/(1 + Tan[u]^2)` decide `True`.

**Scope guard — Liouvillian primitives (v0.6603).** No certificate is issued over a
tower that contains a `Erf`/`Erfi`/`Erfc`/`ExpIntegralEi`/`LogIntegral` level. Such a
level is not yet checked for independence: `Erfc = 1 - Erf` and
`LogIntegral[u] = ExpIntegralEi[Log[u]]` went undetected, and
`E^u (Erf[u] + Erfc[u])`, which is `E^u`, was certified non-elementary up to v0.6602.
These integrands are now undecided.

**Liouvillian primitive tops (v0.6621, C completeness campaign steps 3b and 3c).** A
level `θ = Erf[u]`, `Erfi`, `Erfc`, `ExpIntegralEi` or `LogIntegral` (`Dθ = η` in the
field below) is now integrated as a primitive monomial: the canonical split, Hermite
reduction and the residue criterion, as for `Log`. LimitedIntegrate `r = Ds + c η`
cannot read `c` off the lower integral here, because for `c ≠ 0` that integral does not
exist:
- for the `θ^i` coefficients with `i ≥ 1` it is the parametric Risch DE
  (`Risch`ParametricRischDE`'s core) over the field below;
- at `θ^0`, for `η = g τ^k` with `τ` the exponential directly below (Erf, Erfi, Erfc,
  Ei), the `τ^k` term is solved by the parametric Risch DE and the rest is integrated
  separately.

A certificate needs every such level proved a monomial: `∫η` decided non-elementary over
the levels below it, which catches `Erfc` beside `Erf`. `π` (from `D[Erf] =
2 E^(-u^2)/Sqrt[Pi]`) counts as a parameter when the integrand has no logarithm or
trigonometric kernel.

| Integrand | `Risch`ElementaryIntegralQ` |
|---|---|
| `Erf[x]`, `x Erf[x]`, `ExpIntegralEi[x]` | `True` |
| `E^(-x^2) Erf[x]` (`∫ = Sqrt[Pi] Erf[x]^2/4`) | `True` |
| `Erf[x]/x`, `ExpIntegralEi[x]/x` | `False` |
| `E^x ExpIntegralEi[x]`, `Erf[x]^2` (the integral needs `Ei[2 x]`, `Erf[Sqrt[2] x]`) | `False` |
| `E^(-x^2)/Sqrt[Pi]` | `False` (undecided before v0.6621) |
| `Erf[u] Erfc[u]/u` | undecided (`Erfc` is not a monomial over `Erf`) |

At `θ^0` for `θ = LogIntegral[u]` with `τ = Log[u]` directly below (v0.7765), only
the simple pole at `τ = 0` depends on `c`. Its residue must be constant, which pins the
one candidate `c` (Lemma T23.1). If no constant `c` fits, that is a certificate;
otherwise one integration of `r - c η` decides.

| Integrand | `Risch`ElementaryIntegralQ` |
|---|---|
| `LogIntegral[x]`, `x LogIntegral[x]`, `Log[x] LogIntegral[x]` | `False` (undecided before v0.7765) |
| `1/Log[x] + LogIntegral[x]`, `x/Log[x] + LogIntegral[x^2]` | `False` (undecided before v0.7765) |
| `LogIntegral[x]/x`, `(1 + Log[x]) LogIntegral[x]` | `True` |

Still undecided: an exponential with another level between it and `θ`
(`Log[x] Erf[1 + x]`), and a `LogIntegral` whose logarithm is not directly below it.

**Several new logarithms at once (v0.7768, campaign II Phase 1).** The integral of a
coefficient can carry several new logarithms. Each is tested against the tower's
generators, and the ones left over are reduced modulo one another as well: a basis of
the leftovers, independent modulo the tower, is grown one logarithm at a time, and every
other leftover is rewritten through that basis and the tower (Lemma T24.1). So
`Log[1 + 3 E^(2u) + E^(4u)] - 2 Log[1 + E^(2u)]` folds into the level
`Log[1 + G^2]`, `G = E^u/(1 + E^(2u))`, though neither term alone is in the span.
Before, any relation among the leftovers left the step undecided. A basis logarithm
that survives with a nonzero coefficient proves the coefficient's integral is not in
`K + C` (the IntegratePrimitivePolynomial certificate).

**Transcendental constants under Schanuel's conjecture (v0.7769, campaign II Phase 3).**
An integrand with `Log[2]`, `Pi` or `E` beside a logarithm used to stay undecided,
because the decision could create the same constant itself (`Log[-1] = I Pi`, `Log[2 u]
= Log[2] + Log[u]`). Now:
- the logarithms of rational numbers are normalised to primes (`Log[12] = 2 Log[2] +
  Log[3]`, `Log[-3] = Log[3] + I Pi`) and a positive rational content is split off a log
  argument;
- `Pi`, the `Log[p]` and `E^a` (algebraic `a`, linearly independent over Q) are replaced by
  independent parameters, which they are under Schanuel's conjecture (Lemma T25.1);
- the decision runs without letting any constant enter the tower.

A `False` from this route assumes the conjecture. `Log[2] Log[u]/(1 + u)`, `Pi Log[u]/(1 + u)`
and `Log[u]/(u + Log[2])` decide `False`. `EulerGamma`, `Log[Log[2]]` and a power `2^u` stay
undecided.

**Dependent logarithms (v0.6609, C completeness campaign step 8).** Two log
kernels can be dependent: `Log[1 + I x] = Log[x - I] + I Pi/2`,
`Log[-x] = Log[x] + I Pi`, `Log[2 + 2 x] = Log[1 + x] + Log[2]`. The structure
theorem then finds `v'/v` in the rational span of the lower levels. Such a log is
no longer a tower level: it is the exact combination `Σ rⱼ tⱼ + c`, and the tower
is rebuilt without it, so its monomials are independent again and the verdict
stands (before, every verdict over such a tower was demoted to undecided).
- **The constant.** `v^d / Π uⱼ^(d rⱼ) = κ` is a constant, so
  `c = (Log[κ] + 2 Pi I m)/d`. The branch multiple `m` is read off sample points
  and must agree on all of them.
- **Where it holds.** The decision samples the positive reals, so a certificate is
  about the integrand on that open set, which is what a proof needs. The
  integrator also samples negative reals and both half-planes. It eliminates only
  a constant that holds on the whole line (`I Pi/2` above), never a region
  constant (`I Pi` for `Log[-x]`), whose answers would fail the differentiation
  check elsewhere.
- **Constants.** At most one transcendental number (`Pi` or one `Log[2]`) may
  enter the constant field this way, so the constants stay algebraically
  independent. Otherwise the tower stays dependent and the verdict undecided.
- **Examples.** `(Log[1 + I x] - Log[x - I]) Log[x]/(1 + x)` decides `False` (it is
  `(I Pi/2) Log[x]/(1 + x)`); `(Log[-x] - Log[x])/(1 + x)` and
  `(Log[2 + 2 x] - Log[1 + x])/x` decide `True`.

**Scope guard — algebraic functions of x.** An integrand carrying a radical of
`x` (a non-integer rational power of an x-dependent base — `Cos[√x]`, `E^√x`,
`Sin[x^(1/3)]`, `√(Sin x)`), or a `Surd`/`Root` of `x`, is **out of scope** for
the purely-transcendental decision: it is elementary via an *algebraic*
substitution the transcendental algorithm does not perform, so the predicate
stays **unevaluated** (`undec`) rather than emit an unsound `False`. This also
closes a latent unsoundness on `∫E^√x`.

It is sound by construction: a Boolean is returned only behind an exact
certificate, never a bounded-ansatz "gave up." Note the classic non-elementary
integrands, which the integrator *answers* with special functions, decide
`False` — the special-function form is itself the statement that no elementary
antiderivative exists.

```mathematica
In[1]:= Risch`ElementaryIntegralQ[E^x/x, x]        (* ExpIntegralEi *)
Out[1]= False
In[2]:= Risch`ElementaryIntegralQ[E^(x^2), x]      (* Erf *)
Out[2]= False
In[3]:= Risch`ElementaryIntegralQ[1/Log[x], x]     (* LogIntegral — non-constant residue *)
Out[3]= False
In[4]:= Risch`ElementaryIntegralQ[E^x/(1 + E^x), x] (* Log[1+E^x] *)
Out[4]= True
In[5]:= Risch`ElementaryIntegralQ[(3 x + 1) Log[x^2 + 1]^5, x] (* dilog obstruction *)
Out[5]= False
In[6]:= Risch`ElementaryIntegralQ[(x^5 - 1) Log[x^2 - x + 1], x] (* degree-1: elementary *)
Out[6]= True
```

**`Integrate::nonelem` message.** When `Integrate`RischTranscendental[f, x]`
leaves the integral **unevaluated** and the field decision proves it has no
elementary antiderivative, it emits the informational message
`Integrate::nonelem` (Mathematica-style, to stderr). The return value is
unchanged (the integral stays unevaluated); the message only explains *why*.

The message names the **user's** integrand, once. It is emitted only at the
outermost integration (`g_integrate_depth <= 1`), so a sub-integral spawned by
an internal substitution — e.g. `DerivativeDivides`' `u = Log[x]` reaching the
same decision at depth `>= 2` — never surfaces a message naming its internal
recursion variable (`Integrate`DerivativeDivides`u$N`). And a per-command
fail-memo in `builtin_integrate` (keyed on `eval_toplevel_id()`) makes the
evaluator's redundant second cascade pass — the fixed-point loop re-runs the
whole method search once because the integrand's factors reorder under Orderless
on the first step — short-circuit to `NULL`, so the message is not repeated (and
the expensive search runs once). A genuine re-run in a later command re-warns.

`Integrate`ParallelMixedTower` emits the **same** `Integrate::nonelem` message
under the same gating, when its package returns a *rigorous* non-elementarity
certificate — a `{"not elementary", …}` result, corresponding to the paper's
three guarded `NotElementary` exits: a residue outside the constant field, a
proved non-torsion residue divisor, or a verified residue-free holomorphic
remainder that the linear system shows to be non-exact under the exact proved
bounds. Its inconclusive `{"failed", …}` give-ups stay **silent** — for the
parallel method, failure proves nothing about elementarity. So
`Integrate[1/(x Log[x + Sqrt[x^2 + 1]]), x]` warns (the residue `Sqrt[1+x^2]/x`
is non-constant), `Tan[Sqrt[x^2 + 1]]` warns (a non-constant residue at the
hypertangent place at infinity) and, since v0.241, `Exp[x^2]` warns too — the
holomorphic-remainder certificate is no longer gated on the tower carrying a
curve, so a curve-free monomial tower whose ansatz system is inconsistent at
*proved* bounds now certifies. `Sqrt[Log[x]]`, which keeps a guessed bound in
force at every rung of the retry ladder, is the inconclusive case that still
stays silent. A per-cascade de-dup flag ensures that when both
`RischTranscendental` and `ParallelMixedTower` prove the same integrand
non-elementary in the `Automatic` cascade, the message is printed once.

**The message is deferred inside the `Automatic` cascade (v0.241).** A stage that
proves non-elementarity is no longer the last word: `ParallelMixedSpecial` runs
last and routinely *answers* an integrand an earlier stage already proved
non-elementary — `Integrate[Log[x] Sin[x], x]` is proved by
`RischTranscendental` and answered `CosIntegral[x] - Cos[x] Log[x]` three stages
later. Warning and then answering is not incoherent (the answer is indeed not
elementary) but it is noise, so the message is held and printed at the cascade
exit only when nothing answered. The direct qualified-symbol surfaces
(`Integrate`ParallelMixedTower[f, x]` and friends), which run one method with no
cascade to change its mind, still emit it immediately. `Quiet[]` suppresses it
either way.

`Integrate`ParallelMixedSpecial` follows the same rule, on the same boundary: a
`{"not elementary", …}` result warns, and `{"failed", …}` / `{"not in class", …}`
stay silent.  Note that a warning from this stage is not a refusal — it is
frequently accompanied by an *answer*, since a proof of non-elementarity is
exactly the precondition for emitting a special-function kernel.  The stage is
strict about that pairing: it withholds an uncertified special answer rather than
claim one, which is the `{"failed", "special answer found, but the integrand is
not certified non-elementary", …}` status.  At v0.241 that status became rare
rather than routine — the erf / incomplete-Gamma / `Ci`-`Si` families it used to
withhold now certify and are released — and the stage scores 295 of the paper's
312-case corpus against 305 for each of SymPy, Mathematica 14 and Maxima, with no
false certificate.  A tangent generator's surface is folded back out of the
Weierstrass form before it is returned, so `Integrate[Cos[x] Log[x], x]` reads
`Log[x] Sin[x] - SinIntegral[x]` rather than a rational function of `Tan[x/2]`.

### Tracing the algorithm: `Risch`$VerboseLevel` (unreleased: Bronstein/Risch verbose)

`Risch`$VerboseLevel` prints the run of the transcendental Risch algorithm stage by stage, as
`Integrate[f, x, Method -> "RischTranscendental"]`, `Risch`ElementaryIntegralQ`,
`Risch`RischDECertified` and the Automatic cascade's Risch stage run it. The name follows the
algorithm's context: the decision predicate, the Risch DE solvers and the structure-theorem
builtins all live in `Risch``, and `Trager`$VerboseLevel` / `Bronstein`$VerboseLevel` name
their package the same way. (`Integrate`` holds the methods' entry points, not their
internals.) The levels, the format and the cost are Trager's:

- `False` or `0` (the default): nothing is printed. Any value other than `True` or a positive
  integer is off.
- `True` or `1`: one header per stage with its key results and the CPU seconds since the
  previous line: the cascade stage that answers (and a stage that declines after printing
  something, with its lines indented beneath it), the differential tower (each `t_i` with its
  kind -- logarithm, exponential, tangent with its sign, Liouvillian primitive -- its kernel
  and its derivative, the members and dependent logarithms eliminated, and the structure
  theorem's verdict on the independence of the monomials), the canonical representation
  `F = f_p + f_s + f_n`, the field integrator at each level of the tower, Hermite reduction,
  the polynomial part (`IntegratePrimitivePolynomial`) and the Laurent part
  (`IntegrateHyperexponentialPolynomial`), the log part (the Lazard-Rioboo-Trager resultant),
  each Risch differential equation (its equation, the solver: the native FLINT base-field
  solver or the Expr stack, the degree bound, the SPDE case: no cancellation, cancellation,
  `b = 0`, the hypertangent `NoCancel2/3` boxes, and the result), the hypertangent drivers and
  the coupled systems, the trigonometric front end, the special-function outputs (Cherry), the
  verification in the tower variables, the decision (the True side, the tower of the decision,
  the verdict), the certificate where it is raised with the theorem behind it, and the answer
  with the total CPU time. A value longer than 240 characters is cut to its first 200 and its
  leaf count.
- `2`: also every cascade stage tried and declined, the weak normalisation and the normal
  denominator of each Risch DE, every uncertain step of a certification scope (a step whose
  "no" proves nothing: the reason `Risch`RischDECertifiedReason[]` would give), the log-kernel
  ansatz levels of the Cherry routes, and every value in full.

The trace reports the algorithm as it runs, including its repetitions: the integrator first
tries its cascade, and when nothing answers the field decision runs the tower again to read a
certificate. Output is Print-style text on stdout (an opt-in diagnostic, not a message), and
the answer is the same at every level.

**Implementation.** `src/calculus/risch_verbose.{c,h}`. The level is read once per entry into
the algorithm (`rv_enter` at `Integrate`RischTranscendental`, `Risch`ElementaryIntegralQ` and
`Risch`RischDECertified`) into the global `g_rv_level`; every trace site is guarded by
`RV_ON(level)`, a single integer comparison, and formats nothing and allocates nothing while
it is off. `rv_stage` prints a header and label/value pairs (values in InputForm through the
printer), `rv_note` a formatted line, `rv_tower` the tower, `rv_push`/`rv_pop` the depth of
the field integrator's recursion; `RT_STAGE` traces the cascade stages. The level, the depth
and the base indentation are registered with the TimeConstrained unwind registry, so a timeout
inside a traced run leaves nothing raised. The certificate sites (`rt_dec_nonelem_why`) name
the theorem: the residue criterion (Thm 5.6.1(ii)), a Risch DE with no solution over `C(x)` or
over the tower (Ch. 6), `IntegratePrimitivePolynomial`/`LimitedIntegrate` (Sec 5.8), the
hypertangent case (Sec 5.10), the dilogarithm obstruction. It follows the nesting rule of
the methods' shared trace (`MethodVerbose.m`): the effective level is the larger of
`Risch`$VerboseLevel` and the level inherited from an enclosing traced method
(``MethodVerbose`$TraceActive``), and an outermost Risch entry starts one step deeper than that
trace's depth (``MethodVerbose`Private`mvDepth``), both read once per entry. So inside a
Bronstein, Bertrand, GeneralisedGunther or ParallelMixedTower trace the Risch stages print
beneath it without this flag being set.

**`Integrate`$Verbose`.** The older flag `Integrate`$Verbose` (`src/calculus/intrat.c`) is a
developer's call trace of the rational integrator `Integrate`BronsteinRational`: an `IN`/`OUT`
line per helper on stderr, `True`/`False` only, the symbol looked up at every helper call. It
is kept as it is, and this trace does not reuse its helper: the Risch trace needs levels,
elision, CPU times, indentation and an off path of one integer test. The rational base case
`C(x)` appears here as one stage with its result; set `Integrate`$Verbose = True` as well to
see the rational integrator's internals.

The level-1 trace of `Integrate[E^x Log[x] + E^x/x, x, Method -> "RischTranscendental"]`
(`rmR0`, `rmR1` are the tower variables of `E^x` and `Log[x]`):

```
Risch: Integrate`RischTranscendental   [0.000 s]
    integrand = E^x/x + E^x*Log[x]
    x = x
Risch: cascade stage: sum of exponential terms (one Risch DE per kernel)
  Risch: base-field Risch DE over Q(x): native FLINT solver (normal denominator, degree bound, SPDE in fmpq_poly)   [0.001 s]
      f = 1
      g = x^(-1)
      no rational solution (proved)
Risch: cascade stage declined   [0.000 s]
    sum of exponential terms (one Risch DE per kernel)
Risch: cascade stage: recursive tower integration (field integrator, depth >= 2)
  Risch: differential tower (rt_tower_build_min: the structure theorem's independence check)   [0.000 s]
      2 monomials over C(x)
      rmR0 = E^x   (exponential (hyperexponential))
          D rmR0 = rmR0
      rmR1 = Log[x]   (logarithm (primitive))
          D rmR1 = x^(-1)
      structure theorem (Risch`RationalSpan of the D t_i): algebraically independent
  Risch: field integrator over K_1: a primitive (logarithmic) top   [0.000 s]
      F = (rmR0 + rmR0*rmR1*x)/x
      t = Log[x]
    Risch: canonical representation (Sec 3.5): F = f_p + f_s + f_n   [0.000 s]
        f_p (polynomial) = (rmR0 + rmR0*rmR1*x)/x
        f_s (special) = 0
        f_n (normal) = 0
    Risch: field integrator over K_0: a hyperexponential top   [0.000 s]
        F = rmR0
        t = E^x
      Risch: Risch DE for the coefficient of t^1 (t = E^w): D q + 1 w' q = p over K_0   [0.000 s]
          t = rmR0
          w = x
          p = 1
        Risch: base-field Risch DE over Q(x): native FLINT solver (normal denominator, degree bound, SPDE in fmpq_poly)   [0.000 s]
            f = 1
            g = 1
            y = 1
      Risch: Risch DE result   [0.000 s]
          q = 1
      Risch: Laurent polynomial part (IntegrateHyperexponentialPolynomial, Sec 5.9)   [0.000 s]
          integral = rmR0
    Risch: field integrator returns   [0.000 s]
        antiderivative (tower variables) = rmR0
    Risch: field integrator over K_0: a hyperexponential top   [0.000 s]
        F = 0
        t = E^x
      Risch: Laurent polynomial part (IntegrateHyperexponentialPolynomial, Sec 5.9)   [0.000 s]
          integral = 0
    Risch: field integrator returns   [0.000 s]
        antiderivative (tower variables) = 0
    Risch: polynomial part (IntegratePrimitivePolynomial, Sec 5.8)   [0.000 s]
        integral = rmR0*rmR1
  Risch: field integrator returns   [0.000 s]
      antiderivative (tower variables) = rmR0*rmR1
  Risch: verification in the tower variables   [0.000 s]
      D_tower[Q] - F == 0
Risch: cascade stage answered   [0.000 s]
    recursive tower integration (field integrator, depth >= 2)
    antiderivative = E^x*Log[x]
Risch: Integrate`RischTranscendental returns   [0.000 s]
    value = E^x*Log[x]
    total CPU seconds = 0.002
```

A certificate: the end of the level-1 trace of `Integrate[x^x, x, Method -> "RischTranscendental"]`:

```
...
    Risch: Risch DE over the tower (Ch. 6): primitive top   [0.000 s]
        f = 1 + rmR0
        g = 1
        tau = rmR0
    Risch: degree bound (RdeBoundDegreePrim, Sec 6.3)   [0.000 s]
        deg_tau a = 0, deg_tau b = 1, deg_tau c = 0: n = 0
    Risch: SPDE (Sec 6.4)   [0.000 s]
        deg_tau b >= 1: no cancellation (PolyRischDENoCancel, Sec 6.5)
    Risch: certificate raised   [0.000 s]
        the Risch DE over the tower has no solution in K (Ch. 6, rde_tower)
  Risch: Risch DE result   [0.000 s]
      no solution found
Risch: field integrator returns   [0.000 s]
    no elementary integral found
Risch: field decision over the tower   [0.000 s]
    NOT ELEMENTARY: the Risch DE over the tower has no solution in K (Ch. 6, rde_tower)
Risch: not elementary (certificate)   [0.000 s]
    the Risch DE over the tower has no solution in K (Ch. 6, rde_tower)
Risch: Integrate`RischTranscendental returns   [0.000 s]
    value = (no answer)
    total CPU seconds = 0.011
```

At level 2 the same run adds, among others:

```
Risch: Integrate`RischTranscendental   [0.000 s]
    integrand = E^x/x + E^x*Log[x]
    x = x
Risch: cascade stage: tried   [0.000 s]
    rational base case C(x) (Integrate`BronsteinRational)
Risch: cascade stage declined   [0.000 s]
    rational base case C(x) (Integrate`BronsteinRational)
Risch: cascade stage: tried   [0.000 s]
    single logarithm: polynomial part (IntegratePrimitivePolynomial, Sec 5.8)
Risch: cascade stage declined   [0.000 s]
    single logarithm: polynomial part (IntegratePrimitivePolynomial, Sec 5.8)
Risch: cascade stage: tried   [0.000 s]
    single exponential: Laurent polynomial part (Sec 5.9, Risch DE per coefficient)
Risch: cascade stage declined   [0.000 s]
    single exponential: Laurent polynomial part (Sec 5.9, Risch DE per coefficient)
Risch: cascade stage: tried   [0.000 s]
    single kernel: proper part, residue criterion (Rothstein-Trager / LRT, Sec 5.6)
    ...
```

## Trager`, Bronstein` and GeneralisedGoursat`ElementaryIntegralQ — the per-method decisions

`Trager`ElementaryIntegralQ[f, x]`, `Bronstein`ElementaryIntegralQ[f, x]` and
`GeneralisedGoursat`ElementaryIntegralQ[f, x]` are the decision predicates of the three
algebraic integration methods, with the contract of `Risch`ElementaryIntegralQ`:

- `True` — the method returns an elementary antiderivative, which it verifies before
  returning it (Trager and GeneralisedGoursat exactly, Bronstein by `PossibleZeroQ`).
- `False` — the method returns its non-elementarity certificate.
- **unevaluated**, with a `Ctx`ElementaryIntegralQ::undec` message naming the method's
  reason — anything else: an integrand outside the method's class, a branch not
  implemented, an undecided case, a resource bound. A decline is never `False`.

| Predicate | Asks | `False` means |
|---|---|---|
| `Trager`ElementaryIntegralQ` | `Integrate`Trager` (Method -> "Trager") | `{"not elementary", reason}`: a pole at infinity or a nonzero holomorphic part of the Hermite remainder, or a residue divisor of infinite order |
| `Bronstein`ElementaryIntegralQ` | `Integrate`Bronstein` (Method -> "Bronstein") | `{"not elementary", reason}`: the residue and Risch-DE certificates on the Log/Exp tower with one radical (purely algebraic integrands go to Trager, purely transcendental ones to the Risch decision) |
| `GeneralisedGoursat`ElementaryIntegralQ` | `Integrate`GeneralisedGoursat` (Method -> "GeneralisedGoursat") | `{"not elementary", partial, residual}`: `f = D[partial, x] + residual` with `residual` a nonzero Hermite-reduced differential of the second kind, verified by formal differentiation |

Notes:

- **Kauers.** The Trager predicate runs the complete Trager engine, not `TragerKauers`.
- **Parameters.** For Bronstein, a symbol other than `x` is a parameter, so the verdict is
  generic over `Q(parameters)`, as for `Integrate`Bronstein`.
- **Budget.** GeneralisedGoursat runs under `Integrate`$GeneralisedGoursatBudget` (30 s by
  default; `Infinity` removes it). An exhausted budget leaves the call unevaluated.
- **Messages.** The methods' own `Integrate::nonelem` / `Integrate::incomplete` messages stay
  inside: `Check` sees only `::undec`.

Each predicate is a definition in its method's package (`trager/Trager.m`,
`bronstein/Bronstein.m`, `goursat/GeneralisedGoursat.m`). The packages are read lazily, so
a builtin holds the usage (`?Trager`ElementaryIntegralQ` answers in a fresh session) and the
`Protected` attribute. On the first call it reads the package and evaluates the call again.

The three packages export the same short name. A read package's context is visible, so
while only one of them has been read its predicate prints short (`ElementaryIntegralQ`, as
below). Once a second one has been read, the short name would read back as the other
package's predicate, so the call prints with its context (`Trager`ElementaryIntegralQ`).

```mathematica
In[1]:= Trager`ElementaryIntegralQ[x^2/Sqrt[x^2 - 3], x]
Out[1]= True
In[2]:= Trager`ElementaryIntegralQ[x^3/Sqrt[x^6 + 2], x]     (* Chebyshev: not elementary *)
Out[2]= False
In[3]:= Trager`ElementaryIntegralQ[E^x/x, x]                 (* outside Trager's class *)
ElementaryIntegralQ::undec: Cannot decide elementary integrability of E^x/x with respect
to x by Trager's algorithm: implementation incomplete (transcendental function in the
integrand (outside Trager's class; Method -> "Bronstein" takes Log/Exp towers)).
Out[3]= ElementaryIntegralQ[E^x/x, x]
In[4]:= Bronstein`ElementaryIntegralQ[Log[x^2] Sqrt[Log[x]]/x, x]
Out[4]= True
In[5]:= Bronstein`ElementaryIntegralQ[E^(x + Log[x]/2)/x, x] (* E^x/Sqrt[x] *)
Out[5]= False
In[6]:= GeneralisedGoursat`ElementaryIntegralQ[1/(t^3 (t^3 - 1)^(1/3)), t]
Out[6]= True
In[7]:= GeneralisedGoursat`ElementaryIntegralQ[1/(t^2 (t^3 - 1)^(1/3)), t]
Out[7]= False
```

## The Trager` and Bronstein` libraries

Every function of the Trager package (`src/internal/trager/`) and of the Bronstein
package (`src/internal/bronstein/`) is visible in its public context, as the Risch
library's steps are in `Risch``. The public name is the function's name with the first
letter capitalised:
- `Trager`Hnf` is `hnf`, `Trager`GeneralClassNumber` is `generalClassNumber`,
  `Trager`JacReduce` is `jacReduce`;
- `Bronstein`BrIntegrateBody` is `brIntegrateBody`.

So `?Trager`*` and `?Bronstein`*` list the whole library (about 430 and 350 functions),
and every step can be called on its own:

```
In[1]:= Trager`Hnf[Trager`FieldQ[], {{x, 1}, {0, x^2}}, x]
Out[1]= {{x, 1}, {0, x^2}}

In[2]:= Trager`GeneralClassNumber[y^2 - z^3 - z - 1, y, z, 7, 1, 2]   (* #J over GF(49) *)
Out[2]= 55
```

Each public symbol is an alias, created when the package loads (`tragerExportLibrary`,
`src/internal/trager/Common.m`):
- it has the same attributes as the implementation, so a held function stays held;
- the call is passed on unchanged;
- its usage is the function's own, prefixed with the name of the implementation;
- it is Protected;
- it never lets the package's internal failure escape. Inside the package a stage
  throws `Throw[tragerFail[class, reason, info], "TragerFail"]` and the entry point
  catches it. An alias is an entry point too: it returns the failure as
  `Trager`TragerFailure[class, reason, info]` (`Trager`TragerFailQ` tests for one)
  instead of leaving an uncaught `Hold[Throw[...]]`.
- its value holds no private symbol (`tragerPublicForm`): the failure head is
  `Trager`TragerFailure`, a private function inside the value (the body of
  `CurveFromRadicals`' `"toCurve"`) is its public alias, a Module variable held in a
  pure function is its value, and any other private symbol -- the generated variables
  of `ConstPrimitiveElement` (`"t"`) and `TowerData`, the pattern variables of a rule --
  is its twin of the same name in the public context. An alias maps the twins and
  `TragerFailure` back on the way in, so a value passed from one public function to
  another (`TowerReduce[e, TowerData[f, x]]`) reaches the implementation unchanged.
  The order functions (`Trager`TorsionOrder`, `TorsionOrderSpec`, `TorsionOrderWith`,
  `ParamTorsionOrderSpec`, `GeneralTorsionOrder`) answer `Infinity` for a
  NonElementary certificate (the orders modulo two primes disagree, so the divisor has
  infinite order), and `Trager`TorsionScreen[ctx, spec, Infinity]` is `False`.
  Each alias's usage says which.

The implementations stay in the private contexts, where the packages call one another
by their short names. A name that already exists in `System``, `Mathilda`` or the
public context itself (the predicates, `TragerIntegrate`, `BronsteinIntegrate`) is not
exported. Both packages load on first use (`Integrate[..., Method -> "Trager" |
"Bronstein"]`, a predicate, or `LoadModule["trager/Trager.m"]`), and the aliases exist
from then on.

`Names` loads such a package when its pattern names the package's context. Since
`?Trager`*` is `Names` underneath, it lists the whole library even in a fresh session,
where only the C-registered predicate existed before (unreleased: lazy package
contexts). The mechanism is a registry of lazily loaded contexts and their loaders
(`mathilda_lazy_context_register` / `mathilda_lazy_context_touch`, `src/loadmodule.c`):
- `src/calculus/integrate.c` registers `Trager`` and `Bronstein``.
- A re-entrancy guard covers the package's own `Names` calls while it loads.
- A public name merely mentioned before the load (a bare `Trager`Hnf`) still gets its
  alias. Only names that already have definitions or attributes are skipped.

### Public twins of the reductions, and the usages (unreleased)

Three names let a session show the reductions `TragerIntegrate` applies to several and
to nested radicals without another package's context:

- `Trager`KummerSplit[f, x]` writes f, rational in x and flat radicals, as
  `{{M, g, single}, ...}` with f = Sum g M (M a radical monomial, `single` True when M is
  alone in its Kummer class); `None` outside that shape. Option
  `"ReduceExponents" -> True` reduces each radical exponent to [0, 1), the integer part
  going into g, as `TragerIntegrate` does over Q(parameters); default `False`. An
  unknown option is `KummerSplit::optx` and `$Failed`. The twin of
  `KummerRadicals`KummerSplit`.
- `Trager`KummerRationalize[f, x]` clears a radical denominator in the Kummer ring: the
  twin of `KummerRadicals`KummerRationalize`.
- `Trager`UnnestRadicals[f, x]` and `Trager`UnnestRadicals[f, x, u]` give the image of a
  nested-radical integrand under the exact changes of variable of `Unnest``
  (`{g, u, back, own, sameFieldQ}`, the Euler parameter u, back mapping an
  antiderivative in u to one in x), with the user's variable u in the second form. Its
  value holds no `Unnest`Private`` symbol.

`Trager`ElementaryIntegralQ` now has a usage message (its docstring was set in C only).
Every function of `Trager`` has one.

### Presentation switches and diagnostics (unreleased)

For *Symbolic Integration II*, Chapter 15 ("The Form of the Answer"): each step of the
presentation can be turned off alone, and its diagnostics are public. Each switch is a
`Trager`WithTragerOptions` name with a usage in `Trager`TragerOption::usage`.

- `"RealForm" -> False` keeps the complex logarithms and RootSums the construction
  found: no formal real part (`presentReal`), no `I k Log[u]` with |u| constant as an
  ArcTan (`unitLogArcTan`), and no explicit real RootSums or continuity repair
  (`RootSumPresent`PresentRootSums`). The other identities still apply. For
  `(2 + x^2)/((x^2 - 2) Sqrt[x^4 - 5 x^2 + 4])` it gives
  `-I Log[(-I x + Sqrt[4 - 5 x^2 + x^4])/(-2 + x^2)]`, against `-ArcTan[x/Sqrt[4 - 5 x^2 + x^4]]`.
  Before, this took `"RealFormMaxLeaves" -> 0` with `"LogPresentation" -> False`.
- `"ContinuityRepair" -> False` takes the smallest verified real candidate as it is built,
  with no repair and no pinned `UnitStep` cuts. For `x^(1/3)/(1 + x)` that form jumps by
  `Pi Sqrt[3]/2` at x = 2.549; the default is continuous.
- `"EvenQuarticDenest" -> False` writes an even quartic RootSum over Q(params) with the
  nested roots only (Lemma B of TRAGER_PARAMETERS section 24 off).

`LoadModule["trager/Trager.m"]` loads `algebraic/RootSumPresent.m`, and five public twins
read or apply the presentation's passes in `Trager``:
- `Trager`RealJumps[f, F, x]`: the jumps `{{x0, J}, ...}` of F on the real domain of f
  (numeric).
- `Trager`RootSumCandidates[f, F, x]`: the unverified, unrepaired real candidates for F.
- `Trager`StepCertificate[F, x]`: True when every pinned cut of F is proved exact.
- `Trager`ExplicitRoots[p, z]` and `[p, z, v]`: the roots of p in radicals, spelling v. A
  rational binomial `z^k + c` whose roots of -1 need half angles (`z^8 + 3`, `z^12 + 1`) is
  written out (v0.7397); it was None, its roots above the leaf bound.
- `Trager`ContinuityRepair[f, F, x]` (v0.7397): `{G, jumps}`, F with each ArcTan that jumps
  on the real domain of f replaced by the form with the same derivative and the fewest jumps.
- `Trager`TraceRadical[g, {x, y}, q, basis]` and `Trager`Idealizer[g, {x, y}, q, basis]`
  (v0.7397): the q-trace radical of the order spanned by basis on g(x, y) = 0, and its
  idealizer, the steps of the Round 2 integral basis (chapter 5). On y^2 = x^3 the trace
  radical of `{1, y}` is `{x, y}` and the idealizer `{1, y/x}`. A malformed argument is
  `$Failed`.
- `Trager`RealArcTanhForm[f, F, x]` (v0.7338): F with every `ArcTanh[t]` spelled so that it is
  real wherever t and f are real: `ArcTanh[1/t]` when |t| > 1 on every such interval,
  `ArcTanh[2 t/(1 + t^2)]/2` when |t| < 1 on some and > 1 on others; kept only if it verifies.
  The last presentation pass of `TragerIntegrate`. The Automatic `Integrate` applies it to the
  answer of every stage for an integrand with a radical of x, so `Integrate[1/(x Sqrt[x^5 + 1]), x]`
  is `-ArcTanh[2 Sqrt[1 + x^5]/(2 + x^5)]/5`, real on (-1, 0) and on (0, Infinity), where
  ChebychevAlgebraic's `-2/5 ArcTanh[1/Sqrt[1 + x^5]]` was complex on (-1, 0).

### Scoped internal state and the good-prime log (v0.7315)

Some library calls depend on internal state that `TragerIntegrate` sets for the run of an
integration. Three scoping constructs set it from the public context, so a session never
needs a `Trager`Private`` name. Each undoes its change on every exit: a normal return,
`Abort`, `Throw` and a `TimeConstrained` timeout.

- `Trager`WithTragerOptions[{"name" -> value, ...}, expr]` (HoldRest) evaluates `expr`
  with the internal settings read by `Trager`TragerOption` changed, for example
  `"LogDerivativeScreen"`, `"CurveOwnLogand"` and `"ModularPrincipalTest"`.
  `Trager`TragerOptionNames[]` lists the valid names. An unknown name raises
  `WithTragerOptions::unknown`, a malformed list raises `WithTragerOptions::spec`, and
  in both cases the result is `$Failed` with `expr` not evaluated.
- `Trager`WithConstants[{c1, ...}, expr]` (HoldRest) declares algebraic constants other
  than `I`, such as `Sqrt[2]` or `2^(1/3)`, as the constant field Q(c1, ...). Inside
  `expr`, factorisations are over that field, residue fields contain it, and reduction
  modulo p uses a degree-1 prime of it. Example:
  `Trager`TuitmanKLPolynomial[g, y, z, 17, 3]` over Q(Sqrt[2]).
- `Trager`WithParameters[{a, ...}, expr]` (HoldRest) declares symbols as transcendental
  constants (`D a = 0`), so the constant field is Q(a, ...). Example:
  `Trager`ResidueMinimalPolynomial[...]`.

`Trager`$GoodPrimeLog` records the general engine's search for good primes (the torsion
of the residue divisors by reduction modulo primes):
- The default is `None`, which records nothing and costs nothing.
- Set it to `{}`, and every prime the search tries appends `{p, reason}`. The reason is
  `"good"` for a good prime. Otherwise it is why the prime was rejected: `"bound"`,
  `"constant"`, `"residue"`, `"B"`, `"frame"`, `"genus"`, `"split"`, `"degrees"` or
  `"range"`. The radical engine (y^m = G) logs its primes too (v0.7397; the log was empty
  for it): `"frame"` is a prime without a root of G of multiplicity prime to m, where the
  reduced frame cannot be centred.
- `Trager`OrderModP[ctx, b, gp]` with coefficients that are not one integer per residue is
  `Trager`OrderModP::coeffs`, and a divisor of nonzero degree `Trager`OrderModP::degree`;
  both return `$Failed` (they were an internal failure).
- `Trager`TragerOrbitLogTerms` without a `"Ysym"` key takes `Trager`Y`, and the
  four-argument `Trager`TragerIntegrateCurve` names the curve generator `Trager`Y`, not a
  session symbol such as `Y16`.
- The bound of the general engine (`generalCurveGoodQ`, private) is a sufficient condition
  for a good prime: the search also accepts primes at which it is False.
- `Trager`$GoodPrimeRecord` is then the residue-divisor record of the last prime tried.
  It lives on the shifted model x = a + 1/z: its curve record `B` has the variables
  `B["x"] = Trager`z` and `B["y"] = Trager`Y`, and its key `"Back"` maps them to the
  integrand's x and y. Its Unique symbols carry no session counter (`Z`, `t`).

`Trager`$ParamPointLog` records the specialisation searches over Q(params) the same way:
`None` by default; set to `{}`, every candidate point of the parameters appends
`{site, point, reason}` (the torsion order, the trace certificates, the constant point of
Theorems GC and GC'), the reason `"good"` or why the point was rejected. Two more public
twins serve sessions: `Trager`LogRoutes[]` lists the log-part routes (`"Orbit"`,
`"GeneralQBasis"`, `"TraceIntegral"`, ...) of the last outermost integration, and
`Trager`ParamRadicalsImage[f, x]` returns the change of parameters of a radical of a
parameter: `<|"Rules" -> {a -> kappa^2}, "Back" -> {kappa -> Sqrt[a]}, "Integrand" -> f(kappa)|>`.
`Trager`GroebnerLex[polys, vars]` takes the symbols outside vars as parameters when none
are declared (monic over Q(params), coefficients in lowest terms). A public value names the
symbols its call made with Unique without their session counters, and the kappa of
`Trager`UnnestRadicals` is `Trager`kappa`, not a `Global`` symbol. The names are a
session-wide bijection: a symbol keeps the public name it was first given, and a name, once
given, stands for that one symbol. The first residue-field generator of a session is `t`,
the next distinct one `t1`, then `t2`, ...; so a public value passed back to any public
function is exactly the value the implementation made, however many calls came between.

```
In[1]:= Trager`$GoodPrimeLog = {};
        Trager`TragerIntegrateCurve[1/((x - 3) y), {y^2 - x^3 - 1, y}, x];
        Trager`$GoodPrimeLog
Out[1]= {{3, "genus"}, {5, "residue"}, {7, "B"}, {11, "residue"}, {13, "residue"},
         {17, "residue"}, {19, "good"}, {23, "residue"}, {29, "good"}}
```

## The ParallelMixed` library

The parallel (Risch-Norman) integrator over a simple radical in a mixed tower
(`src/internal/mixed/ParallelMixed.m`, item 13 of the Integrate cascade) is also
a library. Its public functions evaluate in a fresh session: each carries a C
autoload stub (`src/calculus/integrate.c`, `builtin_pmt_autoload`) that reads
the package on first use and then steps aside, so `LoadModule["mixed/ParallelMixed.m"]`
is no longer needed. The `KummerRadicals`` functions (`KummerSplit`,
`KummerIntegrate`, `KummerRationalize`, `PowerFreeRoot`) load their own file the
same way, and `Names` on either context loads it first.

| Function | Returns |
|---|---|
| `Tower[gens, derivs, q, m]` | the tower `F(gens)(y)`, `y^m = q`, as an Association |
| `TowerD[T, u]` | the derivation of `T` on an element given by its coordinates |
| `BuildTower[f, x]` | `{T, f on T, back-substitution, y}` |
| `ClassifyPrime[T, p]` | `{branch, eta, delta, special}` (Definition 4.3) |
| `CertifyNonconstant[tau, gens]` | `True` / `False` / `Undecided` (Proposition 9.2(a)) |
| `ParallelIntegrateMixed[f, x]`, `[{f0, f1}, T]` | an antiderivative, `{"not elementary", ...}` or `{"failed", reason, ...}` |
| `ParallelMixedData[f, x]`, `[{f0, f1}, T]` | an Association describing one run |

**Certificates.** `ParallelIntegrateMixed` returns one of four certificate shapes:
`{"not elementary", p, tau}` (Proposition 9.2(a): a residue that is not a
constant; `p = "v_oo"` at the hypertangent place at infinity),
`{"not elementary", "no solution at proved bounds ... (Proposition 9.2(b))", bounds}`,
its variant over a curve `{"not elementary", "holomorphic remainder: ...", bounds}`
(9.2(b′)), and `{"not elementary", "residue divisor not torsion: reduction mod p", ...}`
(Proposition 9.4). A residue divisor that is neither realised nor certified
non-torsion fails with `"torsion divisor not realised (torsion orders are computed
with one place at infinity on elliptic cubic models (order <= 24) and on y^2 = q, deg q
odd (order <= 12), and no non-torsion certificate applies)"`.

**The torsion step in genus >= 2** (v0.7397). On `y^2 = q`, `deg q = 2g + 1 >= 5`, the
residue divisor of the pending places (constant coordinates) is decomposed over a
Q-basis of the residues, and each `D_j = Sum n_P (P - oo)` is realised with Cantor's
reduced divisors carrying their function (`HypSum`): the composition
`D1 + D2 = D3 + div(d)`, the reduction `D = D' + div((y - b)/a')`, a place with
`n < 0` as its conjugate over `g - x0`, and the least multiple `mu <= 12` with `mu D_j`
principal gives the logand `u_j` with `div(u_j) = mu D_j`. The arithmetic is exact over
the field of the coordinates, under 20 CPU seconds. A residue divisor principal only
jointly over several primes is realised now:
`(5 x + 1)/((x^2 - 1) Sqrt[(x + 1)^2 (x - 1)^3 - 1])`, divisor of `(y - i)/(y + i)`, was
"torsion divisor not realised"; the method also finds
`Log[1 + x^2 + Sqrt[x^5 + x + 1]]` itself.

**Options** of `ParallelIntegrateMixed` (and `ParallelMixedData`):
`"SplitSpecials"` (Automatic), `"Bounds"` (None: Algorithm 6), `"SpecialExponent"`
(0), `"StructureTheorem"` (True), `"Verbose"` (False), and

- `"RealForm" -> True | False` (default True). False keeps the logarithmic part of
  the answer as the solve leaves it (complex logarithms of conjugate pairs) instead
  of the Rioboo real form (`LogToReal`). The choice is deterministic; the only
  other way to switch the rewrite off was the CPU-time `$RewriteBudget`. Both forms
  are verified by the same gate.
- `"Prepasses" -> True | False` (default True). False builds the tower on the
  integrand as given, skipping `u = x^k`, the changes of variable for a radical of
  a transcendental kernel, the Kummer split and the Trager consultation below. Used
  to look at the method on the tower itself: `Log[x]/(x Sqrt[1 + Log[x]^2])` is
  otherwise answered by `u = Log[x]` and Trager before any tower is built.

**Trager consulted first.** On an explicit request (`Method -> "ParallelMixedTower"`,
`Integrate`ParallelMixedTower`, or the package functions; never inside the
Automatic cascade, which has already run its Trager stage), a purely algebraic
integrand over Q in one radical `b(x)^(k/m)` is first given to Trager, under 5 CPU
seconds (pre-pass `"TragerConsult"`):

- a certificate with `m >= 3` is returned at once (`"Certificate" -> "Trager"`). The
  method has no non-torsion certificate for `m >= 3`, so its search for the residue
  classes could only end in a decline: `1/((x - 2) (x^2 - 1)^(2/3))` ran past 60 s and
  is now certified in about 0.1 s, and `1/((x^2 - 2)^(1/3) (x^2 - 1))` in 0.3 s instead
  of 10 s;
- a certificate with `m = 2` is not used: the method keeps its own certificates;
- an antiderivative (checked by `PossibleZeroQ`) is not returned either: the method
  keeps its own answers and its own declines. The integral is then known to be
  elementary, so the mod-p non-torsion search (Proposition 9.4), which cannot
  succeed, is skipped. `D[Log[1 + x^2 + Sqrt[x^5 + x + 1]], x]` declines in under 1 s
  instead of 6 s, and the trace says `mod-p non-torsion certificate not sought`.

**`"Verbose" -> True`** prints the research trace (tower, primes, residues,
logands, units, torsion, bounds with their criteria, ansatz). It also marks each
retry rung (`rung: retry with special exponent 1 (guessed bounds, Remark 9.1)`,
`rung: specials split over the algebraic closure`, the conic and cubic model
changes), each pre-pass and whether it answered (`pre-pass: MonomialSubstitution,
image ...`, `pre-pass answered: ...`), and the verification unit
(`verification: D[F, x] = u f with u = 1`). The lines carry no timings.

**`ParallelMixedData[f, x, opts]`** runs the surface entry once, with the same
options, and returns an Association read from the records the run computes. No
re-implementation is involved, and the analysis memo is bypassed for the call, so
it costs one `ParallelIntegrateMixed`. Keys:

| Key | Value |
|---|---|
| `"Tower"` | the tower of the decisive run: `<\|"gens", "derivs" (D of each generator), "q", "m", "y", "back"\|>`; for a changed model `"back"` starts with the model generator's rule (`w1 -> (-1 + Sqrt[1 + x^2])/x`) |
| `"Integrand"` | f on that tower, in the generators and `y` (after the Lemma 3.4 rescaling, `3/u1^2` for `x^(-4/3)`) |
| `"SurfaceTower"`, `"SurfaceIntegrand"` | present when the decisive run is on another model than the tower `BuildTower` built (Lemma 3.4 rescaling, a conic parametrised, the cubic model of a quartic): the built tower and the integrand on it |
| `"Runs"` | present when more than one run analysed the integrand: one Association per run (`"Tower"`, `"Integrand"`, `"Primes"`, … `"Unknowns"`, `"Decisive"`), every record with its own tower |
| `"Primes"` | per prime of the denominator: `"p", "Branch", "Eta", "Delta", "Special", "Valuation"` (v_P(f)), `"Residues"`, with `"ResidueKind"` (places, deep, canonical, residue field, branch) and `"Places"` when computed |
| `"HermiteDenominator"` | the denominator of the rational part from the normal primes |
| `"Logands"` | `"Special"` (candidate special primes, split over Q̄ when that rung ran), `"Residue"` (`{c, u}` realised from the residues), `"RootSum"`, `"Units"` (unit and S′-unit candidates) |
| `"Units"` | `"Fundamental"`, `"SUnits"`, `"Complete"`, `"CompleteBy"` (how the unit set is known complete: one place over infinity, the fundamental unit, `[oo+ - oo-]` of infinite order by Proposition 9.4), `"NonTorsionAtInfinity"` (the primes certifying `[oo+ - oo-]` non-torsion) |
| `"Torsion"` | `"Divisors"` handed to the torsion machinery, `"Orders"` found, `"Realised"`, `"NonTorsion"` certificate |
| `"Bounds"` | `{generator or special prime, bound, criterion}`: `"K1"`…`"K4"` (proved by Proposition 8.11), `"Guess"`, or `"Option"` for the `"Bounds"` option |
| `"Unknowns"` | `"Total", "Coefficients", "UnitLogs", "SpecialLogs", "Equations", "Denominator", "Solved"` |
| `"Rungs"` | the retry ladder: `{rung, status}` pairs |
| `"Prepasses"`, `"Pieces"` | the pre-passes tried (name, image, variable, answered, attempts); one Association per Kummer piece (its integrand, attempts, method, result) |
| `"Result"`, `"Verdict"`, `"Certificate"` | the result; `"Elementary"` / `"NotElementary"` / `"Failed"`; `"NonconstantResidue"` (Part II, Prop. 9.2(a)), `"HolomorphicRemainder"` (9.2(b)), `"ResidueFreeRemainder"` (9.2(b′)), `"NonTorsion"` (9.4), `"Trager"` (a certificate of Trager's algorithm on a piece or an image, or from the `"TragerConsult"` pre-pass) or None |
| `"CertificateReason"` | with a certificate: the hypothesis it used. `"ResidueFreeRemainder"` only when the residual is residue-free at the places over infinity as well (`Sqrt[x^3 + 1]`, and `1/((x - 2) Sqrt[x^3 + 1])` after its torsion logand); `"HolomorphicRemainder"` when the unit set is complete, named in the reason (Chebyshev's `x/Sqrt[x^4 + 10 x^2 - 96 x - 72]`: residues `-+1` at `oo+-`, no unit since `[oo+ - oo-]` has infinite order by Proposition 9.4); `"NonTorsion"` for a residue divisor proved non-torsion |

The keys after a certificate thrown during the analysis (a non-constant residue,
a non-torsion divisor) hold what was computed before it: the primes, without
logands, bounds or ansatz. No value contains a `Private`` symbol or a timing.

```
In[1]:= d = ParallelMixed`ParallelMixedData[Exp[x^2], x];
        {d["Tower"]["gens"], d["Bounds"], d["Unknowns"]["Total"], d["Certificate"]}
Out[1]= {{x, t1}, {{x, 2, "K4"}, {t1, 1, "K2"}, {t1, 0, "K2"}}, 7, "HolomorphicRemainder"}
```

**Generator names.** `BuildTower` names its generators `ParallelMixed`t1, t2, …`
(Log, Exp, Tan), `u1, …` (flattened roots and substitution variables), `w1, …`
(conic parameters), `s1` (the cubic model) and `ParallelMixed`y` (the radical): the
first names that are not in the integrand and have no value, rules or attributes.
Towers, traces, `ParallelMixedData` and failure tuples therefore read the same in
every session (they were `Unique` symbols, `t6`, `t85`, `u87`, numbered by the
session's history). As kernel-package symbols they print short. A bare `t1` or `y`
typed after a run, when no `Global`` symbol of that name exists yet, resolves to
the generator; a value given to it then only moves the tower to the next free name.
RootSum terms in answers use the formal slot (`RootSum[p(#1) &, f(#1) &]`), not a
`Unique` bound variable.

## Integrate`SigmaDecomposition — Cherry 1986 Theorem 4.4

`Integrate`SigmaDecomposition[Phi, {f1, ..., fm}, x]` gives the degree-1
**all-equal restricted Σ-decomposition** of `Phi ∈ K(x)` over the distinct
irreducibles `fi` (Cherry, *The Logarithmic Integral*, SIAM J. Comput. 1986,
Thm 4.4). With the all-equal restriction `g(r) = (r, ..., r)` every term is
`b_i · P^{r_i}` where `P = ∏_j f_j`, so this decides membership `Phi ∈ K[P]`.

- Returns a list of `{b_i, {a_i1, ..., a_im}}` pairs with
  `Phi = Σ_i b_i ∏_j f_j^{a_ij}` and `b_i` constant, or **`$Failed`** when the
  Thm 4.4 termination (multiplicity extraction + the cross-factor consistency
  check + increasing-case degree overshoot) **proves** no such decomposition
  exists. This non-existence certificate is the decision property behind
  `Integrate`LiElementaryQ`.

```mathematica
In[1]:= Integrate`SigmaDecomposition[x^2/2, {x - 1, x + 1}, x]   (* x^2/2 = 1/2 + 1/2 (x^2-1) *)
Out[1]= {{1/2, {0, 0}}, {1/2, {1, 1}}}

In[2]:= Integrate`SigmaDecomposition[x/2, {x - 1, x + 1}, x]     (* odd: no even-power form *)
Out[2]= $Failed
```

## Integrate`LiElementaryQ — the logarithmic-integral decision

`Integrate`LiElementaryQ[f, x]` decides whether `f` has an antiderivative that
is **li-elementary** (elementary functions together with the logarithmic
integral `LogIntegral`):

- **True** — the Cherry 1986 li engine exhibits one (an existence proof);
- **False** — for the pure essential form `A/Log[w]` (`w` squarefree) whose
  reduced function `Φ = A/w'` provably has no Σ-decomposition over the
  irreducible factors of `w` (Thm 5.4 case a → Thm 4.4);
- **unevaluated** — outside the certified single-logarithm scope.

Unlike `Risch`ElementaryIntegralQ`, this counts `LogIntegral` answers as
integrable, so the two predicates deliberately disagree on li integrands.

```mathematica
In[1]:= Integrate`LiElementaryQ[x^3/Log[x^2 - 1], x]   (* = 1/2 li(x^2-1) + 1/2 li((x^2-1)^2) *)
Out[1]= True

In[2]:= Risch`ElementaryIntegralQ[x^3/Log[x^2 - 1], x] (* li is not elementary *)
Out[2]= False

In[3]:= Integrate`LiElementaryQ[x^2/Log[x^2 - 1], x]   (* Cherry Ex 5.2: not li-elementary *)
Out[3]= False
```

## Risch`RischDE — the Risch differential equation (Bronstein Chapter 6)

`Risch`RischDE[f, g, x]` solves the Risch differential equation `D[y] + f y == g`
for a rational `y`, either in the base field `C(x)` or in the transcendental **tower**
`C(x)(t_1..t_n)` inferred from the `Log`/`Exp` kernels of `f` and `g` (the recursive
Chapter-6 stack: normal-denominator reduction → SPDE → polynomial non-cancellation
solve, with the derivation lifted to the tower). Returns `y` (`0` when `g == 0`), or
stays **unevaluated** when no rational solution exists. Coefficients may be Gaussian
(`C(i)(x)`), or carry algebraic constants (`Sqrt[2]`, `Root` objects). A
numeric algebraic quotient in the polynomial solve is brought to `RootReduce` form
(v0.6599): `Risch`RischDE[2 + Sqrt[2], g, u]`, with `y = Sqrt[2] u^2/(1 + u)` as its
solution, used to stay unevaluated. Over algebraic constants, a failed polynomial
solve is an uncertain step for `Risch`RischDECertified` and for the Risch decision,
not a proof.

```
In[1]:= Risch`RischDE[1, x, x]                                   (* y' + y == x *)
Out[1]= -1 + x

In[2]:= Risch`RischDE[2 x, 1, x]                                 (* Erf: no solution *)
Out[2]= Risch`RischDE[2 x, 1, x]

In[3]:= Risch`RischDE[2 Log[x]/x, 2/x - 1/(x Log[x]^2), x]       (* tower: τ = Log[x] *)
Out[3]= 1/Log[x]
```

The intermediate Chapter-6 boxes are exposed for direct testing:
`Risch`SPDE[a, b, c, x, n]` (Rothstein's degree-reducing reduction, §6.4, returns
`{b', c', m, alpha, beta}` or `$Failed`) and `Risch`PolyRischDENoCancel[b, c, x, n]`
(the non-cancellation polynomial solve, §6.5, returns `q` or `$Failed`).

## Risch`RischDECertified — the Risch DE with a proven "no solution"

`Risch`RischDE` stays unevaluated both when no solution exists and when a sub-case
is not implemented, so its "no" cannot back a non-elementary certificate.
`Risch`RischDECertified[f, g, x]` solves the same equation and tells the two
apart:

- `y` is a solution, the same one `Risch`RischDE` finds.
- `"NoSolution"` means no solution exists in `C(x)`, or in the tower of the
  `Log`/`Exp`/`Tan` kernels of `f` and `g`. It is returned only when every decision on
  the path was a theorem of Bronstein, *Symbolic Integration I*, Ch. 6.
- `$Failed` means undecided. `Risch`RischDECertifiedReason[]` names the first
  undecided path.

`Risch`RischDECertified[f, g, x, {k1, ...}]` adds the kernels `k_i` to the tower,
so the solution field is the caller's whole tower. This matters: `y' = 1/x` has no
solution in `Q(x)`, but has `Log[x]` in `Q(x, Log[x])`.

Decided since v0.6546 (completion campaign, Phase 2; derivations in
`docs/notes/bronstein_extensions.tex`, Part A):
- **weak normalization in the tower** (`WeakNormalizer`, Bronstein §6.1): a normal
  simple pole with a positive-integer residue is removed by `q`, and the equation
  is solved for `q y`;
- **the parametric logarithmic derivative** `f = m η + Dz/z` (§7.3), decided
  exactly: the candidate z-factors are the irreducible factors of the
  denominators, and the generators are Q-independent in a valid tower;
- through it, the cancellation cases of `RdeSpecialDenomExp`, of
  `RdeBoundDegreeExp`, and the `deg b = deg a` case of `RdeBoundDegreePrim`;
- the **log-derivative branch of `PolyRischDECancel`**: `q = w ∫ c/w` with
  `w = z θ^m`; when that branch is ruled out, a failed top-down pass is a proof.

Decided since v0.6601 (review F8): **a hypertangent top** `t = Tan[u]`,
`Dt = u' (t^2 + 1)`, with Bronstein's `δ = 2` boxes:
- the special part `t^2 + 1` is stripped from the normal denominator, and
  `RdeSpecialDenomTan` (§6.2) bounds its order. When `b` is a unit at
  `t^2 + 1`, the resonance `-b(i)/a(i) = m (2 u' i) + Dv/v` is decided by the
  parametric logarithmic derivative over `k(i)`, since `Dt` vanishes at `t = i`;
- `RdeBoundDegreeNonLinear` (§6.3): `deg q <= max(0, deg c - max(deg b, deg a + 1))`,
  raised to `-lc(b)/(u' lc(a))` when that is an integer and `deg b = deg a + 1`;
- `PolyRischDENoCancel1/2/3` (§6.5) for `deg b >= 2`, `= 0` and `= 1`. At the one
  resonant degree of NoCancel3 the cancellation equation `PolyRischDECancelTan`
  (§6.6) is solved through `k(i)`: `s = q(i)` solves a Risch DE over `k(i)`, and
  `q = Im(s) t + Re(s) + (t^2 + 1) h`, with `h` given by the same equation two
  degrees lower.

`Risch`RischDECertified[1 + Tan[x]^2, 1 + Tan[x]^2, x]` is `1`, and
`Risch`ElementaryIntegralQ[E^Tan[x], x]` is `False`.

The parametric logarithmic derivative also gained two generator families, each
closing a false `"NoSolution"`:
- over `k(i)`, the irreducibles are factored over `Q(i)`. `-2 I/(1 + x^2)` is
  `D log((x + I)/(x - I))`, which the `Q`-factor `x^2 + 1` does not span. Up to
  v0.6599, `Risch`RischDECertified[2 I/(1 + x^2), g, x]` answered
  `"NoSolution"` for `g = D[y] + 2 I y/(1 + x^2)`, `y = (x - I)/(x + I) Log[x]^2 + Log[x]`;
- a lower tangent's special factor `t_j^2 + 1` has the pole-free logarithmic
  derivative `2 u_j' t_j`, so it can divide `z` without showing in a denominator.

**Algebraic constants (v0.6606).** Over numeric algebraic constants (`Sqrt[2]`,
`2^(1/3)`, `Root` objects), the base-field Risch DE runs in an exact mode:
- coefficients in RootReduce's canonical form;
- exact division, gcd and extended gcd over `Q(α)`;
- its own fraction combination, because `Together` returns a sum uncombined when an
  algebraic constant sits in a denominator;
- the weak normalizer's integer residues found by resultant elimination of the
  constants, with each candidate checked exactly.

`Risch`RischDECertified[Sqrt[3], 1/(1 + Sqrt[2] u), u]` is `"NoSolution"`, and
`y' + Sqrt[3] y = g` with `y = Sqrt[2] u^2/(1 + Sqrt[2] u)` is solved.

The mode needs every coefficient to be a number, and a compositum of degree at most
8. Outside it (a parameter beside the constants, or `Sqrt[2], Sqrt[3], 2^(1/3)`,
degree 12), a "no" is marked uncertain. A tower Risch DE over algebraic constants
also proves nothing yet, because the `k(x)[t]` arithmetic has no exact mode; its
solutions are still found and checked.

Fixed: two false `"NoSolution"`, present up to v0.6605:
- the FLINT fast path answered over `Q` for `Sqrt[2]` coefficients;
- a missed cancellation of `(u - Sqrt[2])^2` against `Sqrt[2] - u` failed the
  normal-denominator guard (`y = Sqrt[3] u^2`, `f = 2/(u - Sqrt[2])`).

**Integrals in the field, decided three ways (v0.6605).** The Risch DE's
side integrals return one of three outcomes:
- an antiderivative in K;
- a proof that there is none;
- undecided.

The side integrals are the limited integration of the degree bound, the
log-derivative branch `q = w ∫ c/w`, and `D H = c`. "None" is proved two ways: the
integrand is certified non-elementary, or its exact antiderivative carries new
logarithms that the structure theorem proves independent of the tower
(Kolchin–Ostrowski then puts it outside `K + C`). With `w = (x - I)/(x + I)`,
`Risch`RischDECertified[2 I/(1 + x^2), 2 w Log[x]/x, x]` is `"NoSolution"`: the
solution would need `Log[x + I]`.

Logarithms the lower-field integrator returns in tower variables (`Log[I + t0]`,
`ArcTan[t0]`), which are the tower's own levels in another form, are folded by the same
test. This decided `D[ArcTan[E^u]^3]` and its relatives.

Still undecided, and so `$Failed`:
- inputs that are not rational in `x` and the kernels;
- a hypertangent top over a coefficient field containing `I`. Bronstein's boxes
  need `t^2 + 1` irreducible, and over `k(i)` it splits into `t - I` and `t + I`,
  whose pole orders are independent (`1/(Tan[x] - I)`). Solutions are still found
  and certified by the identity gate, but `"NoSolution"` is never returned
  (v0.6602);
- a hyperbolic-tangent top (`Tanh`, special part `t^2 - 1`), and a tower of more
  than one tangent (two tangents can be dependent: `Tan[2 x]` is rational in
  `Tan[x]`);
- the `PolyRischDECancelTan` case where the homogeneous equation over `k(i)` has
  a solution;
- a tower whose `Log`/`Exp` monomials are algebraically dependent in a way
  the tower cannot rewrite ("tower: dependent monomials"). Since v0.6599 a
  composite exponential such as `E^(x + x^2)` beside `E^x` and `E^(x^2)` is
  rewritten as `t1 t2` and decided: the RDE `y' + E^x y = E^(x^2) +
  x E^(x + x^2) + 2 x^2 E^(x^2)` gives `y = x E^(x^2)`;
- limited integration against one primitive (`RdeBoundDegreePrim` with
  `deg b = deg a − 1`) when the field integrator's answer has a new logarithm;
- the antidifferentiation branch when the field integrator gives no answer.

```
In[1]:= Risch`RischDECertified[0, 1/x, x]                     (* Log[x] is not in Q(x) *)
Out[1]= "NoSolution"

In[2]:= Risch`RischDECertified[0, 1/x, x, {Log[x]}]
Out[2]= Log[x]

In[3]:= Risch`RischDECertified[0, 1/Log[x], x]                (* li is not elementary *)
Out[3]= "NoSolution"

In[4]:= Risch`RischDECertified[1 + 1/x, Log[x], x]            (* needs Int (1 - x) E^x / x *)
Out[4]= "NoSolution"

In[5]:= Risch`RischDECertified[1/x, 2 Log[x]/x^2, x]          (* cancellation, deg q = dc - da + 1 *)
Out[5]= Log[x]^2/x
```

This is the Risch DE used by the Bronstein integration package
(`src/internal/bronstein/RDE.m`, `BRONSTEIN_PLAN.md`).


**Canonical tower arithmetic (v0.6524).** Every remainder, quotient, tower
derivative and gcd operand over `k(x)[t]` is now canonicalized. Before this, a θ-leading
coefficient in `k` with a root other than `x = 0` (`G = 1 + (1 + x) Log[x]^2`)
left a zero `t²` coefficient unreduced in `D(den)`. The Euclidean gcd then
divided by it, and RdeNormalDenominator reported a **false certified
`"NoSolution"`** for `D b + (DG/(2G)) b = D(1/x) + (DG/(2G))/x`, whose solution
is `1/x`. Through `Integrate\`Bronstein` this was a false "not elementary" on
`((x + 1) Log[1 + x^2]^2 + 1)^(1/3)/x`.

## Risch`ParametricRischDE — the parametric Risch DE (v0.6620)

`Risch`ParametricRischDE[f, {g0, g1, ..., gm}, x]` finds `y` and constants
`c1, ..., cm` with

    D[y] + f y == g0 + c1 g1 + ... + cm gm

(Bronstein, *Symbolic Integration I*, ch. 7). It is the core that LimitedIntegrate
over a Liouvillian primitive top needs (`r = Ds + c η` with `∫η` not in the field),
C completeness campaign step 3a. The field is that of `Risch`RischDECertified`:
`C(x)`, or the tower of the `Log`/`Exp`/`Tan` kernels of `f` and the `g_i`; a general
power `b^w` (`x^x`, `2^x`) is the kernel `E^(w Log[b])`. Optional
4th and 5th arguments add tower kernels `{k1, ...}` and symbolic constants
`{a1, ...}`.

- `{y, {c1, ..., cm}}`: a solution, checked exactly; an undetermined constant is 0.
- `"NoSolution"`: no constants admit a solution (a proof).
- `$Failed`: undecided; `Risch`RischDECertifiedReason[]` names why.

| Input | Result |
|---|---|
| `Risch`ParametricRischDE[0, {1/x, 2/x}, x]` | `{0, {-1/2}}` |
| `Risch`ParametricRischDE[0, {E^x/x, E^x/x^2}, x]` | `{E^x/x, {-1}}` |
| `Risch`ParametricRischDE[0, {E^x Log[x], E^x/x}, x]` | `{E^x Log[x], {1}}` |
| `Risch`ParametricRischDE[0, {Log[x]/x + 1/(x Log[x]), 1/(x Log[x])}, x]` | `{1/2 Log[x]^2, {-1}}` |
| `Risch`ParametricRischDE[0, {1/Log[x], 1/x}, x]` | `"NoSolution"` |
| `Risch`ParametricRischDE[1, {x^x (2 + Log[x])}, x]` | `{x^x, {}}` |
| `Risch`ParametricRischDE[1 + Tan[x]^2, {Tan[x], 1}, x]` | `"NoSolution"` (undecided before v0.7764) |
| `Risch`ParametricRischDE[-2 Tan[x], {Tan[x]^2 + 1, Tan[x]}, x]` | `{x + x Tan[x]^2, {0}}` |

How it works: the ordinary solver runs with the `c_i` as named constants in the
right-hand side. Bounds are taken over all components. A right-hand-side exit drops
its part instead of failing, and the residual of the identity becomes a linear
constraint on the `c_i`, solved at the end. The cancellation case runs a linear
top-down pass. Over a primitive top it adds a fresh unknown for each homogeneous
solution. A hypertangent top (since v0.7764) runs NoCancel2/3 the same way. Its
cancellation case (PolyRischDECancelTan) solves a parametric Risch DE over `k(i)`;
the fresh unknowns of that solve are complex, so each is split into real and
imaginary parts, and so is each constraint it records. Any particular solution
over `k(i)` decides the case (Lemma T22.1). Derivation:
`docs/notes/bronstein_extensions.tex`, §T11 and §T22.

## Risch`LimitedIntegrate — the limited integration problem (v0.7761)

`Risch`LimitedIntegrate[f, {w1, ..., wm}, x]` finds `v` and constants `c1, ..., cm`
with

    f == D[v] + c1 w1 + ... + cm wm

(Bronstein, *Symbolic Integration I*, §7.2). It is the parametric Risch DE
`D[v] + 0 v == f - c1 w1 - ... - cm wm` with `c0 = 1` (p. 249), solved by
`Risch`ParametricRischDE` over the same field, with the same optional kernel and
constant arguments.

- `{v, {c1, ..., cm}}`: a solution, checked exactly. An undetermined constant is 0.
  The solution need not be unique: `v` may absorb a `w_i` that is a derivative in
  the field.
- `"NoSolution"`: no `v` and constants exist (a proof).
- `$Failed`: undecided.

| Input | Result |
|---|---|
| `Risch`LimitedIntegrate[x/Log[x]^2, {x/Log[x]}, x]` | `{-x^2/Log[x], {2}}` ([SI] Example 7.2.2: `∫x/log(x)² = -x²/log(x) + 2 Li(x²)`) |
| `Risch`LimitedIntegrate[1/Log[x], {1/x}, x]` | `"NoSolution"` |
| `Risch`LimitedIntegrate[D[x E^x Log[x], x] + 5 E^x/x, {E^x/x}, x]` | `{E^x x Log[x], {5}}` |
| `Risch`LimitedIntegrate[Log[x], {}, x]` | `{-x + x Log[x], {}}` |
| `Risch`LimitedIntegrate[D[Tan[x]/x, x] + 2 Tan[x], {Tan[x]}, x, {Tan[x]}]` | `{Tan[x]/x, {2}}` (v0.7764) |
| `Risch`LimitedIntegrate[x Tan[x], {Tan[x]}, x, {Tan[x]}]` | `"NoSolution"` (v0.7764) |

**Limited integration inside the Risch DE (campaign II, v0.7761).** The Risch DE's
own limited-integration steps are now this linear problem. Before, they
integrated in the field with the elementary integrator and then tried to fold or
prove independent the new logarithms of the answer, which [SI] p. 245 calls
incomplete. The affected steps:
- the cancellation case with `-b` a logarithmic derivative;
- the antidifferentiation `D H = c` after SPDE;
- `RdeBoundDegreePrim`'s `α = D z + s Dθ`;
- the field integrator's θ^{≥1} coefficients over a logarithm (§5.8).

The cancellation case runs the parametric top-down pass, with a fresh constant for
each homogeneous solution, and solves the residual as linear constraints. The old
route is kept as the fallback when the linear decision is undecided. In the field
integrator the elementary route runs first and the parametric decision only where
it is undecided: run first, the parametric equation cost about 10x on integrands
with symbolic parameters.

## PolynomialQuotientRemainder

Single-pass companion to `PolynomialQuotient` / `PolynomialRemainder`.

- `PolynomialQuotientRemainder[p, q, x]` returns `{Quotient,
  Remainder}` such that `p == Quotient*q + Remainder` and
  `deg(Remainder, x) < deg(q, x)`.
- Accepts an optional `Extension -> alpha` rule (default `None`) for
  division over `Q(alpha)[x]` rather than the rational coefficient
  field.
- Terms of `p` that are not polynomial in `x` (`1/x`, `Sqrt[x]`, `x^2.5`) are
  carried into the remainder unchanged, so `p == Quotient*q + Remainder` still
  holds: `PolynomialQuotientRemainder[1/x + x^2, x + 1, x]` is
  `{-1 + x, 1 + 1/x}`.  A divisor that is not a polynomial in `x` leaves the call
  unevaluated.

```mathematica
In[1]:= PolynomialQuotientRemainder[x^3 + x + 1, x^2 + 1, x]
Out[1]= {x, 1}

In[2]:= PolynomialQuotientRemainder[x^2 - 2, x - Sqrt[2], x, Extension -> Sqrt[2]]
Out[2]= {Sqrt[2] + x, 0}
```

**Wave 5 (2026-11).** `Modulus -> m` accepts a bigint modulus (the classical path).

## SubresultantPolynomialRemainders

Polynomial-remainder chain in `K(coeffs)[x]`, used by the
Lazard-Rioboo-Trager log-part computation in the
`Integrate`` package (Phase 2 of `docs/notes/plans/INTEGRATE_PLAN.md`).

- `SubresultantPolynomialRemainders[a, b, x]` gives the chain
  `{a, b, R_2, R_3, ...}` obtained by iterating pseudo-remainder
  until a constant or zero remainder is reached.

The chain is correct modulo content scaling, which downstream
consumers strip via the `primitive[]` operation; this is the
property the LRT algorithm depends on (it consumes the degree of
each chain element and the primitive part of each, both of which are
content-invariant).

```mathematica
In[1]:= SubresultantPolynomialRemainders[x^4 + 1, 2 x^3, x]
Out[1]= {1 + x^4, 2 x^3, 2}
```

**Wave 5 (2026-11).** `Modulus -> m`: the chain over Z/m (inputs reduced first; the chain stops at its first entry that vanishes mod m).

## Sum

**Stopping** (2027-01-02). A term that evaluates to an in-flight `Throw` or
`Abort[]` ends the enumeration at once (`Reap[Catch[Sum[If[k == 3, Throw[-k],
Sow[k]; k], {k, 6}]]]` is `{-3, {{1, 2}}}`; every later term used to run), and the
enumeration and the compiled machine loop poll for a `TimeConstrained` deadline:
a timed-out `Sum[BesselJ[0.3 + 0.1 k, 1.5 + k], {k, 10^7}]` leaked its collected
terms (12 MB per timeout). `Product` shares both.

**Adversarial review (2026-12-29).** Each item was a wrong value, hang or leak; truths were derived and checked against partial sums / `NSum`.
- **Bilateral sums no stage closes are held**, never `Indeterminate`: `Sum[E^(-k^2), {k, -Infinity, Infinity}]`, `Sum[(-1)^k/(k^2 + 1), ...]`, `Sum[Sinc[k], ...]` (the hypergeometric stage shifted `k -> k - Infinity`).
- **Machine numbers.** A machine geometric ratio is solved symbolically and substituted into the factored (Eulerian) form: `Sum[0.99^k k^10, {k, 0, Infinity}]` is `3.43381...*^28` (was `Indeterminate`). The infinite rational stage declines an inexact summand: `Sum[1/(k^2 + 10.^-20), {k, 1, Infinity}]` is `1.64493...` (was `-5551.1` from the `Coth` form).
- **`Assumptions` decide convergence** without `GenerateConditions`: `Sum[x^k, {k, 0, Infinity}, Assumptions -> x < -1]` is held with `Sum::div`. (Under `Assuming[...]` the held result is re-evaluated outside the assumptions, so that form still closes.)
- **First terms that vanish at integer parameters** (`Binomial[0, j]`) are not read off: `Sum[Binomial[k, j] x^k, {k, 0, Infinity}]` is held (it was 0 at `j = 2`).
- **No `0^(-1 - m)` continuation**: `Sum[Binomial[k, m], {k, m, Infinity}]` and the hockey stick `Sum[Binomial[k, m], {k, m, n}]` are held; a closed form with two bound symbols is verified with the others fixed at small integers.
- **Verification is strict.** A closed form whose finite value disagrees with direct enumeration at any small index, or at integer values of a `Binomial`/`Gamma` parameter, is rejected (a singular edge value stays allowed). A terminating `0^N` is written `KroneckerDelta[N, 0]`: `Sum[Binomial[n, k] Binomial[k, 2] (-1)^k, {k, 0, n}]` is `((n - 1) n KroneckerDelta[0, n - 2])/2`.
- **`GenerateConditions`** excludes a pole on the lattice (`Sum[1/(k + a)^2, {k, 0, Infinity}]` gives `!(Element[a, Integers] && a <= 0)`) and conditions a `-Infinity` lower bound by reflection (`Abs[x] > 1` for `Sum[x^k, {k, -Infinity, 0}]`).
- **Degree >= 5 rational sums** come out as `RootSum[q, -R(#) PolyGamma[0, imin - #]&]` in milliseconds (`Sum[1/(k^5 + 2), {k, 0, Infinity}]` ran for minutes); the hypergeometric stage declines ratios with an irreducible factor of degree >= 3.
- **Leak.** The FLINT `rref` behind symbolic `LinearSolve`/`RowReduce` runs abort-protected and polls the deadline, so a `TimeConstrained` timeout no longer leaks the matrix (15 MB per timeout).
- **Options are validated.** `Options[Sum]` is the reference's six (`Assumptions :> $Assumptions`, `GenerateConditions`, `GeneratedParameters`, `Method`, `Regularization`, `VerifyConvergence`); an unknown option is `Sum::optx` and the sum stays held (`Sum[k, {k, 1, 3}, Foo -> 1]`). A string option name works as the symbol (`"Method" -> "Gosper"`); a list of options is flattened. An unknown `Method` string holds the sum silently, as the reference does.
- **No `$RecursionLimit::reclim`** on `Sum[(-1)^k k! E^k/k^k, {k, 1, Infinity}]` (now just `Sum::div`: Stirling gives `|term| ~ Sqrt[2 Pi k]`) or `Sum[(-1)^k k^k/(k! E^k), ...]` (held). The loop was in `Times`: `-(-E)^k` split into `-(-1)^k E^k` and merged back forever.

**Audit wave 4.** A sum from -Infinity to a finite bound is reflected (`Sum[1/i^2, {i, -Infinity, -1}]` is `Pi^2/6`), and the iterator is shadowed while the symbolic stages run, so a global value of it (`i = 5`) no longer leaks into `Sum[i, {i, n}]`. `DifferenceDelta[f, {i, n}]` and `{i, n, h}` give the n-th forward difference with step h.


**Adversarial review fixes (v0.7556 - v0.7560).** A bilateral sum no stage
closes is held (it was `Indeterminate`, also for `E^(-k^2)`). `Assumptions`
decide convergence without `GenerateConditions`: a series they make divergent
is held with `Sum::div` (`Sum[x^k, {k, 0, Infinity}, Assumptions -> x < -1]`).
`GenerateConditions` excludes lattice poles (`!(Element[a, Integers] && a <= 0)`
for `1/(k + a)^2`) and conditions a `-Infinity` lower bound by reflection. A
machine geometric ratio is solved as a symbol and substituted at the end, and
the infinite rational stage declines inexact summands, so `Sum[0.99^k k^10,
{k, 0, Infinity}]` matches `PolyLog[-10, 0.99]` and `Sum[1/(k^2 + 10.^-20),
{k, 1, Infinity}]` is `1.6449340668482264` (it was `-5551.1`). Closed forms are
verified at every small index and at integer `Binomial`/`Gamma` parameters; a
first term that vanishes for integer parameters (`Binomial[0, j]`) or a
`0^(-1 - m)` continuation is not read off (those sums are held), and a form
wrong only at small `n` gets `KroneckerDelta` corrections.

**Bilateral closed forms, natural starts, poles (2026-12-30).**
- **Bilateral series** (`src/sum/sum_bilateral.c`, tried first for
  `{k, -Infinity, Infinity}`). A rational summand `R = P/Q` with
  `deg Q >= deg P + 2` sums to `-Sum Res[Pi Cot[Pi k] R(k)]` over the roots of
  `Q`; `(-1)^k R(k)` uses `Pi Csc[Pi k]` and needs only `deg Q >= deg P + 1`.
  Roots of quadratic factors use an exact square root of the discriminant, so
  `k^2 + a^2` has the roots `+-I a`. Cubic and quartic factors use radicals;
  higher degrees use a `RootSum`. `Sum[1/(k^2 + a^2), ...]` is
  `Pi Coth[a Pi]/a`, `Sum[(-1)^k/(k^2 + a^2), ...]` is `Pi Csch[a Pi]/a` and
  `Sum[1/(k + a)^2, ...]` is `Pi^2 Csc[a Pi]^2`. An integer root makes one term
  `1/0`, so the sum gives `Sum::div` (`Sum[1/k^2, {k, -Infinity, Infinity}]`).
- **Gaussian summands.** `A B^(k^2) C^k` sums to
  `A EllipticTheta[3, -I Log[C]/2, B]`, which is `EllipticTheta[3, 0, B]` at
  `C = 1` and `EllipticTheta[4, 0, B]` at `C = -1`. So `Sum[q^(k^2), ...]` is
  `EllipticTheta[3, 0, q]` and `Sum[E^(-k^2), ...]` is
  `EllipticTheta[3, 0, 1/E]`.
- **Bilateral conditions.** `GenerateConditions -> True` adds the two halves'
  convergence conditions, plus `NotElement[z, Integers]` for each symbolic pole
  `z` (once per class `+-z + Z`) or `Abs[B] < 1`.
- **Natural start** (review W7). If a first term vanishes at integer values of
  a parameter `p`, the series is summed from its natural start `L = p + c`.
  The answer carries the condition that makes the earlier terms vanish:
  `Sum[Binomial[k, j] x^k, {k, 0, Infinity}]` is
  `ConditionalExpression[(1 - x)^(-1 - j) x^j, Element[j, Integers] && j >= 0]`.
  The condition matters: at `j = 1/2` the series is 2.2732..., not 2. It is
  dropped when `$Assumptions` (or the `Assumptions` option) decides it.
  `Sum[Binomial[n, k] Binomial[k, j], {k, 0, n}]` is
  `2^(n - j) Binomial[n, j]` under the same condition.
- **Hockey stick** (review W8). Gosper's antidifference is contracted
  (`(k - m)/(m + 1) Binomial[k, m]` becomes `Binomial[k, m + 1]`). As a result
  `Sum[Binomial[k, m], {k, 0, n}]` is
  `Binomial[1 + n, 1 + m] - Binomial[0, 1 + m]`, which is exact for every `m`.
  The second term is 0 for integer `m >= 0` and 1 at `m = -1`.
  `Sum[Binomial[k, m], {k, m, n}]` is still held.
- **Poles and odd orders** (review W10). A numeric pole inside an infinite range
  gives `Sum::div` (`Sum[1/(k - 3)^2, {k, 0, Infinity}]`; it was
  `ComplexInfinity`). A finite range still gives `ComplexInfinity`.
  `Sum[1/(k + a)^2, {k, 0, Infinity}]` stays `Zeta[2, a]` without a condition.
  An odd order at an `a` not known to satisfy `Re[a] > 0` is written with
  digammas. The reason: `Zeta[3, a]` and `LerchPhi[-1, 3, a]` sum
  `((k + a)^2)^(-3/2)`, which flips the sign of every term with `k + a < 0`.
  So `Sum[1/(k + a)^3, {k, 0, Infinity}]` is `-PolyGamma[2, a]/2`, which is
  0.0541 at `a = -5/2`; `Zeta[3, -5/2]` is 16.77.
- **`Assuming`** (review S-W5). `Block` (and with it `Assuming`) treats a
  value that mentions none of its symbols as final. Such a value is not
  evaluated again once `$Assumptions` is restored, so
  `Assuming[x > 1, Sum[x^k, {k, 0, Infinity}]]` stays held with `Sum::div`,
  as the `Assumptions` option does. The option in turn is in force as
  `$Assumptions` for the whole evaluation, so
  `Sum[1/k^s, {k, 1, Infinity}, Assumptions -> s > 2]` is `Zeta[s]`, as under
  `Assuming`.

Definite, indefinite and symbolic summation.  Implemented natively in C
under `src/sum/`: a dispatcher (`sum.c`) plus one file per algorithm,
each algorithm also exposed as a context-qualified builtin
(`Sum`Polynomial`, `Sum`Geometric`, `Sum`Gosper`) — mirroring how
`Integrate` exposes `Integrate`BronsteinRational`.  `Sum` is `HoldAll`.

- **The iterator is localised Block-style for all of `Sum`'s work** (issue
  149): the bounds are evaluated first, with any outer value of the index
  visible (`Block[{k = 3}, Sum[k, {k, 1, k}]]` is `6`), and from then on the
  index is unbound for every look at the held body -- the enumeration, the
  compiled loop, the closed-form stages, and the body analyses and
  convergence tests that choose between them. The outer value is restored
  afterwards. Before, only the enumeration and the closed-form dispatch were
  localised, so a recursive definition whose body holds a `Sum` over the same
  index (`bad[x_] := If[Length[x] > 2, Sum[g[x[[m]]] bad[Delete[x, m]], {m,
  Length[x]}], 1]`) emitted `Part::partw` from the inner `Sum`, and
  `Block[{k = 4}, Sum[1/k^2, {k, 1, Infinity}]]` printed `Sum::div`.
- **A finite numeric range of at most 10^6 terms is enumerated** (v0.6055),
  as in the reference: the index takes each value and the body is evaluated
  once per value. A closed form is tried first only for a longer range.
  - **Why it matters.** The closed form evaluates the body at a symbolic
    index, which is wrong for a body that takes the index apart.
    `Sum[Length[Delete[{2, 3, 4}, m]], {m, 1, 3}]` was `9` and is `6`.
  - **Forms.** Ordinary sums come out in the reference's form:
    `Sum[x^i, {i, 0, 5}]` is `1 + x + x^2 + x^3 + x^4 + x^5`.
  - **Single evaluation.** Each term is evaluated exactly once. The compiled
    machine loop's inexactness probe is reused as the first term instead of
    being recomputed.
- **A longer range tries the closed form first, for any exact step.** A
  non-unit step is reindexed, `Sum[f(i), {i, a, b, d}] = Sum[f(a + d j), {j, 0,
  Floor[(b - a)/d]}]`, so `Sum[1/(k + 3/7), {k, 12, 3000000, 2}]` is
  `1/2 (-PolyGamma[0, 87/14] + PolyGamma[0, 21000017/14])` at once. A rational
  summand closes in polygamma values (`Sum`Rational`, finite case below), so
  `Sum[1/(k + 3/7), {k, 12, 3000000}]` is `-PolyGamma[0, 87/7] + PolyGamma[0,
  21000010/7]` in 2 ms; it used to enumerate and never finish.
  - **Inexact terms stay inexact.** The stages see the body at a symbolic
    index, where `N[1/k]` is `1/k`. An exact closed form is rejected when the
    body is inexact at the first index, and the compiled machine loop sums the
    terms: `Sum[N[1/k], {k, 1, 10^7}]` is `16.695311365857272`, as in the
    reference. An inexact closed form (`Sum[1.0 k^2, {k, 1, 10^9}]`) is kept.
- **A summand free of the index** is the same constant `c` in every term.
  Over a range that is not enumerated (symbolic, stepped or infinite at either
  end), a zero `c` gives that zero: `Sum[0, {j, 0, Infinity}]`,
  `Sum[0 j, {j, 0, Infinity}]` and `Sum[0, {j, -Infinity, Infinity}]` are `0`
  (`Sum[0., ...]` is `0.`). Any other `c` over an infinite range is
  `c Infinity`, so the sum is reported with `Sum::div` and held, a symbolic `c`
  included: `Sum[c, {j, 0, Infinity}]` stays unevaluated. A finite symbolic
  range is closed by the stages (`Sum[c, {j, 1, n}]` is `c n`).
- **Exact enumeration is not quadratic.** A `Plus` of 64 or more exact
  rationals sums them as a balanced tree (see `Plus`), so enumerating `n`
  rationals with distinct denominators costs `O(M(S) log n)` instead of
  `O(n S)`, `S` the size of the total. `Sum[1/k, {k, 1, 10^6}]` (enumerated, an
  exact rational of 434,000 digits) takes 2.3 s, and the 3 * 10^6-term sum above
  enumerates in 19 s when forced. A range with no closed form is still
  enumerated, as in the reference, with no cap below `10^8` terms; its cost is
  the honest cost of the answer (`Sum[(-1)^k/k, {k, 1, 10^7}]` is 52 s, where
  the reference gives up at 40 s).

### Forms

- `Sum[f, {i, imax}]` — sum of `f` for `i` from `1` to `imax`.
- `Sum[f, {i, imin, imax}]` — `i` from `imin` to `imax`.
- `Sum[f, {n}]` — `n` copies of `f`, each evaluated separately (v0.6509):
  `Sum[a, {3}]` is `3 a`, `Block[{k = 0}, Sum[k++, {4}]]` is `6`. A real `n` takes
  `Floor[n]` terms (`{Pi}` gives 3, `{2.5}` gives 2, `{n <= 0}` gives `0`). A free
  symbol is the indefinite sum, so `Sum[n^2, {n}]` is `Sum[n^2, n]`. Any other
  `n` (a string, `-n`, a non-real number) gives `Sum::vloc` (`Sum::iterb` for a
  non-real number) and the call stays unevaluated. A bare `Sum[f, 3]` without
  braces stays unevaluated, as in the reference.
- `Sum[f, {i, imin, imax, di}]` — step `di`.
- `Sum[f, {i, {i1, i2, ...}}]` — successive values from an explicit list.
- `Sum[f, {i, ...}, {j, ...}, ...]` — multiple (nested) sums; the
  outermost iterator is given first and inner iterators may appear in
  the bounds of outer ones.
- `Sum[f, i]` — the indefinite sum (antidifference): the `F` with
  `DifferenceDelta[F, i] == f`.

A numeric symbolic bound iterates the lattice up to it, as `Table` does:
`Sum[i, {i, 1, Pi}]` is `6` and `Sum[i, {i, Pi, 2 Pi}]` is `6 + 4 Pi`. The
bound is normalised to the last lattice point first, so the closed-form stage
never sees the raw `Pi` (whose `F(imax + 1) - F(imin)` would be a wrong
answer); `Product` shares the same iterator.

For a finite, unit-step, integer range with a summable body, `Sum` first
tries the closed-form method cascade below — its cost is independent of
the span width, so `Sum[i^2, {i, 1, 100000}]` is as cheap as the
symbolic-bound form rather than 100000 term evaluations.  When no closed
form applies (a non-summable body, e.g. `Sum[Prime[i], {i, 1, 6}]`), or
the body iterates an explicit list, the sum falls back to direct
term-by-term expansion (empty ranges fold to `0`). A long range with a
non-unit exact step is reindexed to a unit step first (above).
Symbolic bounds and the indefinite form go straight to the cascade; if
none applies the `Sum[...]` is returned unevaluated.  The cascade has no
step-aware closed form, so a symbolic (or otherwise non-expandable) range
with a non-unit step — e.g. `Sum[i, {i, 1, n, 2}]` — is returned
unevaluated rather than reduced to the (wrong) unit-step result.
`Method -> "Polynomial" | "Geometric" | "Gosper" | "Rational" | "Euler" |
"Alternating" | "Zeilberger"` forces a single algorithm (strict, no fallback), and now also
takes effect on finite unit-step integer ranges.

**Machine fast path.** When the term-by-term fallback would otherwise evaluate
an *inexact* body once per index — e.g. `Sum[Sin[i^2]*1.0, {i, 1, 10^6}]` —
`Sum` instead compiles the whole summation to a single native
accumulation loop (via the [`Compile`](#compile) engine) and returns the machine
total in one pass (~20× faster here, and much more for cheaper bodies). This is
gated by a one-term probe: it engages **only** when the body evaluates to a
machine number (`Real`, or a `Complex` of reals), so an exact sum stays exact —
`Sum[1/(i^2 + i + 1), {i, 1, 500}]` remains an exact `Rational`,
`Sum[Prime[i], {i, 1, 1000}]` an exact bignum, and an empty range folds to `0`.
Because the compiled loop allocates nothing per term (unlike the interpreter's
term array, capped at `10^8`), it also evaluates large finite ranges that
previously returned unevaluated. Turn it off with `$AutoCompilation = False`
(the interpreter then computes the identical total). Inside `Compile[]`, `Sum`
already lowers to this loop directly.

```mathematica
In[1]:= Sum[i^2, {i, 1, 100}]
Out[1]= 338350
In[2]:= Sum[i^2, {i, 1, n}]
Out[2]= 1/6 n (1 + n) (1 + 2 n)
In[3]:= Sum[f[i, j], {i, 1, 3}, {j, 1, i}]
Out[3]= f[1, 1] + f[2, 1] + f[2, 2] + f[3, 1] + f[3, 2] + f[3, 3]
```

**Poles on the range (v0.6531).** Every closed-form stage sums an analytic
continuation, which cannot see a pole of the summand inside the range. So before
the cascade runs, the integer poles are read off the linear factors of the
summand's denominator. Every integer pole of a rational function is one of these.
With a concrete integer lower bound:
- **A pole the range reaches** (upper bound `Infinity`, or a concrete bound at or
  past it): the term there is evaluated, with its `Power::infy` message, and if it
  is non-finite it is the value of the sum, which is what enumerating the range
  gives.
- **A pole that a symbolic upper bound may or may not reach:** the `Sum` is held.
- **Concrete examples:** `Sum[1/k^2, {k, 0, Infinity}]` and
  `Sum[1/(k - 3)^2, {k, 1, Infinity}]` are `ComplexInfinity`; before this they were
  `Pi^2/6` and `5/4 + Pi^2/6`. `Sum[1/(k (k + 1)), {k, -1, n}]` stays unevaluated;
  it was `-1 - 1/(1 + n)`.
- **Scope:** a pole that depends on a parameter, a symbolic lower bound
  (`Sum[1/k^2, {k, m, Infinity}]`), and a pole the term itself removes are left to
  the stages.

**Convergence (v0.6553).** An infinite sum is classified before any stage runs
(`src/sum/sum_converge.c`), because each stage sums an analytic continuation and
cannot see divergence. Tests, in order:
- **Hypergeometric terms:** an exact term ratio is built factor by factor from
  polynomials, `c^k`, and `Factorial`, `Gamma`, `Binomial` or `Pochhammer` of
  linear arguments. Then the ratio test applies, with Raabe's test on the unit
  circle.
- **Algebraic-log terms** (`k^a`, `Log[P(k)]^m`, `(-1)^k`, and `Sin` or `Cos` of
  a linear argument): the p-test and Bertrand's test, or only the term test when
  the term oscillates.
- **A sum of terms:** decided term by term.

A divergent series gives `Sum::div` and stays unevaluated, as in the reference
(`1/k`, `1`, `(-1)^k`, `1/Sqrt[k]`, `2^k`, `1/(k Log[k])`, `Sin[k]`, `k!`,
`(k + 1)/(k^2 + 3)`). An undecided term, such as a symbolic `x^k` or `k^-s`, is
left to the stages: `Sum[x^k, {k, 0, Infinity}]` is `1/(1 - x)`, as in the
reference. `VerifyConvergence -> False` skips the test.

Two edges of the growth test are undecided rather than guessed: a frequency
that is a multiple of `Pi` (`Sin[Pi k]`, which is `0` at the integers, is not
an oscillation there; `Sum[Sin[Pi k], {k, 1, Infinity}]` was `Sum::div`), and an
order within rounding of a threshold but not on it (`k^-(1 + 10^-13)`, which the
p-test read as the harmonic series). An infinite product whose factor is
`1 + g`, with the growth of `g` readable and decaying, is decided without a
`Limit` (which cannot read `(-1)^k`): `Sum g` convergent and `Sum g^2`
divergent makes it `0` when `Re g^2` is eventually positive and `Sum |g|^3`
converges (`Product[1 + (-1)^k/Sqrt[k], {k, 2, Infinity}]` is `0`).

The conventions the oracle checks follow the reference. A symbolic upper bound
`n` is assumed to lie on the lattice `imin + Integers`: `Product[k, {k, 1/2, n}]`
is `Pochhammer[1/2, 1/2 + n]`. `Sum[f, {c}]`, with `c` the summand's own symbol,
is the indefinite sum in `c`: `Sum[k, {k}]` is `(k - 1) k/2`.

### Sum`Hurwitz

The p-series and its arithmetic-progression shifts, for any non-integer or
symbolic order, first in the `Automatic` cascade:
`Sum[c (a k + b)^-s, {k, k0, Infinity}] = c a^-s Zeta[s, k0 + b/a]` (`Zeta[s]`
when `k0 + b/a = 1`), with `a > 0` and `c`, `a`, `b`, `s` free of `k`. The two
conditions of the identity, `Re s > 1` (absolute convergence; at `Re s <= 1`
the series diverges and `Zeta` is only its continuation) and `Re (k0 + b/a) > 0`
(every base off the negative axis, so the principal powers split), are decided
exactly when they are numeric, under `$Assumptions` otherwise, and an open one is
returned as the condition of a `ConditionalExpression`; a false one declines.
Integer orders stay with `Sum`Rational`.

- `Sum[1/k^(1 + 10^-13), {k, 1, Infinity}]` is `Zeta[10000000000001/10000000000000]`
  (it ran `Factor` on `k^(10^13 + 1)`, with `Factor::lrgexp` and
  `$RecursionLimit`, and did not finish in 60 s); `Sum[1/k^(3/2), ...]` is
  `Zeta[3/2]` (it stayed unevaluated).
- `Sum[1/(2 k + 1)^(1 + 10^-9), {k, 0, Infinity}]` is
  `(1 - 2^(-1 - 10^-9)) Zeta[1 + 10^-9]`; `Sum[1/(3 k + 2)^(5/2), {k, 0, Infinity}]`
  is `Zeta[5/2, 2/3]/(9 Sqrt[3])`.
- `Sum[1/k^s, {k, 1, Infinity}]` is `ConditionalExpression[Zeta[s], Re[s] > 1]`;
  `Assuming[s > 2, Sum[1/k^s, {k, 1, Infinity}]]` is `Zeta[s]`;
  `Sum[1/(k + a)^s, {k, 0, Infinity}]` is
  `ConditionalExpression[Zeta[s, a], Re[s] > 1 && Re[a] > 0]`.
- `Sum[1/k^((10^20 + 1)/10^20), {k, 1, Infinity}]` is `Zeta[1 + 10^-20]`. The
  convergence pre-check read the exact order as the double `1.`, the harmonic
  series, and held it with `Sum::div`; an exact order whose double lies on a
  p-test threshold is now undecided there, and the exact stages decide it.
- A term on a pole of a fractional power is the sum's value:
  `Sum[1/k^(3/2), {k, 0, Infinity}]` is `ComplexInfinity`.

### Sum`Polynomial

Closed-form summation of polynomials via Newton forward differences in
the falling-factorial basis (no Bernoulli numbers).  `Sum`Polynomial[f, i]`
gives the antidifference; `Sum`Polynomial[f, i, imin, imax]` the definite
sum `F(imax+1) - F(imin)`.  The `1/(k+1)!` weights are exact at every degree
(they overflowed a machine integer from `21!` on, so `Sum[i^p, {i, 1, n}]` had
wrong coefficients for `p >= 20` before v0.6530).

```mathematica
In[1]:= Sum[i^3, {i, 1, n}]
Out[1]= 1/4 n^2 (1 + n)^2
In[2]:= Sum[i^2, i]
Out[2]= 1/6 i (-1 + i) (-1 + 2 i)
```

### Sum`Geometric

Summation of `p(i) r^i` with `p` polynomial in `i` and `r` free of `i`
(the ratio of the geometric factors, combined across several such
factors).  A factor is recognised as geometric by the ratio test —
`g(i+1)/g(i)` free of `i` — so every surface form of the same
exponential is caught alike (`r^i`, `r^(-i)`, `(r^i)^(-1)`, `2^(-k)`
held as `(2^k)^(-1)`, `(1/2)^k`, `r^(a i + b)`, …).  The antidifference
has the form `q(i) r^i`; `q` solves `r q(i+1) - q(i) = p(i)` by
undetermined coefficients.

For a finite range the definite sum is `F(imax+1) - F(imin)`.  For an
**infinite** upper limit the sum converges iff `|r| < 1` (a polynomial
times a decaying exponential), in which case the boundary term
`q(n+1) r^(n+1) -> 0` and the sum collapses to `-F(imin)` — an exact
rational.  An undecidable ratio (symbolic `r`) or `|r| >= 1` (including
the divergent `r = -1` edge) is left unevaluated rather than assigned a
false analytic continuation.

```mathematica
In[1]:= Sum[a^i, i]
Out[1]= a^i/(-1 + a)
In[2]:= Sum[q1^i q2^i, i]
Out[2]= (q1 q2)^i/(-1 + q1 q2)
In[3]:= Sum[k^2/2^k, {k, 0, Infinity}]
Out[3]= 6
In[4]:= Sum[k^3/2^k, {k, 0, Infinity}]
Out[4]= 26
```

### Sum`Gosper

Gosper's algorithm for indefinite summation of a hypergeometric term
`t(i)` (one whose ratio `t(i+1)/t(i)` is rational): term-ratio test →
Gosper–Petkovšek normal form (dispersion + gcd peeling) → degree-bounded
key equation `a(i) x(i+1) - b(i-1) x(i) = c(i)` → antidifference
`F = (b(i-1)/c(i)) x(i) t(i)`.  Returns unevaluated when `t` is not a
hypergeometric term or is not Gosper-summable.  **Every antidifference is
certified (v0.6041):** `F = R t` is returned only if
`R(i+1) r(i) - R(i) - 1` is identically 0 (`r` the term ratio), an exact
rational-function check.  The key equation is linear in the ansatz coefficients,
and it is solved as a linear system (every coefficient of `i` set to 0) for those
coefficients **only**, over Q(parameters) (`sum_solve_linear_coeffs`, #150).  It
used to go to `SolveAlways`, which also solves for the summand's parameters. That
turned the problem into a nonlinear Groebner computation (30-60 s for
`Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}]`) and could pin a parameter
(`x -> -1` for `Binomial[3, i] x^i`).  A coefficient with a denominator in a
**bound** symbol (`1/n` for `{i, 0, n}`) declines, because the antidifference must
hold at every integer `n`; a denominator in another parameter is the generic
answer (`Sum[Binomial[k, m], {k, 0, n}]` = `Binomial[n + 1, m + 1] - Binomial[0, m + 1]`).
The solve runs under `Quiet`, so an under-determined system neither prints nor
trips `Check`.  Two summand shapes are rejected
structurally up front, before the term-ratio `Simplify` that can diverge on them:
a fractional power of an `i`-dependent base (e.g. `Sqrt[p(i)]`, irrational term
ratio — this kept nested finite sums like the Thomson-problem repulsion
`Sum[1/Sqrt[(x[i]-x[j])^2+...], {i,1,n-1}, {j,i+1,n}]` from hanging), and an
**opaque indexed accessor** — an undefined symbol `v` applied to an argument that
depends on `i`, as in `v[i]` or `Cos[2 Pi v[i]]`.  The latter has no rational term
ratio and the `Simplify` churns combinatorially on it; the guard made
`Sum[v[i]^2 - 10 Cos[2 Pi v[i]], {i,1,5}]` (the shape an optimiser objective over
`Table[v[i], …]` produces) go from 0.345 s to 0.15 ms, and is behaviour-preserving
— every head Gosper can carry the index through (`Factorial`, `Binomial`, `Gamma`,
`Pochhammer`, …) is a protected builtin, never an opaque accessor.  The short-range
`Sum` cascade applies the same test, enumerating such a finite sum directly.

```mathematica
In[1]:= Sum[k k!, k]
Out[1]= k!
In[2]:= Sum[k k!, {k, 1, n}]
Out[2]= -1 + (1 + n)!
In[3]:= Sum[1/(i (i + 1)), {i, 1, n}]
Out[3]= 1 - 1/(1 + n)
```

### Sum`Hypergeometric

Infinite sums `Sum[t(k), {k, imin, Infinity}]` (concrete integer `imin`)
whose summand is a hypergeometric term — `t(k+1)/t(k)` rational in `k`. Any
`Binomial` in the summand is first expanded to factorials (whose ratios the
simplifier reduces), so binomial terms such as `2^k/Binomial[2k, k]` are
recognised. The reindexed term ratio is factored into monic linear factors over
the rationals;
the numerator roots give the upper parameters, the denominator roots minus the
canonical `(m+1)` factorial factor give the lower parameters, and the
leading-coefficient ratio is the argument `z`. The result
`t(imin) HypergeometricPFQ[{a}, {b}, z]` is reduced to a closed form by
[`HypergeometricPFQ`](special-functions.md) when possible. Summed only in the
convergent regime (`p<=q` for all `z`; `p==q+1` only for numeric `|z|<1`);
divergent series are left unevaluated rather than returned as the analytic
continuation.

**Finite symbolic bound (#150).** `Sum[t(k), {k, imin, imax}]` with symbolic
`imax` is the series when it terminates. The terminating parameter `-M` is matched
against `imax - imin` up to an integer offset `d` (`|d| <= 64`):
- If the range runs past the natural end, the extra terms must vanish identically.
- If it stops short, the missing terms are subtracted.
- If it starts past the summand's natural start (the first index above a run of
  vanishing terms), it is summed from there and the head terms are subtracted.

The closed form is then presented for integer values of the bound symbol
(`sum_tidy.c`):
- Integer-exponent powers merge, so `(1 + p/q)^n q^n` becomes `(p + q)^n`.
- `Gamma` becomes factorials, using Legendre's duplication for `Gamma[m + 1/2]`.
- `A!/(B! C!)` becomes `Binomial[A, B]`.

The closed form is **verified** against direct enumeration at the first six
`n >= 0` with a nonempty range. The last three must agree exactly, and a failure
declines. Kummer's formula for `Sum[(-1)^k Binomial[n, k]^2, {k, 0, n}]`, a Gamma
ratio with poles at every integer, is caught this way.

A closed form for symbolic `n` holds for generic nonnegative integer `n`:
`Sum[Binomial[2 n, 2 k], {k, 0, n}]` is `2^(-1 + 2 n)`, which is wrong only at
`n = 0`. `Sum[(-1)^k Binomial[n, k], {k, 0, n}]` is `0^n`.

```mathematica
In[1]:= Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}]
Out[1]= (p + q)^n
In[2]:= Sum[Binomial[n, k] p^k q^(n - k), {k, 1, n}]
Out[2]= -q^n + (p + q)^n
In[3]:= Sum[k Binomial[n, k] p^k (1 - p)^(n - k), {k, 0, n}]
Out[3]= n p
In[4]:= Sum[Binomial[m, k] Binomial[n, r - k], {k, 0, r}]
Out[4]= Binomial[m + n, r]
```

```mathematica
In[1]:= Sum[z^k/k!, {k, 0, Infinity}]
Out[1]= E^z
In[2]:= Sum[x^k, {k, 0, Infinity}]
Out[2]= 1/(1 - x)
In[3]:= Sum[z^k/(2 k)!, {k, 0, Infinity}]
Out[3]= Cosh[2 Sqrt[1/4 z]]
In[4]:= Sum[2^k/Binomial[2 k, k], {k, 1, Infinity}]
Out[4]= 1 + Pi/2
In[5]:= Sum[1/Binomial[2 k, k], {k, 0, Infinity}]
Out[5]= 4/3 + 2 Pi/(9 Sqrt[3])
```

### Sum`Tail

`Sum`Tail[f, k, imin, imax]` is the last stage tried for a finite symbolic bound `imax`. It
writes the sum as the whole series minus its tail:

    Sum_{k=imin}^{imax} t(k) = Sum_{k=imin}^{Infinity} t(k) - t(imax + 1) pFq(...)

This identity is exact whenever the series converges. The tail of a hypergeometric term is
read off from the symbolic lower bound `imax + 1`, like any infinite series. On `|z| = 1` it is
kept only when convergence is proved from a numeric growth exponent. Where `FunctionExpand`
reduces the tail's pFq (`1F1(1; b; z)` gives an incomplete `Gamma`, an alternating rational
term gives `PolyGamma`), the reduced form is used unless it is more than half as large again.
The infinite sum must be a finite closed form with no `Sum` or `pFq` in it, and each result is
checked against direct summation at small integer bounds.

```
In[1]:= Sum[1/n!, {n, 0, k}]
Out[1]= (E Gamma[1 + k, 1])/Factorial[k]
In[2]:= Sum[(-1)^n/(2 n + 1), {n, 0, k}]
Out[2]= 1/4 (Pi + (-1)^k (-PolyGamma[0, 1/4 (3 + 2 k)] + PolyGamma[0, 1/4 (5 + 2 k)]))
In[3]:= Sum[1/n!^2, {n, 0, k}]
Out[3]= BesselI[0, 2] - HypergeometricPFQ[{1}, {2 + k, 2 + k}, 1]/Factorial[1 + k]^2
```

`Sum`Hypergeometric` now presents a pFq that `FunctionExpand` reduces in its reduced form, so
`Sum[1/n!^2, {n, 0, Infinity}]` is `BesselI[0, 2]`. A bilateral series that no stage closes,
or that a stage misread as `Indeterminate`, is `f(0)` plus its two halves from 1. The value is
kept only when both halves converge, so `Sum[1/(n^2 + 1), {n, -Infinity, Infinity}]` is
`Pi Coth[Pi]`.

### Sum`Zeilberger

Definite sums `Sum[F(n, k), {k, l, u(n)}]` to a symbolic bound. Here `n` is the
single symbol of the bounds, `u(n) = s n + beta`, a lower bound affine in `n` is
shifted to a constant, and `F` is a hypergeometric term in both `n` and `k`. The
stage is the decision method for a closed form that is a linear combination of
hypergeometric terms in `n` (Petkovsek–Wilf–Zeilberger, *A = B*, ch. 6 and 8):

1. **Creative telescoping.** For `J = 1 .. 3` it looks for
   `Sum_j a_j(n) F(n+j, k) = G(n, k+1) - G(n, k)` with `G = R F`. It runs Gosper's
   algorithm with the `a_j` as unknowns, solves the linear key equation over
   Q(n, params) with `a_J = 1`, and checks the certificate as a rational identity.
2. **The recurrence** `Sum_j a_j S(n+j) = G(n, u+1) - G(n, l) + (terms past u)`.
   Each boundary value's rational factor is reduced before substitution, so a
   natural boundary cancels `0 * oo`. A hypergeometric right side costs one more
   order.
3. **Hyper.** It finds the hypergeometric solutions
   `C(n) Z^n Prod Gamma(n + alpha)/Prod Gamma(n + beta)` from the monic linear
   divisors of the end coefficients, a rational `Z`, and a polynomial `C` of
   bounded degree.
4. **Initial values.** The combination of solutions is fitted to direct
   enumeration and checked on a window past the integer roots of the leading
   coefficient. Agreement on `J` consecutive values proves the identity for all
   larger `n`. The result is presented like `Sum`Hypergeometric`'s and
   spot-checked from `n = 0`.

The cascade tries the stage after `Sum`Hypergeometric` when that stage declines
or leaves a pFq. A sum without such a closed form stays unevaluated, never a
wrong answer: Franel's `Sum[Binomial[n, k]^3, {k, 0, n}]` (its recurrence has no
hypergeometric solution over Q), `Sum[k!, {k, 0, n}]`, and
`Sum[1/Binomial[n, k], {k, 0, n}]`.

```mathematica
In[1]:= Sum[Binomial[n, k]/(k + 1), {k, 0, n}]
Out[1]= (-1 + 2^(1 + n))/(1 + n)
In[2]:= Sum[Binomial[n + k, k]/2^k, {k, 0, n}]
Out[2]= 2^n
In[3]:= Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}, Method -> "Zeilberger"]
Out[3]= (p + q)^n
```

### Sum`Rational

Infinite sums `Sum[p(i)/q(i), {i, imin, Infinity}]` (concrete integer `imin`)
of a rational function of the index, in the convergent regime
`deg q >= deg p + 2`. Decompose into linear partial fractions over the
denominator's splitting field and sum each pole term `c/(i-rho)^k` with the
master identity (`n = i - rho`):

- `k >= 2`: `Zeta[k, imin - rho]` (a Hurwitz Zeta; reduces `1/i^s` to `Zeta[s]`,
  even `s` to powers of `Pi`). For an odd `k` at an `imin - rho` not known to
  have a positive real part it is `-PolyGamma[k - 1, imin - rho]/(k - 1)!`
  instead, because `Zeta[k, a]` reads `((i + a)^2)^(-k/2)` there.
- `k == 1`: `-c (PolyGamma[0, imin - rho] + EulerGamma)` (individually divergent,
  but the residues sum to zero so the combination converges).

Rational poles are found by `Apart[f, i]` over the rationals. An irreducible
quadratic factor with **complex-conjugate** roots (`disc < 0`) is handled in
real partial-fraction form: its constant-numerator (symmetric) part collapses to
`Coth`, while its linear-numerator (antisymmetric) part is the conjugate digamma
sum. A factor with **real radical** roots (`disc >= 0`) is split over the
auto-detected field extension (`Apart[f, i, Extension -> {I, Sqrt[...], ...}]`),
giving `PolyGamma` at radical/complex arguments. A pole at a **rational**
`rho` leaves digamma at a rational point; the sum's answer closes it by Gauss's
digamma theorem wherever the theorem's trig values are radicals (denominators 2,
3, 4, 5, 6, 10, 12, ...): `Sum[1/(k (2 k + 1)), {k, 1, Infinity}]` is
`2 - Log[4]`, `Sum[1/(k (3 k + 1)), ...]` is `3 - Pi/(2 Sqrt[3]) - 3/2 Log[3]`;
`Sum[1/(k (7 k + 1)), ...]` keeps `EulerGamma + PolyGamma[0, 8/7]`. The same
reduction applies to every definite closed form (finite and symbolic ranges:
`Sum[1/(2 k + 1), {k, 0, n}]` is `1/2 (EulerGamma + Log[4] + PolyGamma[0, 3/2 + n])`).
Symbolic-coefficient
denominators and indefinite rational sums are out of scope (left
unevaluated). Dispatched in the `Automatic` cascade ahead of
`Sum`Hypergeometric`; `Method -> "Rational"` forces it.

**Finite ranges** (exact integer `imin`, `imax`; no convergence condition).
Each pole term telescopes through `PolyGamma[m, x + 1] - PolyGamma[m, x] =
(-1)^m m!/x^(m+1)`, with `A = imin - rho`, `B = imax + 1 - rho`:

- `k == 1`: `c (PolyGamma[0, B] - PolyGamma[0, A])`;
- `k >= 2`: `c (-1)^k/(k-1)! (PolyGamma[k-1, A] - PolyGamma[k-1, B])`;
- the polynomial part goes to `Sum`Polynomial`;
- complex or radical poles (`k^2 + 1`, `k^2 - 2`) are split over the extension
  field, giving `PolyGamma` at algebraic arguments;
- a simple pole at an irreducible factor `q` whose roots are only `Root`
  objects (`k^3 + k + 1`) gives `RootSum[q, R(#) PolyGamma[0, B - #] &] -
  RootSum[q, R(#) PolyGamma[0, A - #] &]`, where the residue `R = A/q'` is
  reduced mod `q` with `PolynomialExtendedGCD`.

These are the reference's forms. At a small positive integer the `PolyGamma`
evaluates to its harmonic rational, so `Sum[1/k, {k, 1, 10^7}]` is
`EulerGamma + PolyGamma[0, 10000001]` (the reference expands it to an exact
rational in 49 s). The stage declines when the summand has a pole on an index of
the range, on an inexact summand, and on symbolic finite bounds. `Sum` calls the
cascade before enumerating only for a range of more than `10^6` terms.

```mathematica
In[1]:= Sum[1/(k + 3/7), {k, 12, 3000000}]
Out[1]= -PolyGamma[0, 87/7] + PolyGamma[0, 21000010/7]
In[2]:= Sum[1/k^3, {k, 1, 10^7}]
Out[2]= 1/2 (-PolyGamma[2, 1] + PolyGamma[2, 10000001])
In[3]:= Sum[1/(k^3 + k + 1), {k, 1, 10^7}]
Out[3]= -RootSum[1 + #1 + #1^3 &, (4/31 - 9/31 #1 + 6/31 #1^2) PolyGamma[0, 1 - #1] &] + RootSum[1 + #1 + #1^3 &, (4/31 - 9/31 #1 + 6/31 #1^2) PolyGamma[0, 10000001 - #1] &]
```

```mathematica
In[1]:= Sum[1/i^2, {i, 1, Infinity}]
Out[1]= 1/6 Pi^2
In[2]:= Sum[1/(i^2 (i^2 + 1)), {i, 1, Infinity}]
Out[2]= 1/6 (3 + Pi^2 - 3 Pi Coth[Pi])
In[3]:= Sum[1/(i (i^2 + 1)), {i, 1, Infinity}]
Out[3]= 1/2 (2 EulerGamma + PolyGamma[0, 1 - I] + PolyGamma[0, 1 + I])
```

### Sum`Alternating

Infinite **alternating rational sums** `Sum[sigma (-1)^k R(k), {k, imin,
Infinity}]` (concrete integer `imin`, `R` rational). The sign factor is
recognised in any form `(-1)^(a k + b)` (`a` odd), with `sigma = (-1)^b`. `R` is
partial-fractioned over the rationals; each linear pole term `c0/(b1 k + b0)^m`
contributes `c0 b1^{-m} (-1)^imin LerchPhi[-1, m, imin - rho]` (`rho = -b0/b1`),
since `Sum_{k>=imin} (-1)^k/(k+a)^m = (-1)^imin LerchPhi[-1, m, imin+a]`. The
Lerch transcendent `Phi(-1, m, .)` reduces to elementary constants — `Log[2]`
and `Pi` at `m = 1` (digamma / Gauss digamma), and `Catalan` / rational·`Pi^m`
at half-integer arguments (Dirichlet beta). Convergence requires `deg q >= deg p
+ 1`. Irreducible-quadratic (complex) poles, radical poles, and divergent inputs
are out of scope and left unevaluated. Dispatched in the `Automatic` cascade
ahead of `Sum`Rational` (so the `(-1)^k` is peeled first); `Method ->
"Alternating"` forces it.

```mathematica
In[1]:= Sum[(-1)^(k + 1)/k, {k, 1, Infinity}]
Out[1]= Log[2]
In[2]:= Sum[(-1)^k/(2 k + 1), {k, 1, Infinity}]
Out[2]= 1/4 (-4 + Pi)
In[3]:= Sum[(-1)^k/(2 k + 1)^2, {k, 0, Infinity}]
Out[3]= Catalan
```

### Sum`Euler

Infinite **linear Euler sums** `Sum[HarmonicNumber[k, p]/k^q, {k, 1, Infinity}]`
(and the order-1 form `HarmonicNumber[k]`), times an optional constant, reduced
to Riemann zeta values. Writing `sigma_h(p, q) = Sum_{k>=1} H_k^{(p)}/k^q`
(converges for `q >= 2`):

- **order 1** (`p = 1`), Euler's formula for any `q >= 2`:
  `Sum H_k/k^q = (1 + q/2) Zeta[q+1] - (1/2) Sum_{j=1}^{q-2} Zeta[j+1] Zeta[q-j]`.
- **diagonal** (`p = q`), from the reflection `sigma_h(p,q) + sigma_h(q,p) =
  Zeta[p] Zeta[q] + Zeta[p+q]`: `Sum H_k^{(p)}/k^p = (Zeta[p]^2 + Zeta[2p])/2`.
- **non-diagonal, odd weight** (`p != q`, `p, q >= 2`, `p + q` odd), via the
  double-zeta reduction `sigma_h(p,q) = Z(q,p) + Zeta[p+q]` with the
  Borwein–Borwein–Girgensohn closed form for `Z(s,t)` (odd `s`), and the
  reflection for even outer `q`. E.g. `Sum H_k^{(2)}/k^3 = 3 Zeta[2] Zeta[3] -
  9/2 Zeta[5]`. Even weight has no zeta reduction and stays unevaluated.
- **quadratic** `Sum H_k^2/k^q` for `q = 2..5` (weight `<= 7`), from the rigorous
  per-weight reduction: `q=2 -> 17/4 Zeta[4]`, `q=3 -> 7/2 Zeta[5] -
  Zeta[2] Zeta[3]`, etc. At weight 8 (`q >= 6`) an irreducible multiple zeta
  value appears and the sum stays unevaluated.

Even zeta values collapse to powers of `Pi` automatically. Higher nonlinear
sums, divergent `q < 1`, and finite/indefinite forms are out of scope and left
unevaluated (never a fabricated value). Dispatched in the `Automatic` cascade
after `Sum`Rational` and before `Sum`Hypergeometric`; `Method -> "Euler"` forces
it.

```mathematica
In[1]:= Sum[HarmonicNumber[k]/k^2, {k, 1, Infinity}]
Out[1]= 2 Zeta[3]
In[2]:= Sum[HarmonicNumber[k, 2]/k^3, {k, 1, Infinity}]
Out[2]= 3 Zeta[2] Zeta[3] - 9/2 Zeta[5]
In[3]:= Sum[HarmonicNumber[k]^2/k^2, {k, 1, Infinity}]
Out[3]= 17 Pi^4/360
```

### Sum`Trigonometric

Infinite **Fourier-type sums** `Sum[T(k)/k^s, {k, imin, Infinity}]` where `T(k)`
is a trigonometric polynomial in `k` (products/powers of `Sin`/`Cos` of
arguments linear in `k`) and `s` is a positive integer. `T` is linearised with
`TrigReduce` into single-angle terms `c_j {Sin|Cos}[a_j k + phi_j]`, each mapped
via `Sum_{k>=1} Sin[a k]/k^s = Im PolyLog[s, e^{i a}]` and `Sum Cos[a k]/k^s =
Re PolyLog[s, e^{i a}]`; constant terms give `c Zeta[s]` (for `s >= 2`). At
`s = 1` with no phase and numeric `0 < a < 2 Pi` the result collapses to
elementary form `Sum Sin[a k]/k = (Pi - a)/2`, `Sum Cos[a k]/k = -Log[2
Sin[a/2]]`. For `s >= 2` (or a phase / symbolic / out-of-range coefficient) the
`Im`/`Re` of a `PolyLog` is returned, exactly as Wolfram leaves it. A divergent
DC term (`s = 1`) leaves the sum unevaluated. Dispatched after `Sum`Alternating`;
`Method -> "Trigonometric"` forces it.

```mathematica
In[1]:= Sum[Sin[k]/k, {k, 1, Infinity}]
Out[1]= 1/2 (-1 + Pi)
In[2]:= Sum[Cos[k]/k, {k, 1, Infinity}]
Out[2]= -(Log[2] + Log[Sin[1/2]])
In[3]:= Sum[Sin[k]/k^2, {k, 1, Infinity}]
Out[3]= Im[PolyLog[2, E^I]]
```

### Sum`Periodic

Infinite sums `Sum[f, {n, imin, Infinity}]` with a **periodic coefficient**:
the index enters through periodic atoms -- `Mod[P(n), q (, d)]` (`P` a
polynomial with rational coefficients), `JacobiSymbol[P(n), q]` (`q` odd),
`DirichletCharacter[q, j, P(n)]`, and `c^E(n)` or `Sin`/`Cos`/`Tan`/...`[E(n)]`
whose phase in turns (`Log[c] E/(2 Pi I)`, `E/(2 Pi)`) is a rational polynomial
-- when the phase is nonlinear (`(-1)^(n (n + 1)/2)`) or the atom sits inside
another function -- and a smooth remainder.  With `m` the least common period
of the atoms (each atom's period proved -- `q D^deg P` for a polynomial `P`
taken modulo `q`, `q = 1` for a phase -- reduced to the least one by exact values
over a period, and checked on three periods), the series is split by residue
class `n = imin + m j + r`, every atom fixed at its value on the class:

- **Hurwitz form.** When every term of every class is `c (a j + b)^-s`, terms of
  one order are summed together as `Σ c a^-s Zeta[s, b/a]`, valid for
  `Re s > 1` and, when the leading coefficient `Σ c a^-s` vanishes, for
  `Re s > 0` (the combination is entire and the convergent series continues
  it).  At `s = 1` the poles cancel and the value is the regularised
  `Σ c a^-1 (-PolyGamma[0, b/a] - Log[a])`, made elementary by `FunctionExpand`
  (Gauss's digamma theorem).  A symbolic `s` gives a `ConditionalExpression`.
- **Otherwise** the atom-free total `H(j) = Σ_r f_r(j)` is handed to `Sum`
  (rational: as one fraction, so complex poles go through `Sum`Rational`).

Convergence is decided by the same decomposition (in `sum_series_convergence`,
so `Sum::div` and `NSum::div` both see it): a class whose terms do not tend to
0 diverges; otherwise order by order (above), or the verdict on `H`.  Applied
when an atom is opaque to the growth tests (`Mod`, `JacobiSymbol`,
`DirichletCharacter`) or nested; a bare sign or trigonometric factor is left to
`Sum`Alternating` / `Sum`Trigonometric`, after which it is dispatched.

```mathematica
In[1]:= Sum[(-1)^n Mod[n, 3]/n, {n, 1, Infinity}]
Out[1]= (Sqrt[3] Pi - 9 Log[2])/9
In[2]:= Sum[JacobiSymbol[n, 5]/n, {n, 1, Infinity}]
Out[2]= (2 (-Log[2] + Log[1 + Sqrt[5]]))/Sqrt[5]
In[3]:= Sum[Mod[n, 3]/(n (n + 1)), {n, 1, Infinity}]
Out[3]= Log[3]
In[4]:= Sum[(Mod[n, 3] - 1)/n^s, {n, 1, Infinity}]
Out[4]= ConditionalExpression[(-Zeta[s] + Zeta[s, 2/3])/3^s, Re[s] > 0]
In[5]:= Sum[Mod[n, 3]/n, {n, 1, Infinity}]
Sum::div: Sum does not converge.
Out[5]= Sum[Mod[n, 3]/n, {n, 1, Infinity}]
```

### Sum`LogZeta

Log-weighted zeta series `Sum[c Log[k]/k^s, {k, 1, Infinity}] = -c Zeta'[s]`.
Since there is no symbolic `Zeta'`, an elementary closed form is emitted only for
`s == 2`, via the Glaisher bridge
`-Zeta'[2] = (Pi^2/6)(12 Log[Glaisher] - EulerGamma - Log[2 Pi])`; other `s`
stays unevaluated.  Unblocks `Product[k^(1/k^2)]` through `Product`LogSum`.

### Sum`LogRational

Convergent sums of a rational function plus a log of a rational function,
`Sum[P(k) + Log R(k)]`, where the pieces may individually diverge but combine
(`Sum[1/k + Log[(k-1)/k], {k, 2, Infinity}] = EulerGamma - 1`).  Uses matched
digamma / `LogGamma` asymptotics: with `P` decomposed by `Apart` and `R`'s roots
over `Q`, the value is `sum_{m>=2} c Zeta[m, imin-rho] - sum_{m==1} c PolyGamma[0,
imin-rho] - sum_num e LogGamma[imin-a] + sum_den e LogGamma[imin-b]`, returned
under the log-divergence-cancellation conditions (else unevaluated).

- **Vanishing leading terms** (v0.6490). The hypergeometric stage reads the series
  off its first term t(k₀); when the leading terms vanish it now starts at the first
  nonzero index. `Sum[k^10/k!, {k, 0, Infinity}]` is `115975 E` (Dobinski; it was
  `0`), `Sum[k^3 x^k/k!, {k, 0, Infinity}]` is `E^x x (1 + 3 x + x^2)` (Touchard).
- **Interior zeros** (v0.6530). A nonpositive-integer upper parameter `-N` ends the
  pFq series after `m = N`. That is accepted only when the summand really vanishes
  from there on, as `Binomial[5, k]` does (checked over the next 8 indices). A zero
  of a numerator factor kills one term only, so:
  - an infinite series `Sum P(k) h(k)` with a polynomial factor `P` is first
    rewritten by Newton's forward-difference expansion of `P` in falling
    factorials `(k - L)_j` about `h`'s natural start `L` (the index below which
    `h` vanishes; `0` for `x^k/k!`). Each piece has only leading zeros, and for
    `h = x^k/k!` it is `x^j E^x`, so `Sum[(k - 3)^2/k!, {k, 0, Infinity}]` is `5 E`
    and `Sum[(k - 3)^2 x^k/k!, {k, 0, Infinity}]` is `E^x (9 - 5 x + x^2)`. A lower
    limit above `L` subtracts the terms in between
    (`Sum[(k - 4)^3 2^k/k!, {k, 1, Infinity}]` = `64 - 18 E^2`). The result is
    given expanded or factored, whichever is smaller;
  - otherwise the series is summed explicitly up to the zero and restarted after
    it (that left `27/2 + HypergeometricPFQ[{2, 2}, {5, 1}, 1]/24` for `5 E`);
  - a finite symbolic range with such a zero stays unevaluated.
- **Poles at integer bounds** (v0.6530). A terminating sum to a symbolic bound is a
  Gamma ratio in the bound, with balanced pole pairs regularised as for a symbolic
  lower bound. `Sum[Binomial[n, k]/Binomial[2 n, k], {k, 0, n}]` is
  `(1 + 2 n)/(1 + n)` (it was a ratio that is `Indeterminate` at every `n`).

**Summation theorems and Lambert series (v0.6491).** Hypergeometric terms with
Pochhammer factors, symbolic bounds (the lower bound is shifted to 0, and an upper
bound must terminate the series) and the |z| = 1 gate (z = 1: σ < −1; otherwise
σ < 0) reach the pFq theorems. Gamma pole pairs arising from integer bounds are
regularised by reflection, which gives Dixon's `(3n)!/(n!)^3`. ``Sum`Lambert`` gives
Σ n^s/(e^{2πn} − 1) = B_{s+1}/(2(s+1)) for s ≡ 1 (mod 4), s ≥ 5, and
1/24 − 1/(8π) for s = 1.

**Wave 5 (2026-11).** A rational summand whose integer poles lie below the range, summed to a symbolic upper bound, gives harmonic numbers: `Sum[1/i, {i, 1, n}]` is `HarmonicNumber[n]`, `Sum[1/i^2, {i, 1, n}]` is `HarmonicNumber[n, 2]`.

## SumConvergence

`SumConvergence[f, n]` gives the condition on the parameters of `f` under which
`Sum[f, {n, n0, Infinity}]` converges: `True`, `False`, a condition, or the input
unevaluated when convergence is not decided. An unevaluated result never means
"divergent". Attributes: `Protected`. Options: `Assumptions :> $Assumptions`,
`Direction -> 1`, `Method -> Automatic`.

| Form | Meaning |
|---|---|
| `SumConvergence[f, n]`, `SumConvergence[f, {n}]` | the tail; generic parameters |
| `SumConvergence[f, {n, a, Infinity}]` | the tail, and every term from `a` on defined |
| `SumConvergence[f, {n, -Infinity, Infinity}]` | both tails, and every term defined |
| `SumConvergence[f, {n1, n2, ...}]`, several iterators | the multiple sum (absolute convergence) |
| `Direction -> -1` | the sum towards `-Infinity` |
| `Method -> "RatioTest"`, `"RootTest"`, `"RaabeTest"`, `"IntegralTest"` | decide with that test |

```
SumConvergence[1/n^a, n]                    Re[a] > 1
SumConvergence[x^n/n, n]                    Abs[x] <= 1 && x != 1
SumConvergence[x^n/(n 3^n), n, Assumptions -> Element[x, Reals]]    -3 <= x < 3
SumConvergence[Sin[n x]/n, n]               Im[x] == 0
SumConvergence[1/(n + p n^2), n]            p != 0
SumConvergence[1/(n - a)^2, {n, 5, Infinity}]   NotElement[a, Integers] || a < 5
SumConvergence[1/(n + m)^p, {n, m}]         Re[p] > 2
SumConvergence[1/(n^3 Sin[n]^2), n]         (unevaluated: the Flint Hills series is open)
```

**The engine** (`src/sum/sum_conv_scale.c`, `sum_conv_cond.c`). A term is read
on the asymptotic scale
`t ~ C exp(Sum c_e n^e + F n Log n) G^n n^A Log[n]^B Log[Log[n]]^E`, with exact
and possibly parametric coefficients, by two readers:
- the **hypergeometric reader**, from the exact term ratio
  `G n^F (1 + a/n + ...)` (Gauss's test, DLMF 16.2);
- the **growth reader**, which covers:
  - powers and products, with symbolic exponents;
  - `c^P(n)` and `Exp[P(n)]` for a generalised polynomial `P` in `n` and `Log[n]`;
  - Stirling for `Factorial`, `Gamma`, `Pochhammer` and `Binomial`;
  - small-argument functions;
  - a table of special functions (`HarmonicNumber`, `PolyGamma`, `Zeta`,
    `Fibonacci`, `LucasL`, `Prime`, `ArcTan`, `ArcCot`).

The condition is then generated level by level:
- At the first level whose real part is off its threshold, the sign decides.
- A unimodular base `G != 1` makes the series converge iff the remaining
  amplitude tends to 0 (Dirichlet with bounded variation).
- An imaginary exponent of `n` at `Re = -1` does the same one level down
  (Euler-Maclaurin and a Dirichlet integral in `Log n`). This is why
  `Log[n]^q/n^p` converges at `Re[p] == 1 && Im[p] != 0 && Re[q] < 0`.
- Weyl-type phases (`E^(I n^2)`) stay undecided unless absolute convergence or
  the term test settles them.

Some term shapes get a dedicated rule:
- A **leading coefficient that is not provably nonzero is split on**, never
  assumed generic. So `1/(n + p n^2)` is `p != 0`, where Maple's `csum` answers
  "converges".
- **Sinusoids of a symbolic frequency** are decided separately on three
  branches: a real frequency off `Pi Z`, the two classes of `Pi Z`, and a
  complex frequency.
- **Step functions** (`UnitStep`, `Boole`, `Piecewise`, `Max`, `Min`) take
  their eventual branch.
- **Periodic coefficients** go to the residue-class totals.
- **Powers of sinusoids** go to the multiple-angle form.
- **Sums of terms of distinct growth** give the conjunction of their
  conditions.
- **Convergent special cases** that a generic reading of the record cannot
  see are added:
  - a terminating hypergeometric term, i.e. a numerator `Pochhammer[c, n]`
    with `c` an integer `<= 0`, or a `Binomial[c, n]` with `c` an integer
    `>= 0`. So `Pochhammer[a, n]/n!` gives
    `Re[a] < 0 || Element[a, Integers] && a <= 0`.
  - a parameter that makes the term identically zero through a content factor
    of its ratio. So `n! x^n` gives `x == 0`.
- **A sinusoid of `c Log[n] + d`** is read as the slow phase `n^(I c)`:
  `Cos[Log[n]]/n` gives `False`.
- **The Diophantine tier** also proves divergence from Dirichlet's
  approximation theorem, for `p < k`: `1/(n^2 Sin[n]^2)` gives `False`.

**Assumptions.** `Assumptions -> A` (or `$Assumptions`, `Assuming`) gives the
condition relative to `A`: `True` if the series converges for every value `A`
allows, `False` if it diverges for every such value, otherwise the residual
condition with every literal that `A` settles removed.
- **Every literal is refined individually.** The condition generator itself
  refines each literal as it creates it, so an assumption that rules out an
  undecidable branch decides the answer.
- **Integer assumptions** strengthen bounds (`a < 1` with `a` a positive integer
  is `False`) and read parity: `(-1)^(k n)/n` with `k` an integer gives
  `Element[(k - 1)/2, Integers]`, i.e. "k odd".
- **Contradictory assumptions** leave the input unevaluated.

```
SumConvergence[x^n/n^p, n, Assumptions -> p > 1]                    Abs[x] <= 1
SumConvergence[x^n/n^p, n, Assumptions -> 0 < p <= 1]               Abs[x] <= 1 && x != 1
SumConvergence[x^n/n^p, n, Assumptions -> Abs[x] == 1 && x != 1]    Re[p] > 0
SumConvergence[Cos[Pi a n]/n, n, Assumptions -> Element[a, Integers]]   Element[(a - 1)/2, Integers]
SumConvergence[1/(n - a)^2, {n, 1, Infinity}, Assumptions -> Element[a, Integers] && a > 0]   False
SumConvergence[1/(n^a - n^b), n, Assumptions -> a > b > 0]          a > 1
```

The corpus `tests/sum_convergence_stress/corpus_assumptions.m` holds 130
records where the assumptions change the answer, collapse branches, or are
needed to decide it.

**Stress corpus.** `tests/sum_convergence_stress/` holds 805 records, about 50
per Method plus 74 for Automatic. Each carries the true convergence condition,
derived by hand, and whether the Method applies. The nightly
`sum_convergence_stress_tests` grades each answer as PASS, WRONG, GAP or
OVERREACH, checking parametric answers at points on every boundary, and
ratchets against `baseline.txt`. At creation the results were 724 PASS, 0
WRONG, 0 OVERREACH, and 81 GAP or TIMEOUT.

The canonical form uses `Abs[x] <= r && x != r0` disks, `Re[p] > 1`
orientation, and `Reduce` over the reals for real parameters.

**Methods.** Every named test follows one rule. It decides where it is
conclusive. The parameter region where it is inconclusive is completed by the
Automatic engine, so the answer is still an exact condition. Where the test
does not apply, or is conclusive nowhere, the input is returned unevaluated.
"One-signed" below means the terms are eventually real and of one sign; every
test applies to `-f` as well.

| Method | Applies to | Decides by |
|---|---|---|
| `"RatioTest"`, `"RootTest"` | any term | `L = lim |a_(n+1)/a_n|` or `lim |a_n|^(1/n)`: `L < 1` converges, `L > 1` diverges |
| `"RaabeTest"` | one-signed | `R = lim n (a_n/a_(n+1) - 1)`: `R > 1` converges, `R < 1` diverges |
| `"GaussTest"` | one-signed, `a_n/a_(n+1) = 1 + h/n + O(n^(-1-d))` | converges iff `h > 1`; `h = 1` diverges |
| `{"BertrandTest", "Depth" -> k}` (k = 1..4, default 1) | one-signed | `B_k = L_k(n) (B_(k-1) - 1)` with `B_0` Raabe's statistic and `L_k` the k-fold `Log` (De Morgan's hierarchy): limit `> 1` converges, `< 1` diverges |
| `{"KummerTest", "Sequence" -> b}` (default `b = n`) | one-signed, `b > 0` | `rho = lim (b_n a_n/a_(n+1) - b_(n+1))`: `rho > 0` converges; `rho < 0` diverges when `Sum 1/b_n` diverges |
| `{"CondensationTest", "Sequence" -> u}` (default `2^n`) | one-signed, decreasing; `u` increasing, integer-valued, with bounded difference ratio | `Sum a_n` converges iff `Sum (u(n+1) - u(n)) a_(u(n))` does (Cauchy, Schlomilch) |
| `"ErmakoffTest"` | one-signed, decreasing as a function | `L = lim E^x f(E^x)/f(x)`: `L < 1` converges, `L > 1` diverges |
| `"IntegralTest"` | one-signed, monotone | Integrate's convergence certificate |
| `"DirichletTest"` (alias `"DedekindTest"`) | an oscillating factor with bounded partial sums: a unimodular base `G^n` with `G != 1`, `Sin`/`Cos[a n + b]` with `a/(2 Pi)` not an integer, or a zero-mean periodic factor in `Mod`/`(-1)^n`. The rest is a smooth amplitude | converges where the amplitude tends to 0 (bounded variation: Dedekind's form). It proves convergence only |
| `"AbelTest"` | a factor `b` tending to a finite limit, smooth and so eventually monotone | converges where `Sum f/b` converges. It proves convergence only |
| `"EulerMaclaurinTest"` | `f` smooth in real `n` (no `(-1)^n`, `Mod`, `Prime`, ...), with `Integral |f'| < Infinity` | converges iff `Integral f` converges (Integrate's certificate, which handles oscillatory integrands) |

| `"VanDerCorputTest"` | `A(n) Osc(phi(n))` with `Osc` one of `E^(I .)`, `Sin`, `Cos`; `phi = c n^e + d` (c real, e > 0 not an integer) or `c n Log[n]`; amplitude `n^-alpha Log[n]^beta` | see below |

Three tiers were added to Automatic, each applied where it decides every
parameter value:
- **Euler-Maclaurin.** It decides smooth oscillating terms that no reader
  covers: `Sin[Sqrt[n]]/n` gives `True`, `Sin[n^(1/3)]/Sqrt[n]` gives `False`.
- **Van der Corput.** For `0 < e < 1`, van der Corput's lemma makes the sum and
  the integral converge together. The term converges iff `alpha > 1 - e`, or
  `alpha = 1 - e` and `beta < 0`. This is exact: `Sin[n^(1/3)]/n^a` gives
  `a > 2/3`. For `1 < e < 2` the second-derivative test gives `alpha > e/2`;
  for `2 < e < 3` the third-derivative test gives `alpha > (e + 3)/6`; for the
  `n Log[n]` phase, `alpha > 1/2`. These are sufficient only. `alpha <= 0`
  diverges, and the gap stays unevaluated. Polynomial phases (`E^(I n^2)`)
  depend on the Diophantine nature of `c` and stay unevaluated.
- **Diophantine.** This covers `n^-p |T(q n)|^-k` with `T` one of Sin, Cos,
  Tan, Cot and `q` a nonzero rational. The bound `mu(Pi) <= 7.103205334137...`
  (Zeilberger-Zudilin 2020) gives `|sin(q n)| >> n^-(mu - 1 + eps)`, so the
  sum converges for `p > 1 + k (mu - 1)`: `1/(n^14 Sin[n]^2)` gives `True`.
  For Sin and Cos, `p <= 1` diverges. The range between, including the Flint
  Hills series `1/(n^3 Sin[n]^2)`, is open and stays unevaluated.

Not provided, by decision:
- the Sommerfeld-Watson transformation, which evaluates and continues sums
  rather than deciding convergence;
- the Tauberian theorems, which need an Abel or Cesaro limit, i.e. a trusted
  closed form of `Sum a_n x^n`. That is circular for a convergence question,
  and unsafe given analytic-continuation answers.

A named Method is used where that test is conclusive; the parameter values
where its statistic is 1 are completed by the full engine. If the test is
conclusive nowhere, the input is returned unevaluated: `1/n` with the ratio
test, `(1 - 1/n)^n` with the root test, `x^n` with Raabe's test (its terms are
not of one sign), `1/Prime[n]` with the integral test.

Multiple sums:
- A separable term gives the conjunction of the one-variable conditions.
- A coupled term `c Q^-s` uses the integral criterion: with `Q` homogeneous of
  degree `q` with positive coefficients, it converges iff `q Re[s] > d`; with
  `Q` a sum of pure powers `c_i n_i^(a_i)`, iff `Re[s] > Sum 1/a_i`.
- Other coupled terms stay unevaluated. The general Newton-polytope criterion
  is not implemented.

`Sum` uses the same engine in two places:
- its divergence gate, when the numeric tests are undecided on a
  parameter-free term. `Sum[Sin[n]^2/n, {n, 1, Infinity}]` is now held with
  `Sum::div`.
- `Sum[..., GenerateConditions -> True]`, which returns
  `ConditionalExpression[value, condition]` on an infinite range.

**Differences from the reference.** The answers are derived, not copied. The
local reference kernel (14.0) answers these differently, and is wrong or
incomplete on each:

| Input | Reference | Mathilda |
|---|---|---|
| `x^n/(n 3^n)` | `Abs[x] < 3 \|\| x == -3` | `Abs[x] <= 3 && x != 3` (every boundary point but 3) |
| `(-3)^n x^(2n)/n` | `Abs[x] < 1/Sqrt[3] \|\| x == +-1/Sqrt[3]` | `Abs[x] <= 1/Sqrt[3] && x != +-I/Sqrt[3]` |
| `Binomial[2n, n] x^n` | `Abs[x] < 1/4 \|\| x == -1/4` | `Abs[x] <= 1/4 && x != 1/4` |
| `n^n x^n/n!` | `Abs[x] < 1/E \|\| 1 + E x == 0` | `Abs[x] <= 1/E && x != 1/E` |
| `x^n/n^p` | `Abs[x] < 1` | `Abs[x] < 1 \|\| Abs[x] == 1 && (x != 1 && Re[p] > 0 \|\| x == 1 && Re[p] > 1)` |
| `Log[n]^q/n^p` | `Re[p] > 1` | adds `Re[p] == 1` with `Re[q] < -1` (real `p`) or `Re[q] < 0` (`Im[p] != 0`) |
| `1/(n Log[n]^p)` | `p > 1` | `Re[p] > 1` |
| `Sin[n x]/n^2` | `True` | `Im[x] == 0` (non-real `x` grows exponentially) |
| `x^n/n` with `Method -> "RootTest"` | `Abs[x] < 1` | `Abs[x] <= 1 && x != 1` (the boundary is completed) |
| `Sin[1/n]`, `1 - Cos[1/n]`, `Sin[n]^2/n`, `1/(n^2 + m^2)` over `{n, m}` | unevaluated | `False`, `True`, `False`, `False` |

## DifferenceDelta

`DifferenceDelta[f, i]` gives the forward difference
`(f /. i -> i+1) - f`, the discrete analogue of `D` and the left inverse
of indefinite `Sum`.

```mathematica
In[1]:= DifferenceDelta[i^2, i]
Out[1]= 1 + 2 i
In[2]:= DifferenceDelta[Sum[k k!, k], k]
Out[2]= -k! + (1 + k)!
```

**Wave 5 (2026-11).** `DifferenceDelta[f, i, j, ...]` differences in each variable in turn: `DifferenceDelta[i^2 j^2, i, j]` is `1 + 2 i + 2 j + 4 i j`.

## Product

**Stopping** (2027-01-02): as `Sum` -- an in-flight `Throw` / `Abort[]` ends the
enumeration, and the enumeration, the compiled machine loop and the MPFR loop poll
for a `TimeConstrained` deadline (a timed-out enumeration leaked its factors).

Definite, indefinite, symbolic and convergent-infinite products — the
multiplicative analogue of `Sum`.  Implemented natively in C under
`src/product/`: a dispatcher (`product.c`) plus one file per algorithm,
each exposed as a context-qualified builtin (`Product`Telescoping`,
`Product`Rational`, `Product`Geometric`, `Product`QProduct`,
`Product`Special`, `Product`Infinite`).  `Product` is `HoldAll`, and its
iterator is localised exactly as `Sum`'s is: bounds first with the outer
value visible, then the index unbound for all work on the held body (issue
149). `NProduct` localises the index for its convergence and sign analyses too:
`Block[{k = 4}, NProduct[1 - 1/(k + 1)^2, {k, 1, Infinity}]]` was `0.` and is
`0.5`.

`Options[Product]` is the reference's six (as for `Sum`); an unknown option is
`Product::optx` and the product stays held (`Product[k, {k, 1, 3}, Foo -> 1]`).

### Forms

- `Product[f, {i, imax}]` — product of `f` for `i` from `1` to `imax`.
- `Product[f, {i, imin, imax}]` — `i` from `imin` to `imax`.
- `Product[f, {n}]` — `n` copies of `f` (v0.6509), read as for `Sum`:
  `Product[a, {3}]` is `a^3`. For a free symbol it is the indefinite product,
  so `Product[a, {n}]` is `a^(-1 + n)`, the reference's convention.
- `Product[f, {i, imin, imax, di}]` — step `di`.
- `Product[f, {i, {i1, i2, ...}}]` — successive values from a list.
- `Product[f, {i, ...}, {j, ...}, ...]` — multiple (nested) products.
- `Product[f, i]` — the indefinite product (anti-quotient), in the reference's
  convention `F(i) = Product[f, {j, 1, i - 1}]`, so `F(i + 1)/F(i) = f(i)`:
  `Product[k, k]` is `(k - 1)!`. A body no indefinite-aware stage closes is
  read as that definite product (review 2026-12-29): `Product[1 - q^k, k]` is
  `QPochhammer[q, q, -1 + k]`, `Product[k^k, k]` `Hyperfactorial[-1 + k]`,
  `Product[E^(1/k), k]` `E^HarmonicNumber[-1 + k]`, `Product[Cos[x/2^k], k]`
  `2^(1 - k) Csc[2^(1 - k) x] Sin[x]`.

A `List` body is threaded over its parts on the closed-form paths:
`Product[{k, k^2}, {k, 1, n}]` is `{n!, n!^2}`. An iterator whose first part
is a raw number or string (`Product[k, {1, 2, 3}]`) prints `Product::itraw`
and stays unevaluated.

A closed form over symbolic finite bounds that is `Indeterminate` or
`ComplexInfinity` where the range is empty (the product there is `1`) is
returned with that case made explicit: `Product[n^k, {k, 1, n}]` is
`Piecewise[{{1, n == 0}}, n^(n (1 + n)/2)]` (it was `0^0` at `n = 0`).

A finite numeric range of at most 10^4 factors is enumerated, and each factor
is evaluated exactly once (v0.6509), as in the reference:
`Block[{k = 0}, Product[k++; 2, {i, 4}]; k]` is `4`. It was `3`, because the
compiled path's probe and the closed-form cascade had also evaluated the body.
The factors are multiplied by balanced binary splitting, so
`Product[1 + 1/k^2, {k, 1, 9000}]` takes 0.05 s; multiplied in sequence it
took 11 s. A longer unit-step, integer range with a closed-form body first
tries the method cascade below (cost independent of span width); otherwise
the product expands term-by-term.  **Empty or reversed ranges fold to `1`**
(the multiplicative identity), not `0`.  Symbolic bounds, the indefinite
form, and `imax == Infinity` go to the cascade; if none applies the
`Product[...]` is returned unevaluated.  The `Automatic` cascade runs
Telescoping → Rational → Geometric → QProduct → Special → FiniteSpecial →
Infinite, so
the cleanest closed form wins; `Method -> "Telescoping" | "Rational" |
"Geometric" | "QProduct"` forces a single algorithm.  Other options:
`VerifyConvergence` (default `True`; a divergent infinite product prints
`Product::div` and stays unevaluated), and `Assumptions` (read since the
2026-12-29 review: the product is evaluated inside a C-side `Block` of
`$Assumptions`, so the gate and every stage see it; a held product keeps its
option).  `N[Product[...]]` routes to `NProduct`.

**Lower bound `-Infinity` (review 2026-12-29).** `{k, -Infinity, b}` is
reflected `k -> -k` onto `{k, -b, Infinity}`; a bilateral range splits at 0
into `Product[f(k), {k, 0, Infinity}] Product[f(-k), {k, 1, Infinity}]`, each
half through the convergence gate, and one held half holds the whole product.
`Product[1 - 1/k^2, {k, -Infinity, -2}]` is `1/2` and
`Product[1 - 1/(4 (2k+1)^2), {k, -Infinity, Infinity}]` is `1/2` (both were
`Indeterminate`).

**Machine fast path.** Exactly as `Sum` (see above), a finite product with an
*inexact* body — e.g. `Product[Cos[i]*1.0, {i, 1, 10^6}]` — compiles to a
single native multiply-accumulate loop instead of an evaluate-per-factor
expansion. The same one-term probe keeps exact products exact:
`Product[i, {i, 1, 20}]` stays the bignum `20!` and an empty range folds to `1`.
Disable with `$AutoCompilation = False`. With it disabled (or when the compiled
loop declines) an inexact body -- machine or arbitrary-precision at the first
index -- is still multiplied out in index order however long the range, never
handed to the closed-form cascade, so the answer is the same number:
`Product[1. + 1./i^2, {i, 10^5}]` is `3.6760411499635275` on both paths.

```mathematica
In[1]:= Product[k, {k, 1, n}]
Out[1]= Factorial[n]
In[2]:= Product[k + a, {k, 1, n}]
Out[2]= Pochhammer[1 + a, n]
In[3]:= Product[2^k, {k, 1, n}]
Out[3]= 2^(1/2 n (1 + n))
In[4]:= Product[1 + 1/k^2, {k, 1, Infinity}]
Out[4]= Sinh[Pi]/Pi
In[5]:= Product[1 - a q^k, {k, 0, n - 1}]
Out[5]= QPochhammer[a, q, n]
In[6]:= Product[k^k, {k, 1, n}]
Out[6]= Hyperfactorial[n]
```

### Product`Telescoping

Rational products whose anti-quotient is itself rational (Gamma-free),
via integer-spaced root chains: `Product[1 - 1/k^2, {k, 2, n}]`
→ `(1 + n)/(2 n)`.  Falls through when the anti-quotient is not rational.
It also falls through when a root of the factor (a zero or a pole) is an integer
on the range, where `g(imax+1)/g(imin)` would have a 0 or a pole at the boundary.
`Product`Rational`'s Pochhammer form then applies and is right for every `n`:
`Product[(k - 3)/(k + 1), {k, 1, n}]` is `Pochhammer[-2, n]/Pochhammer[2, n]`
(v0.6531; it was `0`).
With a symbolic lower bound `m` it falls through whenever a root is an integer
(review 2026-12-29): the quotient `g(n + 1)/g(m)` is then `0/0` at integer
bounds where no factor vanishes. `Product[(k - 2)/(k + 2), {k, m, n}]` is
`Pochhammer[-2 + m, 1 - m + n]/Pochhammer[2 + m, 1 - m + n]`, `-1/3` at
`m = n = 1` (the cancelled rational form was `Indeterminate` there).

### Product`Rational

The workhorse: any rational `f` whose numerator and denominator factor
into linear factors over `Q`, output in `Pochhammer` / `Factorial`
(`Product[k, {k, 1, n}]` → `n!`).  An irreducible quadratic factor is split
over its splitting field (review 2026-12-29), each root giving one
`Pochhammer`: `Product[k^2 + 1, {k, 1, n}]` is
`Pochhammer[1 - I, n] Pochhammer[1 + I, n]`, and `k^2 - 2`, `k^2 + a^2`,
`k^3 + 1`, `k^4 - 1`, `(k^3 - 1)/(k^3 + 1)` and `Product[k^2 + 1, {k, -n, n}]`
close the same way. Falls through on an irreducible cubic-or-higher factor.

### Product`Geometric

Factors `base^(p(i))` with `base` free of `i`, routed through `Sum`:
`Product[base^p(i)] = base^Sum[p(i), {i, imin, imax}]`, multiplying any
rational cofactor via `Product`Rational`.  The `base^...` factor is never
passed to `Together`/`Factor` (which loop on a symbolic exponent).  An
**infinite** bound is allowed for a pure `base^(summable exponent)` product
(no rational cofactor), the exponent closed by the shipped `Sum`:
`Product[2^(k/2^k), {k, 1, Infinity}]` → `4` (since `Sum[k/2^k] = 2`).

### Product`QProduct

Factors linear in `q^i` (`q` free of `i`) in terms of `QPochhammer`:
`Product[1 - a q^i, {i, imin, imax}] = QPochhammer[a q^imin, q, imax-imin+1]`.
A pure power factor `b q^i` (no constant term) is geometric, giving
`b^count q^((imin + imax) count/2)`.
`Product[q^k (1 - q^k), {k, 1, n}]` is `q^(n (1 + n)/2) QPochhammer[q, q, n]`
(v0.6530; it divided by the zero constant term,
`0^n QPochhammer[q ComplexInfinity, q, n]`).

A finite q-power may have any affine exponent (review 2026-12-29):
`q^(b k + c) = (q^b)^k q^c`, so `Product[1 - q^(2 k - 1), {k, 1, n}]` is
`QPochhammer[q, q^2, n]` and `Product[1 - q^(k - 3), {k, 4, n}]`
`QPochhammer[q, q, -3 + n]`. A numerator factor `1 - x q^(k + m)` against a
denominator `1 - x q^k` telescopes, `(x q^m; q)_n/(x; q)_n = (x q^n; q)_m/(x; q)_m`:
`Product[(1 - q^(k + 1))/(1 - q^k), {k, 1, n}]` is `(1 - q^(1 + n))/(1 - q)`.
When `q = E^(2 Pi I/N)` and the range has exactly `N` terms the factors run
over all `N`-th roots of unity: `Product[x - E^(2 Pi I k/n), {k, 0, n - 1}]` is
`x^n - 1` (in general `alpha^N - (-beta)^N`), for every positive integer `n`.

An **infinite** q-product is emitted only when `|q^b| < 1` is allowed:
`Refine[Abs[q^b] < 1]` under the assumptions must not be `False`, and for a
numeric `q` must be `True` (review 2026-12-29). `|q| = 1`
(`Product[1 - (3/5 + 4 I/5)^k, …]`, factors dense on the circle) and
`Assumptions -> x > 1` are held; a symbolic `q` keeps the generic
`QPochhammer[q, q]`. A negative step reads the base inverted, so the
auto-normalised `2^(-k)` is `(1/2)^k`: `Product[1 - 1/2^k, {k, 1, Infinity}]`
is `QPochhammer[1/2, 1/2]`.

### Product`Special

Named special-function products: `Product[i^i, {i, 1, n}]`
→ `Hyperfactorial[n]`, `Product[Gamma[i], {i, 1, n-1}]` → `BarnesG[n]`.

### Product`FiniteSpecial

Finite products of a non-rational body (review 2026-12-29), closed factor by
factor and multiplied; a factor that fits nothing declines the whole stage.
Every form below was checked against the enumerated product from the empty
range up.
- **Gamma-type factors.** `Gamma`, `Factorial`, `Pochhammer` and `Binomial` of
  arguments affine in `k` with an integer slope (slope `m >= 2` through Gauss's
  multiplication theorem) become `Gamma[k + b]^e` and `Gamma[b - k]^e`; shifts
  differing by an integer merge into a rational cofactor
  (`Product[(k + 1)!/k!, {k, 1, n}]` is `Pochhammer[2, n]`), and the rest close
  by Barnes G: `Product[Gamma[k + c], {k, a, b}] = BarnesG[b + c + 1]/BarnesG[a + c]`.
  `Product[k!, {k, 1, n}]` is `BarnesG[2 + n]`,
  `Product[Binomial[n, k], {k, 0, n}]`
  `Piecewise[{{1, n == -1}}, Gamma[1 + n]^(1 + n)/BarnesG[2 + n]^2]` (the
  empty range `n = -1` explicit, where `Gamma[0]^0` is undefined),
  `Product[(2 k)!/(k!)^2, {k, 1, n}]`
  `2^(n + n^2) BarnesG[3/2 + n]/(Pi^(n/2) BarnesG[3/2] BarnesG[2 + n])`.
  A Gamma pole on the range declines.
- **Powers of a rational body.** `B^E` with `E` free of `k` and not an integer
  splits on the principal branch when every linear factor `k - r` of `B` is
  positive on the range (a numeric lower bound above every real root):
  `(c prod (k - r)^m)^E = c^E prod (k - r)^(m E)`. So `Product[k^a, {k, 1, n}]`
  is `n!^a`, `Product[Sqrt[-k], {k, 1, n}]` `I^n Sqrt[n!]`,
  `Product[Sqrt[k^2], {k, 1, n}]` `n!`; when `B` is positive and telescopes to
  a rational `P` the answer is `P^E` (`Product[((k + 1)/k)^a, {k, 1, n}]` is
  `(1 + n)^a`). An exponent linear in `k` uses `prod j^j = Hyperfactorial`:
  `k^(2 k)` → `Hyperfactorial[n]^2`, `(-k)^k` → `I^(n (1 + n)) Hyperfactorial[n]`,
  `(k + 1)^(-k)` → `(1 + n)!/Hyperfactorial[1 + n]`. `Product[i j, {i, 1, n},
  {j, 1, n}]` is `n!^(2 n)`. A factor that changes sign on the range
  (`Sqrt[k - 3]`), a `0^a` (`{k, 0, n}`) or a symbolic lower bound declines.
  `k^(k^2)` stays unevaluated: its closed form needs the derivative of the
  Hurwitz zeta in its first argument, which has no numeric evaluator yet.
- **Trigonometric products tied to the bound**, from
  `prod_{k=1}^{N-1} Sin[k Pi/N] = N/2^(N-1)` and the reflection
  `k -> N - k`: `Product[Sin[k Pi/n], {k, 1, n - 1}]` → `n/2^(n-1)`,
  `Sin[k Pi/(2n)]` (`k < n`) → `Sqrt[n]/2^(n-1)`, `Cos[k Pi/(2n+1)]`
  (`k <= n`) → `2^-n`, `Tan[k Pi/(2n+1)]` → `Sqrt[2n + 1]`,
  `Cos[k Pi/n]` (`k < n`) → `Sin[n Pi/2]/2^(n-1)`, `Tan[k Pi/(2n)]` → `1`.
  These hold for every integer bound with the range nonempty or just empty;
  an upper bound not tied to `N` stays unevaluated.
- **Viete cosines.** `Cos[g(k)]` whose angle doubles or halves each step:
  `Product[Cos[2^k x], {k, a, b}] = Sin[2^(b+1) x]/(2^(b-a+1) Sin[2^a x])`;
  `Product[2 Cos[2^k x], {k, 0, n - 1}]` is `Csc[x] Sin[2^n x]`. A numeric
  angle declines (a `Sin` of it could vanish).
- **Finite Cantor products.** `1 + y + ... + y^(m-1)` with `y = x^E(k)`,
  `E(k+1) = m E(k)`, telescopes to `(1 - x^(m E(b)))/(1 - x^E(a))`:
  `Product[1 + x^(2^k), {k, 0, n}]` is `(1 - x^(2^(n+1)))/(1 - x)`.
  `1 - x^(2^k)`, `1 + x^(3^k)` and `1 + x^(2^k) + x^(2^(k+1))` have no such
  telescoping and stay unevaluated (as in the reference).
- Rational factors are collected and closed by `Product`Telescoping` /
  `Product`Rational`; constants give `c^count`; `base^p(k)` gives `base^Sum[p]`.

### Product`Infinite

`imax == Infinity`: a rational convergence gate (equal degree, leading
and next-to-leading coefficients) separates convergent from divergent
products; convergent ones are evaluated as the limit of the finite closed
form, and the Weierstrass family `Product[1 + c/k^2, {k, 1, Infinity}]`
→ `Sinh[Pi Sqrt[c]]/(Pi Sqrt[c])` is recognised directly.  A divergent
product prints `Product::div` and stays unevaluated.

**Convergence first (v0.6553).** The dispatcher classifies every infinite product
before any stage runs:
- A constant or rational factor is decided exactly.
- Otherwise the term limit `L` and `lambda = lim k (f - 1)` are computed with a
  time-limited `Limit`. Over analytic heads only, `Sum (f - 1)` (and `Sum (f - 1)^2`
  when `f - 1` alternates) is classified as well.

The results follow the reference:

| The product … | Result |
|---|---|
| tends to 0 | `0`: `Product[E^(-k), …]`, `Product[1 - 1/k, {k, 2, Infinity}]`, `Product[(1 + 1/k)^k/E, …]`, `Product[1/2, …]` |
| tends to Infinity, or has no limit | `Product::div`, held: `Product[1 + 1/k, …]`, `Product[k, …]`, `Product[2, …]`, `Product[1 - 2^k, …]`, which was `QPochhammer[2, 2]` |
| depends on a symbolic `q` | left to the stages: `QPochhammer[q, q]` |

A pole of the factor on the range keeps the 0 verdict from applying.
`Product::div` is printed once per evaluation; it printed up to ten times. It is
also visible to `Check` under `Quiet`.

Review 2026-12-29:
- **An exact zero factor** among the first 32 factors (when their exact values
  stay small) with no pole on the range gives `0`:
  `Product[1 - 1/k^3, {k, 1, Infinity}]`, `Product[1 - (-1)^k, …]`.
- **`lambda` decides by its real part**: `|prod| ~ n^Re[lambda]`. `Re < 0` is
  `0` (`Product[1 - 1/k + I/k, …]`), `Re > 0` or `Re = 0` with `Im != 0` is
  `Product::div` (`Product[E^(I/k), …]`, which was `Indeterminate`). A symbolic
  `lambda` is decided by `Refine` under the assumptions
  (`Product[(k + a)/(k + b), …, Assumptions -> a < b]` is `0`); one of unknown
  sign is held **without** `Product::div`, which it used to get.
- **The gate's probes are internal**: its `Limit`/`Sum` messages, and those of
  the Geometric/LogSum stages' `Sum` probes, reach neither the user nor an
  enclosing `Check[]` (`Check[Product[(1 + 1/k) E^(-1/k), …], F]` was `F`).
- `Product`Infinite` holds the product when the limit of its finite closed form
  is `Indeterminate` or an `Interval` (no limit), instead of returning it.

**Review 2026-12-29, follow-up (GAP 4, 9).**
- **A non-unit integer step** over a symbolic or infinite range is rewritten
  onto the unit lattice `k = imin + step j`, `j = 0 .. Floor[(imax - imin)/step]`
  (`Infinity` for an infinite bound): `Product[1 - 1/k^2, {k, 2, Infinity, 2}]`
  is `2/Pi`, `{k, 3, Infinity, 2}` is `Pi/4`, `Product[1 - q^k, {k, 1, Infinity, 2}]`
  is `QPochhammer[q, q^2]`, and `Product[k, {k, 1, n, 2}]` is a Pochhammer form in
  `Floor[(n - 1)/2]`. A step of `-1` reverses the range:
  `Product[k, {k, n, 1, -1}]` is `n!`. A symbolic step stays held.
- ``Product`Infinite`` also closes, before its limit route:
  - **a non-rational telescoping body** `f = g(k)/g(k+1)`, `g` a factor of `f` or
    its reciprocal: the product is `g(imin)/Limit[g, k -> Infinity]`
    (`Product[k^(1/k)/(k+1)^(1/(k+1)), {k, 1, Infinity}]` is `1`);
  - **a `(-1)^k` body** by consecutive pairs, when both parity subsequences of the
    factor tend to 1: `Product[1 + (-1)^(k+1)/k, …]` is `1`,
    `Product[(1 + 1/k)^((-1)^k), …]` is `2/Pi`,
    `Product[1 - (-1)^k/k^2, {k, 2, Infinity}]` is `Cosh[Pi/2]/Pi`;
  - **a common non-real exponent** over positive bases: `prod h^a = (prod h)^a`,
    so `Product[(1 + 1/k)^I E^(-I/k), …]` is `E^(-I EulerGamma)`;
  - **linear bases to affine powers**, `prod (k + s_t)^(alpha_t k + beta_t)` times
    `E^h(k)`: when the `alpha_t` of each class of integer-spaced `s_t` add to 0,
    the partial product is a Gamma ratio plus finitely many boundary factors, and
    its limit (Stirling) is the value: `Product[(1 + 1/k)^(k + 1/2)/E, …]` is
    `E/Sqrt[2 Pi]`.

### Product`RationalInfinite

Convergent infinite rational products with **complex-conjugate roots**, via the
Gamma canonical form.  Numerator and denominator are factored over `Q` with
irreducible quadratics resolved by the quadratic formula; under the convergence
conditions (leading constant `1`, balanced degrees, balanced root sums) the
product equals `Product_j Gamma(a - beta_j)^{n_j} / Product_i Gamma(a - alpha_i)^{m_i}`.
The resulting Gamma product is reduced in C (integer shift, cancellation of
equal arguments, conjugate pairs `Gamma[1+ib]Gamma[1-ib] = Pi b/Sinh[Pi b]` and
`Gamma[1/2+ib]Gamma[1/2-ib] = Pi/Cosh[Pi b]`, real reflection) and the candidate
is numerically checked against the raw Gamma product.  Fires only when a genuine
complex root is present (all-real cases stay with `Product`Infinite`); an
irreducible cubic-or-higher factor bails.

Review 2026-12-29, follow-up:
- an irreducible factor of degree 3 to 8 with numeric coefficients takes its roots
  from `Solve` when they are radicals (`k^4 + 1`);
- reflection pairs `Gamma(z) Gamma(1 - z) = Pi/Sin(Pi z)` and
  `Gamma(z) Gamma(2 - z) = (1 - z) Pi/Sin(Pi z)` apply to complex `z` as well, and a
  conjugate pair of Sines combines to `(Cosh[2 Pi y] - Cos[2 Pi x])/2`.
  `Product[1 + 1/k^4, {k, 1, Infinity}]` is
  `(Cosh[Sqrt[2] Pi] - Cos[Sqrt[2] Pi])/(2 Pi^2)`, and
  `Product[1 - x^4/k^4, …]` is `Sin[Pi x] Sinh[Pi x]/(Pi^2 x^2)`;
- Gamma arguments an integer apart merge, `Gamma(z + d) = Gamma(z) (z)_d`:
  `Product[1 - 1/(k + a)^2, {k, 1, Infinity}]` is `a/(1 + a)` (it was
  `E^(2 + 2a - 2(1 + a)) Gamma[1 + a]^2/(Gamma[a] Gamma[2 + a])`);
- a residual Gamma of a symbolic argument is kept:
  `Product[1 + 1/k^2, {k, n, Infinity}]` is `Gamma[n]^2/(Gamma[n - I] Gamma[n + I])`;
- the numeric guard samples a symbolic parameter at a generic rational.

```mathematica
In[1]:= Product[(k^2 - 1)/(k^2 + 1), {k, 2, Infinity}]
Out[1]= Pi Csch[Pi]
In[2]:= Product[(k^3 - 1)/(k^3 + 1), {k, 2, Infinity}]
Out[2]= 2/3
```

### Product`Cantor

Double-exponential (Cantor) telescoping `Product[1 + x^(2^i), {i, imin, Infinity}]`
`= 1/(1 - x^(2^imin))` for `|x| < 1` (the exponent must double each step).
`Product[1 + (1/3)^(2^k), {k, 0, Infinity}]` → `3/2`.
A base outside the unit disc is read inverted with the negated exponent
(`2^(-3 2^k)` is `(1/2)^(3 2^k)`, so `Product[1 + (1/2)^(3 2^k), {k, 0, Infinity}]`
is `8/7`), and the exponent at `imin` must be positive: `1 + 3^(2^k)` diverges and
stays held. `Product[1 - x^(2^k)]` has no closed form (Thue–Morse) and stays held.

### Product`Viete

Viète-type cosine products `Product[Cos[a(i)], {i, imin, Infinity}]` whose angle
halves each step (`a(i+1) == a(i)/2`), giving `Sin[2 a(imin)]/(2 a(imin))`.
`Product[Cos[Pi/2^(k+1)], {k, 1, Infinity}]` → `2/Pi`;
`Product[Cos[x/2^k], {k, 1, Infinity}]` → `Sin[x]/x`.
Also `Cosh[a]` (= `Cos[I a]`: `Product[Cosh[x/2^k], …]` is `Sinh[x]/x`),
`Sec`/`Sech`, a fixed integer power (`Product[Cos[x/2^k]^2, …]` is
`Sin[x]^2/x^2`), and the half-angle form `(1 + Cos[a])/2 = Cos[a/2]^2`.

### Product`EulerPrime

Euler products over the primes: bodies depending on the index only through
`Prime[i]`.  `Product[1/(1 - Prime[i]^-s)]` → `Zeta[s]` (even `s` closes:
`Pi^2/6`, `Pi^4/90`, …), and the `chi_4` product
`Product[1/(1 - (-1)^((Prime[i]-1)/2)/Prime[i]), {i, 2, Infinity}]` → `Pi/4`
(Dirichlet `L(1, chi_4)`).  The zeta template requires `Re[s] > 1`: a numeric
`s` must give a literal `True`, or lie on `Re[s] = 1` with `s != 1` (review 2026-12-29: `Product[1/(1 - Prime[k]^(1 - I)), …]`
was `Zeta[-1 + I]`; for `Re[s] < 0` the partial products tend to 0, for
`Re[s] = 0` the factors never tend to 1), a symbolic `s` keeps `Zeta[s]`.

Each template's value starts at its base index: the zeta product at `i = 1` (all
primes), the `chi_4` product at `i = 2` (the odd primes). The body is not `chi_4`
at `p = 2`, where `(-1)^(1/2) = I`. Any other integer lower bound divides out, or
multiplies in, the leading factors. Examples (v0.6530):
- `Product[1/(1 - Prime[k]^-2), {k, 2, Infinity}]` is `Pi^2/8` (it was `Pi^2/6`);
- from `k = 4` it is `8 Pi^2/75`;
- the `chi_4` product from `k = 3` is `Pi/3`;
- the `chi_4` product from `k = 1` is `(1/5 + I/10) Pi` (it was `Pi/4`).

**Cyclotomic Euler factors (review 2026-12-29 GAP 3).** A body that is a rational
function of `p = Prime[i]` whose numerator and denominator factor into cyclotomic
polynomials is written `prod_e (1 - p^-e)^E[e]`, with
`E[e] = Sum_{e | d} MoebiusMu[d/e] n_d` (`Phi_d(p) p^-phi(d) = prod_{e|d} (1 - p^-e)^mu(d/e)`).
With `E[1] = 0` the product is `prod_{e >= 2} Zeta[e]^-E[e]`; `E[1] > 0` is `0`
(`prod (1 - 1/p)` tends to 0, Mertens) and `E[1] < 0` is `Product::div`.
`1 - p^-2` is `6/Pi^2`, `1 + p^-2` is `15/Pi^2`, `(1 + p^-2)/(1 - p^-2)` is `5/2`,
`(p^2 - 1)/(p^2 + 1)` is `2/5`, `1 - p^-3` is `1/Zeta[3]`, `1 - 1/p` is `0`.
A non-cyclotomic factor (`p^2 - 2`) stays held. The symbolic reciprocal
`1 - Prime[i]^-s` is `1/Zeta[s]`, under the zeta template's `Re[s]` test.

### Product`LogSum

The general Exp/log-sum bridge `Product[f] = Exp[Sum[Log[f]]]` (runs last).
Engages on symbolic-power bodies; `PowerExpand[Log[f]]` is summed by the shipped
`Sum` and re-exponentiated when it closes:
`Product[Exp[(-1)^k/k], {k, 1, Infinity}]` → `1/2`,
`Product[k^(1/k^2), {k, 1, Infinity}]` → `Exp[-Zeta'[2]]` (Glaisher form, via
`Sum`LogZeta`), `Product[E^(1/k)(1 - 1/k), {k, 2, Infinity}]` → `E^(EulerGamma-1)`
(via `Sum`LogRational`).  A log-sum carrying an infinity is no value (the
stage declines), and its `Sum` runs as a quiet internal probe.
When the log-sum from an integer `imin > 1` does not close (the series forms of
the `Sum` stages are written from `k = 1`), it is summed from 1 and the head
terms `L(1) .. L(imin - 1)` are subtracted (issue #325):
`Product[k^(1/k^3), {k, 2, Infinity}]` is `E^(-Zeta'[3])`, from 3 it is
`E^(-Zeta'[3])/2^(1/8)`; a divergent log-sum (`k^(1/k)`) stays held with
`Product::div`.

### Product`BesselZero

The Hadamard product over the positive zeros of `J_nu`:
`Product[1 - x^2/BesselJZero[nu, k]^2, {k, 1, Infinity}]` →
`Gamma[1 + nu] (2/x)^nu BesselJ[nu, x]`, valid for `nu > -1` (review
2026-12-29). A negative integer `nu = -n` uses `|nu|` (`J_-n = (-1)^n J_n` has
the same zeros; it was `ComplexInfinity`); a non-integer `nu < -1` declines
(`x^-nu J_nu` then has imaginary zeros `BesselJZero` omits: for `nu = -3/2` the
old value 1.381773 was wrong, the product is 0.815294); a symbolic `nu` gives
`ConditionalExpression[..., nu > -1]`.
Any integer lower bound `imin >= 1` divides out the factors `k = 1 .. imin - 1`
(review 2026-12-29): `Product[1 - x^2/BesselJZero[0, k]^2, {k, 2, Infinity}]` is
`BesselJ[0, x]/(1 - x^2/BesselJZero[0, 1]^2)`.


**All-real-root rational products (v0.6491).** ``Product`RationalInfiniteReal``
runs after ``Product`Infinite`` and applies the Gamma canonical form to rational
products whose roots are all real: Wallis `Product[4k^2/(4k^2-1), {k, 1, Infinity}] = Pi/2`.

**Wave 5 (2026-11).** A malformed iterator (a number, a string, `{}` or a list of more than four parts) is `Product::itform`; `Product[f]` is `Product::argmu`. Both stay unevaluated.

## FindRoot

**Audit wave 4.** `FindRoot[eqns, {x, x0}, {y, y0}, ...]` takes the variable specs as separate arguments.


Iterative numerical root finder.  Implemented natively in C in
`src/numerical_roots/findroot.c`.  Has `HoldAll, Protected` attributes and uses
`Block`-style local binding of the search variables so the user's
global symbol table is not perturbed during iteration.

**Symbolic first evaluation (issue #255).** The first argument is evaluated
once inside `Block[{vars}, ...]`, with the variables symbolic, before any trial
value reaches it. So an equation held in a variable (`eqn = 0.2268 - r == 0;
FindRoot[eqn, {r, 0.2}]`) is seen as an equation, and `D[f[y], y] == 1` is
differentiated to `2 y == 1` instead of becoming `D[0.09, 0.3]`. When the first
argument as written already evaluates to numeric residuals at the start point,
it is iterated on directly. That way `ChebyshevT[50, x]` keeps its stable
recurrence rather than being expanded into a degree-50 polynomial whose
cancellation costs eleven digits.

### Forms

- `FindRoot[f, {x, x0}]` -- Newton from a single start.
- `FindRoot[lhs == rhs, {x, x0}]` -- equation form (normalised to
  `lhs - rhs`).
- `FindRoot[f, {x, x0, x1}]` -- secant from two starts (no derivative
  needed), safeguarded by bracketing: as soon as two consecutive iterates
  (the starts included) have function values of opposite sign, the search
  continues by Brent's method inside that bracket, so it returns a root
  between them instead of extrapolating across sign changes to a distant one.
- `FindRoot[f, {x, xstart, xmin, xmax}]` -- Brent's method on the
  bracket `[xmin, xmax]`.
- `FindRoot[{f1, ..., fn}, {{x, x0}, {y, y0}, ...}]` -- multivariate
  Newton with a symbolically computed Jacobian, solved per step via
  in-place Gaussian elimination with partial pivoting.
- `FindRoot[F[x, y] == {a, b}, {{x, x0}, {y, y0}}]` -- a **vector
  equation**: `F` may be an opaque, `NumericQ`-guarded function returning a
  vector (a shooting function with an `NDSolve` inside).  When the number of
  equations differs from the number of variables, each equation's value at
  the start point gives its width (a List of `k` numbers is `k` scalar
  residuals); the widths must add up to the variable count
  (`FindRoot::systno` otherwise).  Equations and vector equations mix
  freely: `{F[x, y] == {0, 0}, z^2 == 2}` in `{x, y, z}`.

Each `f_i` may be either an expression (treated as `f_i == 0`) or an
explicit equation `lhs_i == rhs_i`; `e1 && e2 && ...` is the system
`{e1, e2, ...}`.

**Rewritten variables** (second optimiser audit, 2026-12-23).  Three forms the
reference accepts are solved by rewriting the call over fresh scalar symbols
and mapping the rules back:
- an **indexed variable** `c[k]`:
  `FindRoot[{c[1] + c[2] == 3, c[1] - c[2] == 1}, {{c[1], 0}, {c[2], 0}}]` is
  `{c[1] -> 2., c[2] -> 1.}` (it was `FindRoot::ivar`); a global value of `c[1]`
  does not capture the variable;
- a **vector variable** `{v, {v1, ..., vk}}`: `v -> {s_1, ..., s_k}` is
  substituted into the equations, so `v . v` and `v[[1]]` are its components,
  and the answer is `v -> {...}`
  (`FindRoot[v . v - 2 == 0 && v[[1]] == v[[2]], {v, {1, 0.5}}]` is
  `{v -> {1., 1.}}`; it was `FindRoot::vecvar`);
- a **complex start in a system**: the system is solved as the real system of
  twice the size in the real and imaginary parts (`x -> a + I b`, equations
  `Re[F] == 0` and `Im[F] == 0`; for a holomorphic `F` this is complex Newton,
  with a differenced Jacobian), and every variable is reported complex, as the
  reference does: `FindRoot[{x^2 + y == 0, y - 1 == 0}, {{x, I}, {y, 0.5}}]` is
  `{x -> 0. + 1. I, y -> 1. + 0. I}` (it was `FindRoot::syscplx`).

**Third optimiser audit (2026-12-23).**
- **Machine numbers at a WorkingPrecision.** Machine numbers in the function --
  literal, or reached through a symbol's value -- made every evaluation a
  machine one while the root was tagged with the working precision:
  `c = 0.1; d = 1.3; FindRoot[2 (x - c) + d Exp[x] == 0, {x, 0}, WorkingPrecision -> 30]`
  was wrong from the 18th digit. Now, as in the reference, `FindRoot::precw`
  ("The precision of the argument function (1.3 E^x + 2 (-0.1 + x) == 0) is less
  than WorkingPrecision (30.).", once per call) and the function -- and a user
  `Jacobian` -- is lifted with `SetPrecision` of its evaluated form (variables
  blocked), for every method, real and complex, scalar and system. The root is
  `-0.35552398692611197890341209322767...` (mpmath on the binary 0.1 and 1.3).
- `FindRoot[{x^2 == 2}, {x, 1}]` (a list of one equation in one variable) is
  `{x -> 1.41421}`; it was a false `FindRoot::nlnum`.
- **Method sub-options**, the reference's sets: `{"Newton", "StepControl" -> s,
  "UpdateJacobian" -> n}`, `{"Secant", "StepControl" -> s}`, `"Brent"` none, and
  `{"AffineCovariantNewton", "BroydenUpdate" -> .., "InitialDampingFactor" -> ..,
  "MinimumDampingFactor" -> .., "RelativeTolerance" -> ..}`. `StepControl` is
  `Automatic`, `"LineSearch"`, `"TrustRegion"` (runs the line search) or `None`:
  every Newton step is taken, only capped at `10 (|x| + 1)` -- the reference's
  iterates, `ArcTan[x]` from 3 goes `-9.49, 95.41, -868.7, ...`. `UpdateJacobian
  -> n` re-evaluates a system's Jacobian every `n` steps (the chord step with the
  kept one in between; a scalar derivative is evaluated at every step).
  `BroydenUpdate` and `RelativeTolerance` are accepted and change nothing. An
  unknown sub-option is `FindRoot::moptx`, a bad `StepControl` `::sctl`, a bad
  `UpdateJacobian` (not a non-negative integer) `::iopnm` (the call stays
  unevaluated); a bad `InitialDampingFactor` is `::idf` and the default is used.
  `{Automatic, ..}` is `::bdmtd`, as in the reference.
- **`Method -> "AffineCovariantNewton"`**: Deuflhard's damped Newton (NLEQ-ERR).
  A damping factor `lam` is accepted when the simplified correction at the trial,
  `J(x)^-1 F(x - lam dx)` (the old Jacobian's factors), passes the restricted
  natural monotonicity test `|dxb| <= (1 - lam/4) |dx|` -- measured in the domain,
  so the test is unchanged when the equations are rescaled or mixed; a failed
  trial is retried at `min(mu, lam/2)` (no lower than `lam/10`), `mu` the
  minimiser of the local Kantorovich model, and the next step's first factor is
  predicted from the last two corrections. `InitialDampingFactor` (default 1) is
  the first trial, `MinimumDampingFactor` (default `1/10000`) the floor at which
  it stops with `::lstol`; the factor is also capped by Newton's maximum step.
  It runs at machine precision on one equation (real or complex) and on systems,
  and converges on the problems Newton does (`Exp[x] == 10^6` from 0, where the
  reference's stops, `Zeta[z]` from `1 + 300 I`, `ArcTan[x]` from 3, Rosenbrock's
  system); at a higher `WorkingPrecision` Newton's iteration runs (the reference
  answers with machine numbers there).
- **`Jacobian -> "FiniteDifference"`** differences every derivative (central for
  one equation, forward for a system); `Jacobian -> "Symbolic"` is the default
  `D` (difference rows only where `D` is inert); either may be a list with
  `"DifferenceOrder"` / `"Sparse"` sub-options (accepted), any other is
  `Jacobian::optx` and the call stays unevaluated. Both were a false `::nlnum`.
- **`Compiled -> True | False | Automatic`** (or `{True | False, opts..}`) is
  accepted; `False` runs every evaluation in the interpreter (no compiled
  programs, machine or MPFR). Any other value is `FindRoot::copt`.
- **`Method -> "Secant"` from one start** `{x, x0}` takes `0` as the second point
  (`1` when `x0` is `0`), read off the reference's `EvaluationMonitor`; it was
  `FindRoot::argt`.
- **Singular Jacobian.** When the linearised equations at a singular Jacobian
  are still consistent, the step is the least-norm Newton correction
  (`LeastSquares[J, F]`, at the working precision), as in the reference:
  `FindRoot[{x + y == 1, 2 x + 2 y == 2}, {{x, 0}, {y, 0}}]` is
  `{x -> 0.5, y -> 0.5}` with no message (it was `FindRoot::dsing`, unevaluated).
  Inconsistent ones (`2 x + 2 y == 3`) give `FindRoot::jsing` ("Encountered a
  singular Jacobian at the point {x, y} = {0., 0.}. Try perturbing the initial
  point(s).") and the point reached, as a scalar Newton already did; the complex
  and arbitrary-precision scalar iterations now do the same.
- **`Method -> "Brent"`** without a real bracket -- one start, endpoints of the
  same sign, complex values, or a system -- is `FindRoot::bbrac` ("Method ->
  Brent is only applicable to univariate real functions and requires two real
  starting values that bracket the root."), the call unevaluated (it was
  `::brnoth`, and a system ran Newton).
- A system's `EvaluationMonitor` fires once per point; it never fired on the
  compiled path and fired once per equation on the interpreted one.

An unknown method is `FindRoot::bdmtd`, one argument `FindRoot::argmu`, and a
search specification that is not a list `FindRoot::fdss` (the reference's tags).
`Options[FindRoot]` gives `AccuracyGoal -> Automatic` and `DampingFactor -> 1`,
the reference's spellings (both goals resolve to `WorkingPrecision / 2`, as
before).

**System Jacobian.** A scalar equation with a usable derivative gets its row
from `D`; a vector equation, or one whose derivative is an inert
`Derivative[..][f][..]` (an opaque function `D` cannot see into), is
**forward-differenced**: one evaluation of its components per unknown, with
increment `(|x_j| + 1) sqrt(eps)` -- `sqrt(2^-53)` at machine precision,
`2^(-p/2)` at `p` bits.  Before, such a system failed on its first step.

**System line search.** Each Newton step is backtracked on the residual
max-norm: a full step that increases it, or lands where the function is not
real (an ODE that blows up, a `Log` of a negative intermediate), is halved up
to 10 times, keeping the best trial.  At **WorkingPrecision -> p** a system
runs entirely in MPFR (values, Jacobian, elimination) and, once both goals
hold, polishes like the scalar Newton below, so it returns the working
precision rather than half of it; it used to ignore the option and return
machine numbers.

**Scalar line search (v0.6662).** The one-variable Newton iteration (real
and complex, machine and `WorkingPrecision -> p`) backtracks too, with an
Armijo test: a step is taken only if `|f|` falls by at least `10^-4 lambda`
of itself (`lambda` the fraction of Newton's step), and a step to a
point where `f` is not a number is halved from the last good point. When
the search finds no sufficient decrease, it stops at the last good point
with `FindRoot::lstol`, as the reference does.

**Scale-free line search (v0.7288, issue #178).** Every Newton iteration
(scalar and system, machine and `WorkingPrecision -> p`) shares one line
search: a step is first capped at `10 (|x| + 1)` (max-norms for systems), the
reference's bound, and a rejected trial is shortened by safeguarded quadratic
interpolation of the residual (a factor 2-10: 10 after an overflow, 2 after a
point outside `f`'s domain), until the step is within the step tolerance.
That tolerance, not a count of halvings, is what ends the search with `::lstol`.
A trial whose `|f|` is unchanged to the working precision is not a decrease.
Line-search trials no longer count against `MaxIterations`.
- `FindRoot[Exp[x] == 10^6, {x, 0}]` is `{x -> 13.8155}` and
  `FindRoot[3^x == 100000, {x, 0}]` is `{x -> 10.4795}`; both used to return the
  start point `0.` with `::lstol` (the first Newton step is 10^6 long and its
  ten halvings still overflowed). The iterates are the reference's: 10, 54.4
  (rejected), 14.44, 13.98, 13.83, ...
- `FindRoot[x^2 == 10^10, {x, 1}]` is `{x -> 100000.}`; the systems
  `FindRoot[{Exp[x] == 10^6, y == 1}, {{x, 0}, {y, 0}}]` (was `::nlnum`) and the
  `WorkingPrecision -> 30` and complex-start forms converge too.
- `FindRoot[Exp[x] == 10^200, {x, 0}]` stops at `0.` with `::lstol`, as the
  reference does: `|E^x - 10^200|` is `10^200` to machine precision for every
  `x` a capped step reaches, so the residual gives no direction.
- `FindRoot[Zeta[z], {z, 1 + 300 I}]` is `{z -> 0.5 + 299.84 I}` (it was
  `FindRoot::nlnum`: the full step ran out to `-6.3*10^13`, where `Zeta` is
  `ComplexInfinity`), and at `WorkingPrecision -> 30` it agrees with the
  reference to all 30 digits.
- From `2 + 100 I`, Newton heads for `Re z = +Infinity`, where `|Zeta| -> 1`
  without a sufficient decrease. It stops at `627.41 + 915.69 I` with
  `::lstol`, the reference's answer; it used to reach `10^189`.
- `ArcTan` from `1.5` and `x^(1/3)` from `1`, where undamped Newton diverges,
  now converge. `x^3 - 2 x + 2` from `0` (the 0 <-> 1 cycle) stops with
  `::lstol` near the local minimum of `|f|` at `Sqrt[2/3]`, as the reference
  does; before, undamped Newton reached the root `-1.769` by a lucky jump.

**Exponential regime.** Far from the root of a steep exponential residual,
`f = A E^(c x) + B` with `|A E^(c x)| >> |B|`, the Newton step `f/f'` is about
`1/c` whatever the distance, so Newton creeps.  The real scalar iteration
(machine and `WorkingPrecision`) fits that model to `f` and `f'` at the last two
points (`c = Log[f'_k/f'_(k-1)]/h`, accepted when `(f_k - f_(k-1))/(f'_k - f'_(k-1))`
is `1/c` to 1%) and, when Newton would advance less than half as far
(`t = 1 - c f/f' < 0.1`), steps to the model root `x + Log[t]/c` (at most
`Log[10^-12]/c` when `B` is lost in the rounding of `f`).  The step is subject
to the line search.  A quadratically converging Newton has `c f/f' -> 0`, so
ordinary problems keep their iterates.  `FindRoot[Exp[1000 x] - 2, {x, 1}]` is
`{x -> 0.000693147}` within the default 100 iterations (it was `::cvmit` at
`0.9`); likewise `Exp[50 x] - 3` from `2` and `Exp[-1000 x] - 2` from `-1`.
From `x = 1`, `Exp[-1000 x] - 2` has `f' = 0` in doubles and stops with
`FindRoot::jsing` at `x = 1.`.

**Real values.** A real search reads `x + 0. I`, or any complex value whose
imaginary part is round-off of its real part (`|im| <= 2^-(p-8) (|re| + 1)`),
as the real `x`; a genuinely complex value is still `FindRoot::nlnum`.

### Output

`{ var -> value }` for the scalar case, or
`{ var1 -> v1, ..., varN -> vN }` for a system -- the same `Rule`-list
form that `Solve` returns.

### Method dispatch

| Spec form                                  | Default method |
|--------------------------------------------|----------------|
| `{x, x0, xmin, xmax}` (4-element bracket)  | Brent          |
| `{x, x0, x1}` (two start points)           | Secant         |
| `{x, x0}` (single start), scalar           | Newton         |
| `{{x,x0},{y,y0},...}` (system)             | Newton         |

The `Method` option overrides this when explicit (`"Newton"`,
`"Secant"`, `"Brent"` or `"AffineCovariantNewton"`, with the sub-options
above).  `Method -> "Brent"` accepts either a 4-element bracket spec or a
2-start spec used as `[a, b]`; `"Secant"` takes a single start too;
`"AffineCovariantNewton"` starts from `x0` (the `xstart` of a bracket).

All three scalar methods run at the requested `WorkingPrecision`: with a
digit count above machine precision every value, step and convergence test
is an MPFR number, so a function far outside the double range (`L_1000` is
~1e867 near its largest zero) is handled like any other.  Brent stops when
`|f(b)| <= 10^-AccuracyGoal` and the next interpolation step is shorter than
`10^-AccuracyGoal + |b| 10^-PrecisionGoal` (that step is taken, and lands at
superlinear accuracy: full working precision under the default goals), or
when the bracket has shrunk to the goal **with** `|f(b)| <= 10^-AccuracyGoal`,
or to the working precision's resolution. The width goal alone no longer
stops it: for a steep function whose root lies closer to a singularity than
the absolute tolerance (`-Log[z - z0]` with the root 5e-9 above `z0`) it used
to return a point with `|f| ~ 1`.

**Machine overflow.** A machine-precision real solve whose function or
derivative value leaves the double range is rerun at 106 bits of MPFR and the
root returned as a machine number: `FindRoot[LaguerreL[1000, x], {x, 4002}]`
gives `{x -> 3943.25}` (`3943.247394845271`).  In that rerun an automatic
symbolic derivative is checked once against a central difference, and the
difference quotient is used when they disagree (the expanded
`D[LaguerreL[1000, x], x]` loses ~250 digits to cancellation there).

**Newton's stopping rule.** A point is accepted when both goals hold there:
the residual `|f(x)| < 10^-AccuracyGoal` and the step that arrived at it,
`|dx| < 10^-AccuracyGoal + |x| 10^-PrecisionGoal` (or `f(x)` is exactly 0).
A passed residual with a long arriving step takes one more step
(`FindRoot[Sin[x], {x, 3.}]` gives all 16 digits of Pi, not the 8 of the
iterate where `|f|` first fell under `10^-8`); a passed step test with a
failing residual keeps polishing until the residual passes, the step reaches
the working precision's resolution, the steps stop shrinking (the function's
evaluation noise, e.g. `|L_1000| ~ 1e867`), or 8 polishing steps have been
taken. The step test alone used to stop a start that was already within the
step tolerance after one step: `1 - x` at the largest zero of
`ChebyshevT[2001, x]` (`1 - Cos[Pi/4002] = 3.0811692774e-7`) came out as
`3.07990e-7`; it is now right to all the digits a double holds.
At machine precision a point that passes both tests is returned only when its
arriving step was already in the noise of `x` (16 ulps) or a step has been
taken since the step test first passed: the goals are half the working
precision, so that step can be ~`1e-8` long, and with a finite-difference
derivative (relative error ~`1e-8`, the `?NumericQ` black box around an `NSum`
or `NIntegrate`) `x` after it is still ~`1e-16` off. The root of
`1 + 2 NSum[(-1)^n Exp[-n^2 Pi^2 t], {n, 1, Infinity}] == 1/2` came back 8 ulps
(`1.8e-15`) from the double nearest it; one more evaluation pair now reaches it.

When the symbolic derivative `D[f, x]` cannot be reduced to a
numericalizable form — `D` returns an inert `Derivative[..]` head, as for
`Zeta'`, `HurwitzZeta`'s order derivative, `PolyGamma`, etc. — the Newton
iteration falls back to a **central finite-difference** derivative
(`(f(x+h) − f(x−h))/(2h)`) instead of failing with `nlnum`. At machine
precision `h = (|x| + 1) 10^-7` until Newton's steps become shorter than that,
then it follows them down to `(|x| + 1) √ε`, so the difference quotient tracks
the derivative at the root and the convergence is superlinear rather than
linear. This covers all
four scalar Newton kernels (real / complex × machine / MPFR), so e.g.
`FindRoot[Zeta[s] == 1.05, {s, 5}]` → `{s -> 4.61297}` and
`FindRoot[2^(-s)(Zeta[s] - Zeta[s, 3/2]) == 0, {s, 20 I}]` →
`{s -> 0.948962 + 20.3778 I}`.

**Stepping out of the domain.** A real Newton step (machine or MPFR) that
lands where `f` is not real -- `Log[x] - 1 + x/100` from `x = 20` overshoots to
`x < 0` -- is halved back from the last good iterate, up to 10 times, instead
of ending the solve with `FindRoot::nlnum`.

### Complex roots

`FindRoot` automatically engages a complex Newton inner loop when the
starting value evaluates to a `Complex` with non-zero imaginary part.
At machine precision this uses `double complex` arithmetic; at
arbitrary precision the iteration runs on an `(mpfr_t re, mpfr_t im)`
pair and the codebase's existing MPFR-complex transcendental paths
(in `numeric.c`, `trig.c`, `logexp.c`) supply `Sin`, `Exp`, `Zeta`,
etc.

### Options

| Option              | Default        | Effect |
|---------------------|----------------|--------|
| `Method`            | `Automatic`    | `"Newton"`, `"Secant"`, `"Brent"`, `"AffineCovariantNewton"`, or `Automatic`; `{name, "sub" -> v, ..}` for the sub-options above. |
| `WorkingPrecision`  | `MachinePrecision` | `MachinePrecision`, or a positive digit count -- Integer, Rational or Real, so the `100.` that `N` makes of `100` is accepted (>= ~16 routes through MPFR). |
| `MaxIterations`     | `100`          | Iteration limit: a positive integer, an integer-valued Real, or `Infinity`. |
| `AccuracyGoal`      | `Automatic`    | Digit count `n` ⇒ the residual goal `|f| < 10^{-n}` (and the absolute part of the step goal). `Infinity` disables this criterion. `Automatic` resolves to `WorkingPrecision/2`. |
| `PrecisionGoal`     | `Automatic`    | Digit count `n` ⇒ the step goal `|step| < 10^{-AccuracyGoal} + |x| * 10^{-n}`; Newton accepts a point where both goals hold (see the stopping rule above).  Same defaults / specials as `AccuracyGoal`. |
| `DampingFactor`     | `1`            | Multiplier on the Newton step.  Useful for repeated roots (set to the multiplicity for quadratic convergence). |
| `Jacobian`          | `Automatic`    | `"Symbolic"` (the default `D`), `"FiniteDifference"` (every derivative differenced), or an `n x n` matrix for `n` equations -- `{{d}}` for one equation, or the bare expression `d` -- overriding the call to `D[]`.  Entries are evaluated per point, so they need only be numeric once the variables have values (`g[x]` with a `?NumberQ` guard).  Any other shape: `FindRoot::jacsh`. |
| `Compiled`          | `Automatic`    | `True` / `Automatic`: the function and its derivatives run as compiled programs where they lower; `False`: interpreter only. |
| `StepMonitor`       | `None`         | A held expression evaluated after each step, with the variables bound to the new iterate. |
| `EvaluationMonitor` | `None`         | A held expression evaluated each time `f` (or any of its derivatives) is evaluated (the compiled fast path is bypassed so every evaluation is seen). A `Throw` or `Abort[]` from either monitor, or from `f` itself, unwinds `FindRoot` (`Catch[FindRoot[x^2 - 2, {x, 1}, EvaluationMonitor :> Throw["r"]]]` is `"r"`; until 2026-12-23 the root came back); no further user code runs after it and no convergence message is issued. |

The scalar option values (`Method`, `WorkingPrecision`, `MaxIterations`,
`AccuracyGoal`, `PrecisionGoal`, `DampingFactor`) are evaluated before use, so
`MaxIterations -> 2 n` works inside `Block`/`Module`; `Jacobian` and the
monitors stay held.

**Equations that evaluate to True or False (v0.7481, issue #294).** An
equation `lhs == rhs` is solved as the residual `lhs - rhs`. That only works
while it is still an equation. `g[t] == g[t]`, `Cos[t] == Cos[t]` and `1 == 1`
evaluate to `True`; their residual is identically zero, so the start point was
returned as a root. Each `Equal` is now evaluated first, inside
`Block[{vars}, ...]` (an indexed variable `c[1]` blocks `c`, so a global value
of a search variable cannot decide it) and quietly. If it gives `True` or
`False`, the call stays unevaluated:

- `FindRoot::nlnum` when every equation is Boolean: a scalar equation, every
  member of a system, or a whole vector equation such as
  `{x, y} == {x, y}`;
- `FindRoot::eqlist` when only some members of a list are Boolean
  (`{x == x, y^2 == 2}`);
- `FindRoot::nveq` when a member of a conjunction is (`x + y == 3 && x == x`).

The check reads the equations as written, before `{a, b} == {c, d}` is threaded,
so a vector equation is judged as one equation: `{x^2, y} == {2, y}` is still
solved (`{x -> 1.41421, y -> 1.}`), as in the reference. A literal zero residual
(`FindRoot[0, {t, 3}]`) and an equation that is zero only numerically
(`Sin[t]^2 + Cos[t]^2 == 1`) are not Boolean and are still accepted.

### Diagnostics (stderr)

| Tag         | Triggered when |
|-------------|----------------|
| `FindRoot::argt`    | Wrong arg count. |
| `FindRoot::ivar`    | Malformed variable spec. |
| `FindRoot::nlnum`   | `f` or its derivative did not evaluate to a number (after the step backtracking above), or every equation evaluates to `True`/`False`. |
| `FindRoot::eqlist`  | Some, but not all, members of a list of equations evaluate to `True`/`False`. |
| `FindRoot::nveq`    | A member of a conjunction `e1 && e2 && ...` evaluates to `True`/`False`. |
| `FindRoot::systno`  | The equations' widths do not add up to the number of variables. |
| `FindRoot::cvmit`   | `MaxIterations` exhausted (the last iterate is still returned). |
| `FindRoot::noconv`  | Divergence (non-finite step), or a horizontal secant. |
| `FindRoot::jacsh`   | A `Jacobian` that is not an `n x n` matrix for `n` equations. |
| `FindRoot::bbrac`   | `Method -> "Brent"` without two real starting values that bracket the root of a univariate real function (the call stays unevaluated). |
| `FindRoot::precw`   | A machine number in the function at a higher `WorkingPrecision` (the function is lifted; once per call). |
| `FindRoot::jsing`   | A singular Jacobian whose linearised equations are inconsistent (the point reached is returned). |
| `FindRoot::lstol`   | The line search (or `AffineCovariantNewton`'s damping) found no sufficient decrease. |
| `FindRoot::moptx` / `::sctl` / `::iopnm` / `::idf` | A `Method` sub-option that is unknown / a bad `StepControl` / a bad `UpdateJacobian` / a bad `InitialDampingFactor` (the default is used). |
| `FindRoot::copt`    | A `Compiled` value other than `True`, `False`, `Automatic`, or a list of `True` or `False` and options. |
| `Jacobian::optx`    | An unknown sub-option of `Jacobian -> {"FiniteDifference", ..}` or `{"Symbolic", ..}`. |
| `FindRoot::badopt`  | Unknown option name or invalid value. |
| `FindRoot::badmeth` | Unknown `Method` value. |
| `FindRoot::vecvar`  | Vector-valued variable spec (deferred to a follow-up). |

### Examples

```mathematica
In[1]:= FindRoot[Sin[x] + Exp[x], {x, 0}]
Out[1]= {x -> -0.588533}

In[2]:= FindRoot[Cos[x] == x, {x, 0}]
Out[2]= {x -> 0.739085}

In[3]:= FindRoot[{y == Exp[x], x + y == 2}, {{x, 1}, {y, 1}}]
Out[3]= {x -> 0.442854, y -> 1.55715}

In[3b]:= g[a_?NumericQ, b_?NumericQ] := {a^2 + b - 3, a - b^2 + 1};
          FindRoot[g[a, b] == {0, 0}, {{a, 1.2}, {b, 1.1}}]
Out[3b]= {a -> 1.22777, b -> 1.49257}

In[4]:= FindRoot[Sin[x], {x, 3}, WorkingPrecision -> 50]
Out[4]= {x -> 3.1415926535897932384626433832795028841971693993751}

In[5]:= FindRoot[(Cos[z + I] - 2) (z + 2), {z, 1.0 + 0.1 I}]
Out[5]= {z -> -3.1302*10^-27 + 0.316958 I}

In[6]:= FindRoot[Cos[x] - x, {x, 0, 1}, Method -> "Brent"]
Out[6]= {x -> 0.739085}

In[7]:= FindRoot[x^2 - 2, {x, 1.0, 2.0}, Method -> "Secant"]
Out[7]= {x -> 1.41421}

In[8]:= FindRoot[(x - 1)^3, {x, 0.5}, DampingFactor -> 3]
Out[8]= {x -> 1.0}
```

## Minimize / Maximize

**MinValue, MaxValue, ArgMin, ArgMax (review 2, section 7).** `MinValue[f, x]` /
`MaxValue[f, x]` are the value part of the `Minimize` / `Maximize` answer and `ArgMin` /
`ArgMax` the point (`ArgMin[f, {x, y}]` is `{x0, y0}`); they take every form `Minimize`
takes (constraints, domains) and stay unevaluated when it does. `Protected`.

**Smooth transcendental and periodic univariate objectives (review 2, section 7).** An
unconstrained univariate objective built from `x`, constants, `Plus`, `Times`, integer powers,
`c^g` with `c > 0` (so `Exp`), `Sin`, `Cos`, `Sinh`, `Cosh`, `Tanh`, `Sech` and `ArcTan` -- the
class continuous on the whole real line -- now has a stage after the polynomial one:
`Minimize[Exp[x] + Exp[-x], x]` is `{2, {x -> 0}}`, `Maximize[Sin[x], x]` is
`{1, {x -> Pi/2}}`, `Minimize[Cos[x] + Cos[2 x], x]` is `{-9/8, {x -> -Pi + ArcTan[Sqrt[15]]}}`.
The candidates are `Solve[f' == 0, x, Reals]`. A family `a + T C[k]` with real `T` is accepted
only when `f` is `T`-periodic (`PossibleZeroQ[f[x + T] - f[x]]`), so its representative stands
for every member; a family with an imaginary period keeps its one real member, if any. With no
family, `Limit[f, x -> +-Infinity]` decides boundedness and attainment, and each limit is
confirmed numerically at `|x| = 10^2, 10^3, 10^4` before it is used (`-Infinity` gives
`Minimize::natt` and `{-Infinity, {x -> Indeterminate}}`). Because `Solve` may miss solutions
(`Solve::ifun`), the answer is checked against 4001 samples over a period or over a window
around the candidates, and any sample below it abandons the stage. It declines rather than
guesses: an infimum that is not attained (`Exp[x]`), infinitely many non-periodic critical
points (`x + 2 Sin[x]`), a critical equation `Solve` cannot do (`x^2 + Cos[x]`), parameters, or
a limit that fails its numeric confirmation all leave the call unevaluated.

**Audit wave 6.** A radical objective that is rational in the adjoined radicals takes the rational reformulation: `Minimize[(x^2 + 3)/Sqrt[x^2 + 2], x]` is `{3/Sqrt[2], {x -> 0}}`. A univariate `Max` / `Min` (`(a + b +- Abs[a - b])/2`) or a continuous two-piece `Piecewise` objective is rewritten in `Abs` and solved by the breakpoint method: `Maximize[Max[-x^2, -1], x]` is `{0, {x -> 0}}`, `Maximize[Piecewise[{{x, x < 1}}, 2 - x], x]` is `{1, {x -> 1}}`.


**Audit wave 4.** `Minimize[{f}, x]` and `Minimize[{f, True}, x]` are the unconstrained problem; `Minimize[{f, False}, x]` is `Minimize::infeas` with `{Infinity, {x -> Indeterminate}}` (`-Infinity` for `Maximize`).


`Minimize[f, x]`, `Minimize[f, {x, y, ...}]`, `Minimize[{f, cons}, vars]` and
`Minimize[..., dom]` find an **exact global** optimum of `f`, the symbolic
counterpart to `NMinimize`/`NMaximize`. Attributes: `Protected` (not `HoldAll`,
matching Mathematica — the variables are unbound symbols that evaluate to
themselves, so the objective and constraints arrive in symbolic form and the
engine works by value-preserving substitution).

The result is `{f_opt, {x -> x_opt, ...}}` with **exact** values (Integer,
Rational, radical, or `Root[...]`). With inexact (approximate) input Minimize
automatically calls `NMinimize`. `Maximize` reuses the whole engine by
minimizing `-f` and negating the reported value.  The variables are real: an
equality `x == c` with `c` a non-real number is infeasible (`Maximize::infeas`,
`{-Infinity, {x -> Indeterminate}}`).

The whole call runs under a time budget: one wall-clock deadline is anchored
when it starts and **every** internal `Solve`/`Reduce`/`FindInstance` probe, in
every stage of the cascade (rational reformulation, separable split, KKT,
compact-region shortcut, certificate, quantifier elimination, integer box), is
handed only the time left — so a quantifier-elimination blow-up, or a problem
with many probes, declines gracefully rather than hanging. The budget is the
`TimeConstraint -> t` option (seconds of process CPU time, like `Simplify`'s
and `Integrate`'s: which stage answers must not depend on machine load;
default `30`; `TimeConstraint -> Infinity` removes it). A declined call is remembered for the rest of the
top-level evaluation, so the evaluator's re-examination of the unevaluated
`Minimize[...]` does not repeat the search (it used to run about three times,
tripling the decline); a decline forced by an *enclosing* `TimeConstrained` is
not remembered.

Radical answers are presented in simplified form: the value and each
coordinate are replaced by the smallest (by `LeafCount`) of the raw form,
`Together` and `Expand` — exact identities — so
`Minimize[{x^2+y^2, (x-2)^2+(y-3)^2<=1}, {x,y}]` is
`{14 - 2 Sqrt[13], {x -> 2 - 2/Sqrt[13], y -> 3 - 3/Sqrt[13]}}` rather than a
sum of squared surds over `169`. `Root[...]` values are left as they are.

Special return forms:

| Outcome | Return | Message |
|---|---|---|
| finite optimum attained | `{f_opt, {x -> x_opt, ...}}` | — |
| unbounded | `{-Infinity, {x -> Indeterminate, ...}}` (Maximize: `{Infinity, ...}`) | `Minimize::natt` |
| infeasible (empty region) | `{Infinity, {x -> Indeterminate, ...}}` (Maximize: `{-Infinity, ...}`) | `Minimize::infeas` |

### Soundness

Every reported result is backed by an exact decision procedure; when a case
cannot be decided exactly the expression is **left unevaluated** rather than
guessed. The oracles are `Solve[..., Reals]` / the zero-dimensional engine (the
candidate set), the FLINT qqbar sign oracle (exact ordering of candidate
values), and `Reduce[..., Reals]` (the global lower-bound certificate and
region emptiness). A numeric answer is returned only for inexact *input*, via
`NMinimize` — a stochastic global search is never substituted in as a disguised
exact result.

### What this release handles

- **Univariate polynomial** objectives. The derivative is solved for its real
  stationary points and the objective is compared exactly across them; the
  degree parity and leading-coefficient sign decide boundedness and attainment
  (an odd degree, or an even degree with a negative leading coefficient, is
  unbounded below).
- **Multivariate polynomial** objectives with **isolated** critical points
  (the gradient system is solved over the Reals; a global lower-bound
  certificate `f >= f_opt` is proved with `Reduce`).
- **Polynomial objectives under polynomial constraints over the Reals**
  (equalities `==` and inequalities `<, <=, >, >=`, their `&&` combinations and
  chained `a <= g <= b`). Candidates come from KKT / active-set enumeration on
  the closure of the region; the optimum is confirmed by the Reduce lower-bound
  certificate and must be attained in the original (strict) region. Small
  **linear programs** fall out as the degenerate case. The active-set
  enumeration has no fixed cap on the number of inequalities: only active sets
  of at most `n` constraints (`n` variables) are solved — a larger one has
  linearly dependent gradients, so its multipliers are never isolated — and the
  singular-point enumeration stops at `n + 1`, every larger set's points being
  among those of its `(n+1)`-subsets. The work is polynomial, `O(m^n)` in the
  number `m` of inequalities, instead of `2^m`, and is bounded by the deadline.
  When every constraint is affine, boundedness of the region (the premise of the
  compact-region shortcut) is decided from the recession cone `{d : E d == 0,
  A d <= 0}` with `2n` linear existential probes, in milliseconds, instead of the
  quadratic large-ball probe (which took seconds on a three-variable LP and
  timed out on an unbounded plane). For a pure single-equality
  problem over a **compact** variety the certificate is replaced by an
  extreme-value argument (the global optimum is the least of the enumerated
  regular Lagrange points and the variety's singular points, once a rational ball
  probe proves boundedness) — this solves **irrational-algebraic** optima such as
  `Minimize[{x^2+y^2, (x-2)^2+(y-3)^2==1}, {x,y}]` -> `14 - 2 Sqrt[13]`, which the
  Reduce certificate alone cannot decide. For the inequality-constrained and
  multi-equality cases the certificate instead **clears the radicals** in the
  candidate optimum to a rational-coefficient system (each `Sqrt`/root becomes a
  fresh variable with its defining relation), which the CAD can decide — so
  `Minimize[{x^2+y^2, (x-2)^2+(y-3)^2<=1}, {x,y}]` also returns `14 - 2 Sqrt[13]`.
- **Radical / fractional-power objectives and constraints**, polynomialized by
  adjoining a fresh real variable per radical (`Power[g, p/q]` -> `u^p` with
  `u^q == g && u >= 0`, which also pins the real principal branch `g >= 0`), then
  solved as the enlarged polynomial problem:
  `Minimize[{Sqrt[x+Sqrt[x]]+Sqrt[x-Sqrt[x]], x>=1}, x]` -> `{Sqrt[2], {x->1}}`.
  A fractional power that substitutes to a very high constraint degree (e.g.
  `x^(2/3)` with `x^4+y^4<=1` -> `a^12+b^12`) is beyond the real CAD and declines.
- **Univariate `Abs` / piecewise-polynomial objectives** (`Abs[g]` with `g`
  polynomial): the objective is minimized exactly over the sign cells of the `Abs`
  arguments — `Minimize[Sum[Abs[x-i^2], {i,1,10}], x]` -> `{275, {x->25}}`,
  `Minimize[x^2+Abs[x-2], x]` -> `{7/4, {x->1/2}}`, with unboundedness detected on
  the end pieces. With constraints in the one variable (also for `Max`, `Min` and
  continuous `Piecewise`, rewritten in `Abs`), the constraints are reduced to a
  union of intervals and the least value over the finite ends, the interior
  breakpoints and the pieces' stationary points is taken exactly:
  `Minimize[{Abs[x-1]+Abs[x-2]+Abs[x-6], -20<=x<=20}, x]` -> `{5, {x->2}}`,
  `Maximize[{Abs[x^2-4]+x, -3<=x<=3}, x]` -> `{8, {x->3}}`,
  `Minimize[{Abs[x], x<=-2 || x>=1}, x]` -> `{1, {x->1}}`. A semi-infinite
  interval reads unboundedness off its end piece (`Maximize[{Abs[x], x>=0}, x]`
  -> `{Infinity, {x->Indeterminate}}` with `::natt`); an infimum reached only at
  an excluded strict end (`Minimize[{Abs[x-1], x>3}, x]`) is left unevaluated.
- **Exact `Integers`-domain optimization over a bounded region** (3rd argument
  `Integers`): equality (Diophantine) regions via `Solve[cons, vars, Integers]`,
  inequality regions by enumerating the integer box whose per-variable range is
  bounded by the continuous relaxation. `Minimize[{x+y, x^2+y^2==25}, {x,y},
  Integers]` -> `{-7, {x->-4, y->-3}}`; `Minimize[{x^2+y^2, x+y>=3 && 0<=x<=5 &&
  0<=y<=5}, {x,y}, Integers]` -> `{5, {x->2, y->1}}`; the 0/1 knapsack
  `Maximize[{60a+100b+120c, 10a+20b+30c<=50 && 0<=a<=1 && 0<=b<=1 && 0<=c<=1},
  {a,b,c}, Integers]` -> `{220, {a->0, b->1, c->1}}`. An unbounded or
  undecidable integer region (e.g. `x^3+y^3+z^3==33`), an unconstrained integer
  objective, or a mixed integer/continuous problem declines.
- **Unconstrained multivariate polynomials with a positive-dimensional
  (non-isolated) minimizer set** — a flat valley where the minimum is achieved
  along a whole curve or surface, so the gradient system has infinitely many
  real solutions and the isolated-critical-point method above finds no candidate
  (`Solve::nsdim`). The global infimum is read directly off real quantifier
  elimination, `Reduce[ForAll[{vars}, f >= b], {b}, Reals]` (the infimum may be
  an algebraic `Root`), and a minimiser is realised by one of two verified
  strategies: `FindInstance[f == v, {vars}, Reals]` when `v` is rational / a
  simple surd, otherwise by pinning all but one variable to a trial constant and
  minimising the univariate polynomial slice (which yields a clean single-`Root`
  minimiser, unlike `Solve[f == v]` whose nested `Root` the engine cannot
  zero-test). The point is verified to attain `v` exactly.
  `Minimize[(x y - 3)^2 + 1, {x, y}]` -> `{1, {x -> -1, y -> -3}}` (the value `1`
  all along `x y == 3`); `Minimize[(x y - 3)^4 - x y + 1, {x, y}]` ->
  `{Root[256 #^3 + 1536 #^2 + 3072 # + 2075 &, 1], {x -> Root[4 #^3 - 36 #^2 +
  108 # - 109 &, 1], y -> 1}}` (an algebraic infimum);
  `Minimize[(x^2 - 2 y)^2 - x^2 + 2 y - 1, {x, y}]` -> `{-5/4, {x -> 0, y ->
  -1/4}}`. An objective unbounded below (QE returns `False`) reports `-Infinity`
  with `Minimize::natt`. The query stays in the CAD's regime for two variables;
  a three-variable flat valley, or an infimum `Reduce` leaves unevaluated,
  declines.

- **Separable (variable-disjoint) unconstrained objectives** are decomposed into
  blocks and the block minima summed, so a flat additive objective (e.g. a
  separable quartic sum) avoids the multivariate certificate entirely. A constant
  multiple `c (g1 + g2 + ...)` is distributed first, so the halved
  Styblinski–Tang `Minimize[(st[x]+st[y]+st[z])/2, {x,y,z}]` splits too (about
  15 ms; it used to run the three-variable certificate for minutes).
- **Compact (bounded + closed) feasible regions of any shape.** When the closure
  is provably bounded and the KKT + Fritz–John singular enumeration is complete,
  the global minimum is the least candidate by the extreme-value theorem — no
  lower-bound certificate — so an irrational `Root` optimum on a compact curve
  (sphere ∩ cylinder) or a rational optimum on a high-degree region (a sextic
  over the simplex) is decided.
- **Equality-constraint variable elimination.** An equality pinning a variable to
  an expression free of it is substituted out, reducing the dimension
  (`x==t, y==t², z==t³` collapses a distance problem to a univariate one).
- **Rational-function objectives** `p/q`, reformulated as
  `Minimize[w, cons && p - w*q == 0 && q(>|<)0]` once `q`'s strict sign on the
  feasible region is proved. A pole on an **open** boundary is admitted:
  `Minimize[{(x^2+1)/(x+1), x > -1}, x]` -> `{-2 + 2 Sqrt[2], {x -> -1 + Sqrt[2]}}`;
  an infimum approached at the pole is never reported (the minimiser must
  satisfy the strict constraints), and a denominator of indefinite sign on the
  region declines. A denominator free of the variables (`(x^2+y^2-2x)/4`) is
  treated as a polynomial with a constant coefficient.
- **Integers domain via the `Element[{vars}, Integers]` spelling** (covering
  every variable; a partial membership is mixed and declines), including an
  infinite parametric Diophantine family with a coercive objective (bounded via
  the ellipsoid `{Q <= B}`).
- **Constrained general unboundedness / positive-dimensional minima via QE**
  (`Reduce[ForAll[{vars}, cons ⇒ f >= b], {b}, Reals]`, with the witness verified
  to both attain `b` and satisfy the constraints): the cases the real CAD can
  decide — e.g. `Minimize[{x + y, x <= y^2}, {x, y}]` -> `-Infinity`.

### Deferred (declines, never guesses)

Transcendental closed forms; parametric answers as `Piecewise` over symbolic
parameters; **mixed integer / continuous** optimisation and integer regions whose
`Reduce`/`Solve` the engine cannot bound; **constrained positive-dimensional
minimizer sets whose `Reduce[ForAll[…]]` the CAD/QE engine leaves unevaluated**
(the decidable cases are handled above); `MinValue`/`ArgMin`-style value-only
heads; vector variables and vector inequalities; unconstrained sums of
multivariate radicals.

### Examples

```
In[1]:= Minimize[2 x^2 - 3 x + 5, x]
Out[1]= {31/8, {x -> 3/4}}

In[2]:= Minimize[Expand[(x - 1) (x - 2) (x - 4) (x - 7) (x - 9) (x - 10)], x]
Out[2]= {-35721/64, {x -> 11/2}}

In[3]:= Minimize[x^3, x]
        Minimize::natt: The minimum is not attained at any point satisfying the given constraints.
Out[3]= {-Infinity, {x -> Indeterminate}}

In[4]:= Minimize[x^2 + y^2, {x, y}]
Out[4]= {0, {x -> 0, y -> 0}}

In[5]:= Minimize[{x + y, x^2 + y^2 <= 1}, {x, y}]
Out[5]= {-Sqrt[2], {x -> -1/Sqrt[2], y -> -1/Sqrt[2]}}

In[6]:= Minimize[{2 x + 3 y - z,
          1 <= x + y + z <= 2 && 1 <= x - y + z <= 2 && x - y - z == 3}, {x, y, z}]
Out[6]= {3, {x -> 2, y -> -1/2, z -> -1/2}}

In[7]:= Minimize[{x + y, x^2 < -1}, {x, y}]
        Minimize::infeas: The constraints are infeasible; the feasible region is empty.
Out[7]= {Infinity, {x -> Indeterminate, y -> Indeterminate}}

In[8]:= Maximize[-x^2, x]
Out[8]= {0, {x -> 0}}

In[9]:= Minimize[2.5 x^2 - 3 x, x]         (* inexact input -> NMinimize *)
Out[9]= {-0.9, {x -> 0.6}}

In[10]:= Minimize[(x y - 3)^2 + 1, {x, y}]   (* flat valley along x y == 3 *)
Out[10]= {1, {x -> -1, y -> -3}}
```

**Wave 5 (2026-11).** A numeric variable (`Minimize[x^2, 3]`) is `::ivar`.

## Audit wave 4 notes

- **PDEClassify.** A third- or higher-order equation is declined (unevaluated); the variables may be listed in any order.

## $TragerCascadeBudget, $BronsteinCascadeBudget

`$TragerCascadeBudget` and `$BronsteinCascadeBudget` are the CPU-time budgets,
in seconds, of the Trager and Bronstein stages of the `Automatic` `Integrate`
cascade (`src/calculus/integrate.c`). Both default to `10`. They are ordinary
unprotected symbols, so `Block` or a plain assignment changes them. A positive
Integer or Real sets the budget, and `Infinity` removes it. Any other value falls
back to the default (`cascade_budget`).

- **Where the stages run.** Both are decision procedures, so they run early in
  the cascade (stages `08b Trager` and `08c Bronstein`), each behind a structural
  gate (``Integrate`CascadeGateQ``). The Trager gate admits an x-dependent radical
  and only rational operations and powers. The Bronstein gate admits a radical
  whose radicand contains a `Log`/`Exp` kernel of `x`.
- **A budget expiry defers the stage; it does not decline it.** The stage runs
  under `TimeConstrained[..., budget]`. When the time runs out, the cascade moves
  on to the cheaper later stages (`ParallelMixedTower`, `GeneralisedGoursat`). If
  none of them closes the integrand, `try_cascade_resumed` reruns the method
  **with no limit** at stage `17b Trager/Bronstein resumed`, before
  `ParallelMixedSpecial`. That way an elementary answer is still preferred to a
  special-function one. The resume happens only at the outermost `Integrate`, so
  a speculative nested sub-integral still declines promptly. The user's own
  `TimeConstrained` bounds the resumed run as usual.
- `$BronsteinCascadeBudget` also bounds the whole-integrand Bronstein decision
  that `Linearity` tries when its term-by-term answer brought in a special
  function. An expiry there keeps the special answer.
- An explicit `Method -> "Trager"` or `Method -> "Bronstein"` is never budgeted.

```mathematica
In[1]:= {$TragerCascadeBudget, $BronsteinCascadeBudget}
Out[1]= {10, 10}

In[2]:= Block[{$TragerCascadeBudget = 1}, Integrate[(2 x^3 - 1)/Sqrt[x^4 - 2 x], x]]
Out[2]= Sqrt[-2 x + x^4]

In[3]:= Block[{$TragerCascadeBudget = Infinity, $BronsteinCascadeBudget = Infinity}, Integrate[(1 + Log[x])/Sqrt[x Log[x]], x]]
Out[3]= 2 Sqrt[x Log[x]]

In[4]:= {Integrate`CascadeGateQ["Trager", x/Sqrt[x^4 + 1], x], Integrate`CascadeGateQ["Bronstein", Sin[x] Sqrt[Log[x]], x]}
Out[4]= {True, False}
```

## InverseLaplaceTransform
- `InverseLaplaceTransform[F, s, t]`, a program in `src/internal/Transforms.m` (read on first use).
  A list `F` is threaded over (`InverseLaplaceTransform[{1/s, 1/s^2}, s, t]` is `{1, t}`);
  `InverseLaplaceTransform[F, {s1, s2, ...}, {t1, t2, ...}]` inverts one variable at a time; the
  option `Assumptions` is added to `$Assumptions` (`Exp[-k Sqrt[s]]` with `Assumptions -> k > 0`
  drops its `ConditionalExpression`), other options are accepted and change nothing.
  `F` is split into terms (linearity; factors free of `s` come out) and each term is inverted by,
  in order:
  1. delays and geometric series of delays (issue #227). Every exponential whose exponent has a
     part linear in `s`, `E^(a s + rest)`, is a shift (hyperbolic functions of a linear argument
     are first written as exponentials; `rest` -- a constant, `-Sqrt[s]` -- stays with the
     transform). The coefficients `a` must be commensurable, with unit `w > 0` (a symbolic `w` is
     taken positive, as for `E^(-a s)/s -> HeavisideTheta[t - a]`); with `z = E^(-w s)`, `F` is
     factored *exactly* as `Sum_j z^j c_j(s)/(D(z) Ds(s))`. A denominator factor holding both
     `z` and `s` (`1/(s + E^-s)`), an exponential inside another function (`Log[1 + E^-s]`) or
     an advance (`D(0) = 0`: `E^(2 s)/s`) is a decline -- an exponential is never dropped. With
     `g_j = L^-1[c_j/Ds]` and `1/D(z) = Sum_l a_l z^(m l)`,
     `f(t) = Sum_j Sum_l a_l g_j(t - (j + m l) w)`, for each `t` a finite sum to
     `Floor[(t - j w)/(m w)]`:
     - `D = 1`, a plain delay: `HeavisideTheta[t - c] g(t - c)` (a `DiracDelta` term carries no
       `HeavisideTheta`: `E^(-s)` gives `DiracDelta[-1 + t]`);
     - `D = d0 + dm z^m` (the periodic and alternating transforms `F/(1 -+ E^(-T s))`):
       `a_l = (-dm/d0)^l/d0`; a squarefree `D` dividing some binomial `z^M - c` is first
       multiplied up to it (`(1 - z)(1 + z^2) -> 1 - z^4`); any other `D` takes `a_l` from the
       residues of `z^(-l-1)/D` at its roots;
     - the sum over `l` is closed by `Sum` with a symbolic upper limit and `Floor` substituted
       (one that does not close stays a `Sum` to `Floor[...]`); a `HeavisideTheta[t - j w]` is
       added only where the closed form would not vanish before the first jump;
     - the `DiracDelta` part of `g_j` gives an unevaluated comb
       `Sum[a_K[1] DiracDelta[t - ...], {K[1], 0, Infinity}]`.

     | `F(s)` | `f(t)` |
     |---|---|
     | `1/(s (1 + E^(-s)))` | `(1 + (-1)^Floor[t])/2` (square wave) |
     | `1/(s^2 (1 + E^(-s)))` | `(1 + 2 t - (-1)^Floor[t] (1 - 2 t + 2 Floor[t]))/4` |
     | `1/(s (1 - E^(-s)))` | `1 + Floor[t]` (staircase) |
     | `E^s/(E^s - 1)` | `Sum[DiracDelta[t - K[1]], {K[1], 0, Infinity}]` |
     | `1/(s (1 - E^(-s))^2)` | `(1 + Floor[t]) (2 + Floor[t])/2` |
     | `1/((s^2 + 1) (1 - E^(-Pi s)))` | `(Sin[t] + Sin[t - Pi Floor[t/Pi]])/2` (half-wave) |
     | `Sech[s]/s` | `1 + (-1)^Floor[(t - 1)/2]` |
     | `E^(-s) E^(-Sqrt[s])` | `HeavisideTheta[t - 1] E^(-1/(4 (t - 1)))/(2 Sqrt[Pi] (t - 1)^(3/2))` |

     These are the right-continuous values for `t > 0`; the reference writes the same functions
     as Fourier series over the poles `s = (2 n + 1) Pi I/T` (resp. `2 n Pi I/T`) in an
     `Inactive[Sum]`. The forward `LaplaceTransform` of the `Floor` forms gives the input back;
  2. a rational function: the polynomial part gives `DiracDelta[t]` and its derivatives
     (`InverseLaplaceTransform[s, s, t]` is `DiracDelta'[t]`), the proper part the sum of the
     residues of `F E^(s t)` (each a substitution into the derivatives of `(s - p)^k F`, no
     limits), restated in real form by `ComplexExpand` (also when the poles are roots of `-1` of
     order 3, 4 or 6: `1/(s^3 + 1)`). Symbolic parameters are taken real, as
     the reference does: `1/(s^2 + a^2)^2` gives `-(t Cos[a t])/(2 a^2) + Sin[a t]/(2 a^3)`;
     With inexact (Real) coefficients the roots are only approximate, so each `(s - p)^k F` is
     formed from the factored denominator (numerator over the leading coefficient times the other
     roots' factors) rather than by `Cancel`, and conjugate-pair results are returned as a real
     expression (`(2.5 s + 1.0)/(s^2 + 3.0 s + 7.0)` gives
     `(2.5 Cos[2.17945 t] - 1.26179 Sin[2.17945 t])/E^(1.5 t)`);
  3. the table, after normalising the argument: for each linear `k s + m` in `F` (and each
     quadratic `s^2 + b s + c`, completed to a square) `F(s) = G(k s + m)` is tried, with
     `L^-1[G(k s + m)] = (1/k) E^(-m t/k) g(t/k)` -- the shift and scaling rules. The table:

     | `F(s)` | `f(t)` |
     |---|---|
     | `s^-nu` (`nu` symbolic or `> 0`) | `t^(nu - 1)/Gamma[nu]` |
     | `Log[s]/s` | `-EulerGamma - Log[t]` |
     | `1/(Sqrt[s] (s - c))` | `E^(c t) Sqrt[t] Erf[Sqrt[c t]]/Sqrt[c t]` |
     | `E^(-k Sqrt[s])` | `k E^(-k^2/(4 t))/(2 Sqrt[Pi] t^(3/2))` |
     | `E^(-k Sqrt[s])/s` | `Erfc[k/(2 Sqrt[t])]` |
     | `E^(-k Sqrt[s])/Sqrt[s]` | `E^(-k^2/(4 t))/(Sqrt[Pi] Sqrt[t])` |
     | `1/Sqrt[s^2 + a^2]` | `BesselJ[0, a t]` |
     | `s/(s^2 + a^2)^(3/2)` | `t BesselJ[0, a t]` |
     | `1/(s^2 + a^2)^(3/2)` | `t BesselJ[1, a t]/a` |
     | `1/(Sqrt[s] + a)` | `1/Sqrt[Pi t] - a E^(a^2 t) Erfc[a Sqrt[t]]` |
     | `E^(k/s)/s^(nu + 1)`, `Re nu > -1` | `(t/k)^(nu/2) BesselI[nu, 2 Sqrt[k t]]` |
     | `E^(-k/s)/s^(nu + 1)`, `Re nu > -1` | `(t/k)^(nu/2) BesselJ[nu, 2 Sqrt[k t]]` |

     For a negative `a^2` the Bessel pairs are written with `BesselI`: `1/Sqrt[s^2 - a^2]` gives
     `BesselI[0, a t]`, and `1/Sqrt[s (s + 1)]` (a quadratic given as a product is completed to a
     square too) gives `E^(-t/2) BesselI[0, t/2]`. The `E^(-k Sqrt[s])` pairs need `k > 0`; when that is not decided the answer is
     `ConditionalExpression[f, k > 0]`, as the reference gives it;
  4. differentiation in `s`: when `F' ` inverts and `F -> 0` as `s -> Infinity`,
     `f = -L^-1[F']/t` (`ArcTan[a/s]` gives `Sin[a t]/t`, `Log[(s + a)/(s + b)]` gives
     `(E^(-b t) - E^(-a t))/t`, `Log[1 + a^2/s^2]` gives `(2 - 2 Cos[a t])/t`); also for a whole
     sum of fractional powers whose terms are not transforms of functions but which vanishes at
     infinity (`Sqrt[s + 1] - Sqrt[s]` gives `(1 - E^(-t))/(2 Sqrt[Pi] t^(3/2))`);
  5. division by `s`: `L^-1[G/s] = Integrate[g, {tau, 0, t}]` (an integral with a singular end
     point is the antiderivative's limit there): `Log[s]/s^2` gives `t (1 - EulerGamma - Log[t])`;
  6. convolution: a product of two invertible factors gives
     `Integrate[g1(tau) g2(t - tau), {tau, 0, t}]` (`1/(s Sqrt[s + 1])` gives `Erf[Sqrt[t]]`);
  7. a symbolic derivative: `InverseLaplaceTransform[F'[s], s, t]` is
     `-t InverseLaplaceTransform[F[s], s, t]`.
- The integrals of steps 5-6 each have a 6 s budget; one that does not close is a decline. A term
  nothing inverts leaves the whole transform unevaluated (`Sqrt[s]`, `F[s - a]`, as in the
  reference). Every pair above was checked against the reference and numerically (the forward
  integral at `s = 5/2`). `Protected`.

## FourierTransform, InverseFourierTransform, FourierSinTransform, FourierCosTransform, InverseFourierSinTransform, InverseFourierCosTransform
- `FourierTransform[f, t, w]` is `Sqrt[|b|/(2 Pi)^(1 - a)] Integrate[f E^(I b w t), {t, -Infinity,
  Infinity}]` with `FourierParameters -> {a, b}` (default `{0, 1}`; `{1, -1}` and `{-1, 1}` and
  `{0, -2 Pi}` are the other common conventions); `InverseFourierTransform[F, w, t]` is
  `Sqrt[|b|/(2 Pi)^(1 + a)] Integrate[F E^(-I b w t), {w, -Infinity, Infinity}]`;
  `FourierCosTransform` / `FourierSinTransform` are `Sqrt[|b|/(2 Pi)^(1 - a)] 2 Integrate[f
  Cos[b w t] (or Sin), {t, 0, Infinity}]` and their inverses take `(2 Pi)^(1 + a)`.
- All six reduce to one transform with the default parameters, `G[f](v)`: the general one is
  `Sqrt[|b|/(2 Pi)^(1 -+ a)] Sqrt[2 Pi] G[f](b w)` (`-b t` for the inverse), the cosine
  transform `G` of the even extension `f(|t|)` and the sine transform `G` of `Sign[t] f(|t|)`
  over `I`. `G` (in `src/internal/Transforms.m`) is linear, takes out constant factors, rewrites
  `Sin`/`Cos` of `t` as exponentials and reads each term as `c E^(p0 + I k t) t^n core(t)`, which
  gives `c E^p0 (-I d/dv)^n Gcore(v + k)`: the modulation and multiplication-by-`t` rules. The
  cores:

  | core | `G` at `v` |
  |---|---|
  | `E^(-A t^2 + B t)` | `E^((B + I v)^2/(4 A))/Sqrt[2 A]` |
  | `E^(-alpha Abs[t])` | `Sqrt[2/Pi] alpha/(alpha^2 + v^2)` |
  | `Sign[t] E^(-alpha Abs[t])` | `I Sqrt[2/Pi] v/(alpha^2 + v^2)` |
  | `HeavisideTheta[t] E^(-alpha t)` | `1/(Sqrt[2 Pi] (alpha - I v))` |
  | `UnitBox[t]`, `UnitTriangle[t]` | `Sinc[v/2]/Sqrt[2 Pi]`, `Sinc[v/2]^2/Sqrt[2 Pi]` |
  | `Sinc[a t]` | `Sqrt[Pi/2] (Sign[a - v] + Sign[a + v])/(2 a)` |
  | `DiracDelta[t]`, `DiracDelta^(m)[t]` | `1/Sqrt[2 Pi]`, `(-I v)^m/Sqrt[2 Pi]` |
  | `HeavisideTheta[t]` | `I/(Sqrt[2 Pi] v) + Sqrt[Pi/2] DiracDelta[v]` |
  | `Sign[t]`, `Abs[t]` | `I Sqrt[2/Pi]/v`, `-Sqrt[2/Pi]/v^2` |
  | `1` and polynomials | `Sqrt[2 Pi] (-I)^j DiracDelta^(j)[v]` per `t^j` |
  | `R(t)` rational | residues: the upper half plane for `v > 0`, the lower for `v < 0`, half of each simple real pole (the principal value: `1/t` gives `I Sqrt[Pi/2] Sign[v]`); an even or odd answer is written with `Abs[v]` / `Sign[v]` |

  A special head at a linear argument `h(alpha t + beta)` uses the shift and scaling rule
  `(1/Abs[alpha]) E^(-I beta v/alpha) Gh(v/alpha)` (`UnitBox[t - 1]` gives
  `E^(I w) Sinc[w/2]/Sqrt[2 Pi]`); `1/(t^2 + a^2)` with `a` symbolic gives the reference's
  closed form, valid for every `a` off the real axis.
- A symbolic derivative is the differentiation rule: `FourierTransform[f'[t], t, w]` is
  `-I w FourierTransform[f[t], t, w]` (`-I b w` in general, `I b t` for the inverse); the inner
  transform keeps a non-default `FourierParameters` (the reference drops it, which would change
  its convention). `f[t - 3]` and other symbolic shifts stay unevaluated, as in the reference.
- An input the table declines falls back to the defining integral through `Integrate` (under `w`
  real; a `ConditionalExpression` is kept only when its condition holds at sample frequencies),
  else stays unevaluated. Every pair in the tables was checked against the reference and
  numerically (`NIntegrate` of the defining integral at `w = 7/10`). `Protected`.
