# Limit

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Limit[f, x -> a]`**

finds the limit of f as x approaches a.

**`Limit[f, {x1 -> a1, ..., xn -> an}]`**

iterated limit, applied rightmost-first.

**`Limit[f, {x1, ..., xn} -> {a1, ..., an}]`**

multivariate (joint) limit.

**`Limit[f, x -> a, Direction -> d]`**

specifies the direction of approach: Reals or "TwoSided" -- default two-sided limit "FromAbove" or -1   -- approach from above (x -\> a^+) "FromBelow" or +1   -- approach from below (x -\> a^-) Complexes           -- limit over all complex directions

**`Limit[f, x -> a, Method -> m]`**

selects the internal strategy: Automatic          -- (default) try all strategies in order "Substitution"     -- continuity, Abs kink, atom/one-sided probes "RationalFunction" -- degree comparison for P(x)/Q(x) "Series"           -- Taylor/Laurent/Puiseux leading term "LHospital"        -- L'Hospital's rule for 0/0 and Inf/Inf "Asymptotic"       -- dominant-term / log / exp reductions "Bounded"          -- squeeze and bounded-oscillation Interval "Oscillatory"      -- normal form c0 + Sum cj E^(I thetaj) at +-Inf "Gruntz"           -- Gruntz mrv algorithm for exp-log towers A named method leaves Limit unevaluated when it does not apply. Each method is also callable directly as Limit\`m\[f, x -\> a\].

**`Limit[f, x -> a, Assumptions -> assum]`**

uses the sign, magnitude, or domain of a symbolic parameter (also read from an ambient Assuming\[...\] / $Assumptions; the option wins) to decide otherwise-indeterminate parametric limits, e.g. Limit\[x^n, x -\> Infinity, Assumptions -\> n \> 0\] = Infinity and Limit\[a^x, x -\> Infinity, Assumptions -\> a \> 1\] = Infinity. With no informative assumption the result is the ordinary one.

<details>
<summary>Notes</summary>

May return a finite value, Infinity, -Infinity, ComplexInfinity, Indeterminate, Interval\[{lo, hi}\], or the original unevaluated expression when the limit cannot be determined.

</details>

## Examples (39)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= Limit[Sum[1/n!, {n, 0, k}], k -> Infinity]
Out[1]= E

In[2]:= Limit[Sum[1/(n^2 + 1), {n, -k, k}], k -> Infinity]
Out[2]= Pi Coth[Pi]

In[3]:= Limit[Product[1 - 1/(n + 1)^2, {n, 1, k}], k -> Infinity]
Out[3]= 1/2

In[4]:= Limit[k (Sum[1/n^2, {n, 1, k}] - Pi^2/6), k -> Infinity]
Out[4]= -1
```

### Scope (16)

```mathematica
In[5]:= Limit[Sin[x]/x, x -> 0]
Out[5]= 1

In[6]:= Limit[(x^2 - 1)/(x - 1), x -> 1]
Out[6]= 2

In[7]:= Limit[(1 + 1/x)^x, x -> Infinity]
Out[7]= E

In[8]:= Limit[1/x, x -> 0]
Out[8]= ComplexInfinity

In[9]:= Limit[x^2 + y^2, {x, y} -> {1, 2}]
Out[9]= 5

In[10]:= Limit[(3^x + 5^x)^(1/x), x -> Infinity]
Out[10]= 5

In[11]:= Limit[(Erf[x - E^-x] - Erf[x]) E^x E^(x^2), x -> Infinity]
Out[11]= -2/Sqrt[Pi]

In[12]:= Limit[(Cos[x^2]/x^2 - Cos[(x+1)^2]/(x+1)^2)/(1/x^3), x -> Infinity]
Out[12]= Indeterminate

In[13]:= Limit[Sin[x] + Cos[x], x -> Infinity]
Out[13]= Indeterminate

In[14]:= Limit[x^2 (2 + Cos[x]), x -> Infinity]
Out[14]= Infinity

In[15]:= Limit[a Sin[x], x -> Infinity]
Out[15]= Limit[a Sin[x], x -> Infinity]

In[16]:= Limit[Sin[1/x]/x, x -> 0]
Out[16]= Indeterminate

In[17]:= Limit`Series[Sin[x]/x, x -> 0]
Out[17]= 1

In[18]:= Limit`RationalFunction[Sin[x]/x, x -> 0]
Out[18]= Limit`RationalFunction[Sin[x]/x, x -> 0]

In[19]:= Limit`Gruntz[x (E^(1/x) - 1), x -> Infinity]
Out[19]= 1

In[20]:= Assuming[a > 1, Limit[a^x, x -> Infinity]]
Out[20]= Infinity
```

### Options (8)

```mathematica
In[21]:= Limit[1/x, x -> 0, Direction -> "FromAbove"]
Out[21]= Infinity

In[22]:= Limit[Sin[x]/x, x -> 0, Method -> "Series"]
Out[22]= 1

In[23]:= Limit[(2 x^2 + 1)/(x^2 + x), x -> Infinity, Method -> "RationalFunction"]
Out[23]= 2

In[24]:= Limit[Sin[x]/x, x -> 0, Method -> "RationalFunction"]
Out[24]= Limit[Sin[x]/x, x -> 0, Method -> "RationalFunction"]

In[25]:= Limit[E^x (E^(1/x - E^-x) - E^(1/x)), x -> Infinity, Method -> "Gruntz"]
Out[25]= -1

In[26]:= Limit[ExpIntegralEi[x + E^-x] E^-x x, x -> Infinity, Method -> "Gruntz"]
Out[26]= 1

In[27]:= Limit[x^n, x -> Infinity, Assumptions -> n > 0]
Out[27]= Infinity

In[28]:= Limit[x^a/(x^a + 1), x -> Infinity, Assumptions -> a > 0]
Out[28]= 1
```

### Worked examples (1)

```mathematica
In[29]:= Sin[x^2 + y]/(x^2 + y)
Out[29]= Sin[x^2 + y]/(x^2 + y)
```

### Applications (10)

The classic removable singularity

```mathematica
In[30]:= Limit[Sin[x]/x, x -> 0]
Out[30]= 1
```

A symbolic 1^Infinity form via the f^g = Exp[g Log f] reduction

```mathematica
In[31]:= Limit[(1 + a/x)^x, x -> Infinity]
Out[31]= E^a
```

One-sided; the two-sided limit is ComplexInfinity

```mathematica
In[32]:= Limit[1/x, x -> 0, Direction -> "FromAbove"]
Out[32]= Infinity
```

One-sided limit of a step function at an integer

```mathematica
In[33]:= Limit[Floor[x], x -> 2, Direction -> "FromBelow"]
Out[33]= 1
```

Assumptions decide that the power dominates the logarithm

```mathematica
In[34]:= Limit[x^a Log[x], x -> 0, Direction -> "FromAbove", Assumptions -> a > 0]
Out[34]= 0
```

Sub-leading incomplete-Gamma asymptotics

```mathematica
In[35]:= Limit[x (Gamma[a, x] Exp[x] x^(1 - a) - 1), x -> Infinity]
Out[35]= -1 + a
```

The Dirichlet tail of Zeta at infinity

```mathematica
In[36]:= Limit[(Zeta[x] - 1) 2^x, x -> Infinity]
Out[36]= 1
```

Nested-exponential cancellation by Gruntz's mrv algorithm

```mathematica
In[37]:= Limit[Exp[x] (Exp[1/x - Exp[-x]] - Exp[1/x]), x -> Infinity, Method -> "Gruntz"]
Out[37]= -1
```

Two incommensurate oscillations, proved to have no limit

```mathematica
In[38]:= Limit[Cos[x] + Sin[Sqrt[2] x], x -> Infinity]
Out[38]= Indeterminate
```

Limitation: no continuity is assumed for an undefined head

```mathematica
In[39]:= Limit[f[x], x -> 0]
Out[39]= Limit[f[x], x -> 0]
```

## Options & behaviour

### Examples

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

**Arg at a zero of its argument.** On one side of a real point, with
`d = side (x - x0) > 0`, `Arg[g] = Arg[g/d^k]`. When `g -> 0` with leading
term `c d^k`, `Arg[g]` tends to `Arg[c]` for `c` off the negative real axis.
For `c` on that axis, `Arg[g/d^k]` goes to the cut reader. A two-sided limit
through a jump of `Sign`, `UnitStep`, `HeavisideTheta`, `Floor`, `Ceiling`,
`Round`, `IntegerPart`, `FractionalPart` or `Arg` is decided from the two
one-sided limits. It is `Indeterminate` when they are proved different.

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

### A power whose exponent vanishes (2026-12-30)

`g^h = Abs[g]^h Exp[I h Arg[g]]` with `|h Arg[g]| <= Pi |h|`. So when `h -> 0`,
the limit of `g^h`, or of a product with `g^h` as a factor, is the limit with
`Abs[g]^h` in its place. This is also how a base whose phase rotates, such as
`x^n` under `1/n`, is handled.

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

### ExpIntegralEi / CosIntegral / CoshIntegral at a zero of the argument (v0.6542)

At `g = 0` these heads are `EulerGamma` plus a logarithm plus a convergent
power series in `g`: `Ei[g] = EulerGamma + (Log[g] - Log[1/g])/2 + Sum g^k/(k k!)`
(real on both sides of 0, since Ei is real on the negative axis),
`Ci[g] = EulerGamma + Log[g] + ...`, `Chi[g] = EulerGamma + Log[g] + ...`. A limit
at a zero of `g` substitutes the expansion truncated at two orders and accepts the
result only when both agree. `Series[ExpIntegralEi[x], {x, 0, n}]` with no side
given uses the two-sided log term; `Series` of `ExpIntegralEi[g]` with `g(x0) = 0`
expands that representation.

**Wave 5 (2026-11).** At `Infinity`, `Fibonacci` and `LucasL` of the variable are read in Binet form: `Limit[Fibonacci[n + 1]/Fibonacci[n], n -> Infinity]` is `GoldenRatio`.

### Real jumps and Direction -> Automatic (unreleased: c-c3)

- At a point where a head jumps on the real line (`ArcCot[g]`, `ArcCoth[g]` at `g = 0`,
  `ArcTan[a, b]` at `b = 0, a <= 0`, `Arg[g]` at `g <= 0`) the limit is never read by
  substitution: `Limit[ArcCot[x], x -> 0, Direction -> 1]` is `-Pi/2`, from above `Pi/2`,
  two-sided `Indeterminate`.
- `Direction -> Automatic` is the default (two-sided).

## Algorithm

============================================================================ limit.c -- Symbolic limits for Mathilda. ============================================================================

Implements the Mathematica-style Limit built-in per the pipeline sketched in docs/notes/plans/limit_candidate_spec.md. The architecture is a layered dispatcher; each layer either resolves the limit and short-circuits or passes the problem down to the next layer:

```text
    Layer 0 -- Interface normalization (three calling forms, Direction).
    Layer 1 -- Cheap structural fast paths.
    Layer 2 -- Series-based evaluation (leverages Series[] natively).
    Layer 3 -- Rational-function dispatch (P(x)/Q(x) short-cuts).
    Layer 5 -- L'Hospital + logarithmic reduction heuristics.
    Layer 6 -- Bound analysis (Interval[] returns).
```

The series layer in Mathilda is powerful enough that it subsumes most classical DELIMITER cases. L'Hospital is reserved for those shapes where Series cannot compute a useful expansion (unknown heads, non- analytic inputs, etc.).

Memory conventions follow Mathilda standards: every helper that returns an Expr* returns a freshly-allocated tree owned by the caller. The top-level built-in returns a newly-allocated result on success (the evaluator frees the original `res` for us on a non-NULL return) or NULL to leave `res` unevaluated. In particular we never free `res` ourselves -- that would be a double-free against src/eval.c.

The module is intentionally layered with small single-purpose helpers so new test failures can be addressed by extending or swapping a single layer rather than re-plumbing the whole pipeline. =========================================================================

## Implementation notes

**Algorithm.** `builtin_limit` first rationalises any inexact coefficients,
because the symbolic machinery only handles rational coefficients, and
numericalises the value afterwards. It then mutes the transient
`Power::infy`/`Infinity::indet` warnings its probes would raise. Next,
`builtin_limit_impl` normalises the three calling forms:

- `Limit[f, x -> a]`
- the nested `Limit[f, {x1 -> a1, ...}]`, innermost limit last
- the joint `Limit[f, {x, y} -> {a, b}]`, which uses a polar substitution and
  directional probes

The same step parses three options:

- `Direction`, which takes `"FromAbove"`/`"FromBelow"`/`±1`, `Reals`,
  `Complexes`, or a complex direction such as `I`.
- `Method`.
- `Assumptions`, built into an `AssumeCtx` by `limit_effective_assumptions`.
  It falls back to the ambient `$Assumptions` or `Assuming[...]`.

The core is `compute_limit`, run under a `LimitCtx {x, point, direction, depth,
method, assume}`. It begins with pre-passes:

- One-sided step functions at integers (`Floor`, `Ceiling`, `Round`,
  `IntegerPart`, `FractionalPart`), bounded opaque factors times vanishing
  factors, and `Mod[a, x]` at infinity.
- A refusal on undefined heads `f[...x...]`.
- A reciprocal-trig rewrite.
- At `±Infinity`, a hyperbolic→exponential rewrite plus `Expand`.

Then the layer cascade runs in this fixed order. The first layer that returns a
value wins.

1. `layer_param_power`: assumption-gated `x^n` and `a^x`.
2. `layer_special_fn_asymptotic`. This layer is the Gamma firewall. It handles
   Gamma ratios and Stirling's formula, Hurwitz `Zeta` with two-term tails,
   `BesselJ`/`BesselY` at small argument, `Erfc`, and incomplete `Gamma`. It runs
   before substitution can produce husks such as `BesselJ[a, 0] 0^(-a)`.
3. `layer1_fast_paths`: numeric and continuous substitution through `Together`.
4. `layer_abs_rewrite`.
5. `layer_compose_at_infinity`: a head's own value at infinity, as in
   `Erf[Infinity] = 1`.
6. `layer_exp_decay_re`: the sign of `Re[rate]` under the assumptions.
7. `layer3_rational`: leading-degree comparison for `P/Q`.
8. The Log layers: log of a finite inner limit, the Gruntz-lite dominant-summand
   `Log[sum]`, and Log+linear merge.
9. Term-wise `Plus`.
10. The `f^g` → `Exp[g Log f]` reduction.
11. The bounded layers: bounded envelope (squeeze), assumption-pinned dominant
    products, and `Max`/`Min` against a bounded oscillation.
12. `layer_oscillatory`, from `limit_osc.c`. It rewrites a sum at `±Infinity`
    into a normal form `c0 + Σ cj E^(I θj)` with pairwise-distinct phases. A sum
    with no dominant phase is proved to have no limit, and the layer returns
    `Indeterminate`.
13. `layer2_series`, the workhorse. It calls `Series` at orders 4 → 32 and reads
    the leading term.
14. `layer_gruntz`, from `gruntz.c`. This is a port of Gruntz's mrv algorithm
    with the structure of SymPy's `gruntz.py`: `mrv` sets, `compare`, `rewrite`
    to `w → 0+`, `mrv_leadterm` and a `sign` oracle. It reduces every point and
    direction to `x → +∞`. Its budgets are a depth of 80, series orders 2–16 and
    6000 `mrv_leadterm` calls. If it hits any cap, or an oracle is undecided, the
    limit is left unevaluated.
15. `layer5_lhospital`, with at most 12 iterations and a leaf-growth cap.
16. `layer6_bounded`, which returns an `Interval`.
17. Late fallbacks, in this order: a convergent-summand `Plus` split,
    atom substitution for a `b^e(x)` subterm, a parametric-monomial substitution
    `t = x^a`, small-argument linearisation `H[g] ~ g`, constant-factor
    linearity, and a one-sided-disagreement probe that returns `Indeterminate`.

**Method dispatch.** The `TRY(group, layer)` macro tags every layer with one of
eight groups: `"Substitution"`, `"RationalFunction"`, `"Asymptotic"`,
`"Bounded"`, `"Oscillatory"`, `"Series"`, `"Gruntz"`, `"LHospital"`. The default
`Automatic` runs all of them. A named `Method` restricts **only the outermost
call** (`depth == 1`), so recursive sub-limits always see the full cascade. A
named method that does not apply leaves the `Limit` unevaluated. Each method is
also exposed as a head of its own. For example, ``Limit`Gruntz[f, x -> a]`` is
the same as `Limit[f, x -> a, Method -> "Gruntz"]`.

**Assumptions** (v0.366). With no informative assumption the context is `NULL`,
and the legacy path runs byte-for-byte. Under assumptions, the following layers
switch on:

- the signs of symbolic exponents, rates and coefficients (`literal_sign_ctx`,
  `exponent_sign_ctx`)
- dominant products: `x^p Log[x] → 0` and vanishing×bounded
- `x^a → 0+` for `a < 0`
- `Re[w] > 0` decay
- symbolic dominant-log summands
- an `Abs`-of-complex pre-pass through `ComplexExpand` plus `Refine`

**Data structures.** Subexpressions are `Expr*` trees. Most of the analysis
calls the evaluator symbolically (`Series`, `D`, `Together`, `Expand`,
`ComplexExpand`) rather than through direct C calls. Gruntz keeps a `SubsSet`
of mrv elements mapped to fresh dummies, plus an 8192-bucket memo.

**Complexity / limits.** Recursion is capped at `LIMIT_MAX_DEPTH = 24`. `Series`
covers most `0/0` and `∞/∞` forms. Gruntz covers nested exp-log cancellation.
L'Hospital is kept for shapes `Series` cannot expand. Discontinuous and
undefined heads are refused, never evaluated from one side. A bounded
oscillation such as `Sin[x]` at infinity gives `Indeterminate`.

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

**Attributes:** `Protected`.

## References

**See also:** [Sum](../../calculus/Sum/), [Product](../../calculus/Product/), [Infinity](../../mathematical-constants/Infinity/), [Plus](../../arithmetic/Plus/), [Times](../../arithmetic/Times/), [Root](../../solutions-of-equations/Root/), [Sign](../../arithmetic/Sign/), [UnitStep](../../elementary-functions/UnitStep/)

- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (Kluwer, 1992), ch. 3.
- D. Gruntz, *On Computing Limits in a Symbolic Manipulation System*, PhD thesis, ETH Zürich, 1996.
- Source: [`src/calculus/limit.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/limit.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_besselk.c`](https://github.com/stblake/mathilda/blob/main/tests/test_besselk.c)

## Notes & additional examples

### Notes

- `Limit[f, x -> a]` can return a finite value, `±Infinity`, `ComplexInfinity`,
  `Indeterminate` (for example, a bounded oscillation with no limit), or the
  unevaluated call. The default is two-sided.
  `Direction -> "FromAbove"`/`"FromBelow"` (or `-1`/`+1`, following Mathematica's
  sign convention) selects one side. `Direction -> Reals`, `Complexes` or a
  complex number such as `I` give the other approaches.
- Calling forms: nested `Limit[f, {x -> a, y -> b}]` (the last rule is applied
  innermost) and joint `Limit[f, {x, y} -> {a, b}]`. The joint form returns
  `Indeterminate` when directional limits disagree, as with `x y/(x^2 + y^2)` at
  the origin.
- `Assumptions -> cond`, or an ambient `Assuming` / `$Assumptions`, supplies the
  signs of parameters. It is used for exponents, rates, dominant products and
  `Re`/`Im` decay. Without it the cascade behaves exactly as it does with no
  assumptions.
- `Method` values: `Automatic` (the full cascade), `"Substitution"`,
  `"RationalFunction"`, `"Series"`, `"LHospital"`, `"Asymptotic"` (the
  Log/dominant-term, `f^g` and special-function asymptotics layers), `"Bounded"`
  (squeeze and `Interval`), `"Oscillatory"` (the phase normal form at infinity)
  and `"Gruntz"`. A named method applies only to the outermost call and never
  falls back to the full cascade. Each method is also callable as a head, for
  example ``Limit`Gruntz[f, x -> a]``.
- Inexact input is rationalised, solved exactly, and numericalised back.
- Discontinuous heads at a jump are left unevaluated when the limit is
  two-sided, for example `Limit[Floor[x], x -> 2]`. Ask for a one-sided limit
  instead.
- See also: `Series`, `D`, `Residue`, `NLimit`.
