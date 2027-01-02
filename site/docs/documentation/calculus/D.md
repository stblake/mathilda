# D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`D[f, x]`**

gives the partial derivative of f with respect to x.

**`D[f, {x, n}]`**

gives the nth partial derivative.

**`D[f, x, y, ...]`**

gives the mixed derivative.

**`D[f, x, NonConstants -> {y, ...}]`**

treats the listed symbols as implicit functions of x.

<details>
<summary>Notes</summary>

Distributes over Equal: D\[a == b, x\] gives D\[a, x\] == D\[b, x\].

</details>

## Examples (20)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (12)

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
Out[8]= 1/(x Log[b])
```

Gradient

```mathematica
In[9]:= D[x^2 + 5 y^3, {{x, y}}]
Out[9]= {2 x, 15 y^2}
```

Hessian

```mathematica
In[10]:= D[x^2 + 5 y^3, {{x, y}, 2}]
Out[10]= {{2, 0}, {0, 30 y}}
```

Jacobian

```mathematica
In[11]:= D[{x^2 + y, x y}, {{x, y}}]
Out[11]= {{2 x, 1}, {y, x}}
```

Equal distribution

```mathematica
In[12]:= D[x^2 + y^2 == 1, x]
Out[12]= 2 x == 0
```

### Options (1)

Implicit diff

```mathematica
In[13]:= D[x^2 + y^2 == 1, x, NonConstants -> y]
Out[13]= 2 x + 2 y D[y, x, NonConstants -> {y}] == 0
```

### Applications (7)

```mathematica
In[14]:= D[x^n, x]
Out[14]= n x^(-1 + n)

In[15]:= D[Exp[a x], x]
Out[15]= a E^(a x)

In[16]:= D[x^2 y, {x, 2}]
Out[16]= 2 y

In[17]:= D[x^x, x]
Out[17]= x^(-1 + x) (x + x Log[x])

In[18]:= D[Sin[x]^Cos[x], x]
Out[18]= Sin[x]^(-1 + Cos[x]) (Cos[x]^2 - Log[Sin[x]] Sin[x]^2)

In[19]:= D[Log[Gamma[x]], x]
Out[19]= PolyGamma[0, x]

In[20]:= D[f[g[x]], x]
Out[20]= Derivative[1][f][g[x]] Derivative[1][g][x]
```

## Options & behaviour

### Examples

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

## Algorithm

deriv.c -- Native C implementation of Mathematica-style differentiation.

This module replaces the fragile rule-based bootstrap in src/internal/deriv.m with a direct, dispatch-driven implementation.

Overview -------- The two key entry points are the builtins D (partial derivative) and Dt (total derivative). Both ultimately funnel through a single recursive core, ``compute_deriv``, parameterised by an optional differentiation variable. When the variable is non-NULL we compute a partial derivative treating everything else as constant (using a fast FreeQ-style walk to short-circuit constant sub-trees). When the variable is NULL we compute a total derivative -- unknown symbols then participate as ``Dt[sym]`` terms.

Why this is faster than the rule-based implementation ----------------------------------------------------- The old deriv.m relied on ~60 DownValues. Each call to D[f, x] would:

```text
  * scan the DownValues list for D linearly,
  * attempt pattern matching against every rule head (Plus, Times,
    Power, every elementary function, ...),
  * run ``/;`` side-conditions such as FreeQ,
  * perform attempt-evaluate/backtrack cycles in the matcher,
  * recursively re-evaluate the result through the full rule engine.
```

In contrast, this module performs a single head-symbol strcmp dispatch per call, constructs the derivative expression directly, and lets the outer evaluator simplify arithmetic. Crucially, the constant-detection step uses a tailored structural traversal (expr_free_of) that avoids calling out to the generic FreeQ builtin.

Returned expressions -------------------- Every builder below produces plain un-reduced expression trees (e.g. Plus[0, x] or Times[1, x]). The outer Mathilda evaluator runs a full fixed-point reduction on the value we return, so Plus[0, ...], Times[1, ...], and all subsequent chain-rule simplifications fold automatically. This keeps the code readable and avoids duplicating the arithmetic simplifier.

Memory ownership ---------------- Every helper that returns an ``Expr*`` returns a freshly allocated tree owned by the caller. Input expressions are never mutated; sub-expressions that need to be reused are always deep-copied.

## Implementation notes

**Algorithm.** `D[f, x]` is computed by a native, dispatch-driven C
differentiator (`builtin_d` → `compute_deriv` in src/calculus/deriv.c), which
replaced the old rule-based `src/internal/deriv.m` (now a no-op stub kept only
so users can drop in custom `Dt` identities). `builtin_d` first splits trailing
arguments into `NonConstants -> ...` options and variable specs, then applies
each spec sequentially so that mixed partials `D[f, x, y]` and higher orders
`D[f, {x, n}]` and array forms `D[f, {{x1,...,xN}}]` all reduce to repeated
single-variable differentiation (`higher_order_partial`, `array_higher_order`,
and `compute_deriv_symbolic_order` for symbolic order `n`).

The core `compute_deriv(f, x, nonconsts)` performs a single head-symbol dispatch
per node: linearity for `Plus`; the general n-factor **product rule** for
`Times`; `Power` handled with the combined power/exponential/general
`u^v` rule; the **quotient** case falls out of `Power[..,-1]`; and elementary
unary functions (Sin, Cos, Exp, Log, ArcTan, …) get their derivative from a
table lookup (`elementary_fprime`) composed with the **chain rule**. Unknown
single- and multi-argument functions get the generic chain rule
(`chain_rule_unknown`), emitting `Derivative[...][f]` factors. Constant
subtrees are short-circuited by a tailored structural walk (`expr_free_of`)
rather than calling the generic `FreeQ` builtin — this is the main speedup over
the rule-based version. Each builder returns plain un-reduced trees (e.g.
`Plus[0, x]`, `Times[1, x]`); the outer Mathilda fixed-point evaluator folds the
arithmetic.

**Data structures.** Pure `Expr*` tree transformation; no auxiliary numeric
representation. Symbolic-order derivatives produce closed forms where possible
and otherwise fall back to an unevaluated `D[...]`.

**Complexity / limits.** Linear in the size of the input tree per
differentiation pass (with constant-subtree pruning); `D[f, x, n]` costs n
passes. `NonConstants` is honoured for ordinary specs but not threaded through
the closed-form symbolic-order path.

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

**Attributes:** `Protected`.

## References

**See also:** [Rationalize](../../arithmetic/Rationalize/), [Dt](../../calculus/Dt/), [Times](../../arithmetic/Times/), [Dot](../../linear-algebra/Dot/), [NonCommutativeMultiply](../../arithmetic/NonCommutativeMultiply/), [Cross](../../linear-algebra/Cross/), [Protected](../../expression-information/Protected/), [Plus](../../arithmetic/Plus/)

- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (Kluwer, 1992), ch. 2.
- Source: [`src/calculus/deriv.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/deriv.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_airyai.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airyai.c)
- Tests: [`tests/test_airybi.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airybi.c)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)

## Notes & additional examples

### Notes

`D` is driven by the pattern-based derivative rules in `src/internal/deriv.m`, implementing the chain, product, and quotient rules together with the elementary-function table. Logarithmic differentiation is handled automatically, so `D[x^x, x]` and the more general `D[Sin[x]^Cos[x], x]` (variable base *and* variable exponent) come out correctly, and `D[Log[Gamma[x]], x]` is recognised as the digamma function `PolyGamma[0, x]`. Differentiating an unknown function head produces a `Derivative[n][f]` operator rather than evaluating further, so the chain rule on `f[g[x]]` returns a product of such operators. The `{x, n}` form takes the `n`th derivative and treats other symbols as constants by default; use `NonConstants -> {...}` to mark implicit dependencies.
