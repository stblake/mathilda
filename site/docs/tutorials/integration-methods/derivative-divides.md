# Integration by substitution: derivative-divides

`Method -> "DerivativeDivides"` is Mathilda's **integration by substitution**. It
looks for an inner function \(u(x)\) whose derivative divides the integrand, so
that \(f(x) = h(u(x))\,u'(x)\). When it finds one, it integrates \(h\) in the new
variable and substitutes back.

```mathematica
In[1]:= Integrate[Sin[x] Sqrt[1 - Cos[x]], x]
Out[1]= 2/3 (1 - Cos[x])^(3/2)

In[2]:= Integrate[Log[x]/x Sin[Log[x]^2], x, Method -> "DerivativeDivides"]
Out[2]= -1/2 Cos[Log[x]^2]
```

Both answers come from one substitution. For the first it is \(u = 1 - \cos x\),
which leaves \(\int \sqrt{u}\,du\). For the second it is \(u = \log^2 x\), which
leaves \(\tfrac12\int \sin u\,du\). This is the oldest automated integration
technique. It was the first stage of Slagle's SAINT (1961) and of Moses' SIN
(1967), and Maxima still has it as `diffdiv`. It is not a decision procedure. It
is a fast recogniser that hands a simpler integral back to the rest of the
cascade. Its value comes from two things. The reduced integral re-enters the
**whole** `Integrate`, so substitutions compose with every other method. And every
answer is checked by differentiation, which is how the method picks the right
branch when a substitution has several inverse branches.

---

## 1. The mathematical idea

### The substitution rule

Let \(u\) be differentiable on an interval \(I\), and let \(H\) be an
antiderivative of \(h\) on an interval containing \(u(I)\). By the chain rule,

\[
\frac{d}{dx}\,H(u(x)) = h(u(x))\,u'(x),
\qquad\text{so}\qquad
\int h(u(x))\,u'(x)\,dx = H(u(x)).
\]

The algorithmic question is the converse. Given \(f\), find a **kernel**
\(u(x)\) such that the quotient

\[
q(x) = \frac{f(x)}{u'(x)}
\]

is a function of \(u\) alone, \(q = h \circ u\). If it is, \(\int f\,dx =
\int h(u)\,du\big|_{u = u(x)}\). The name "derivative-divides" describes the test:
\(u'\) must divide \(f\), and what is left must be expressible in \(u\).

### Liouville's theorem, specialised

Let \(K = \mathbb{C}(x)\) and \(L = K(u)\), and suppose \(h\) lies in the
differential field \(\mathbb{C}(u)\) (or in a tower over it). If \(\int h(u)\,du\)
is elementary, Liouville's theorem gives it the shape

\[
\int h(u)\,du = v_0(u) + \sum_k c_k \log v_k(u),
\qquad c_k \in \mathbb{C}.
\]

Composing with \(u(x)\) gives an antiderivative of \(f\) of the same shape over
\(L\). So the substitution maps the Liouville form of the reduced problem onto the
Liouville form of the original. That is why the method never has to "invent" a
function: anything the reduced integral needs, the original needs too.

The converse fails, and it fails in two ways. First, \(f\) may have an elementary
integral even though no subexpression of \(f\) is a good kernel. \(\tan x\) is
an example: Mathilda keeps it atomic, so it never exposes \(\cos x\). Second, a
good kernel may exist but not appear literally in \(f\). That is why the method
is a recogniser and not a decision procedure. Proofs of non-elementarity come from
[`"RischTranscendental"`](risch-transcendental.md), [`"Trager"`](trager.md) and
[`"Bronstein"`](bronstein.md).

### Branches

When \(u\) is a radical, recovering \(h\) may require inverting \(u\), which has
several branches. For \(u = \sqrt{\tan x}\), \(\tan x = u^2\) is unambiguous, but
an elimination that squares the relation \(u^2 = \tan x\) also admits
\(u = -\sqrt{\tan x}\). The two candidate reduced integrands differ by a sign, and
only one of them integrates back to \(f\). Mathilda does not try to reason about
which branch holds. It differentiates every candidate and keeps the one for which
\(D[r, x] - f\) is zero.

### References

1. J. R. Slagle, *A heuristic program that solves symbolic integration problems in
   freshman calculus* (SAINT), PhD thesis, MIT, 1961; J. ACM 10 (1963) 507–520.
2. J. Moses, *Symbolic Integration*, PhD thesis, MIT, 1967 (MAC-TR-47). The SIN
   program's first stage is the "derivative-divides" method.
3. J. Moses, "Symbolic integration: the stormy decade", *Comm. ACM* 14 (1971)
   548–560.
4. K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra*,
   Kluwer, 1992, §11.1 (heuristic methods ahead of Risch).
5. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005, §5.1 (Liouville's theorem).

---

## 2. Candidate kernels

The driver is `dd_core` in `src/calculus/integrate_derivdivides.c`.
`collect_kernels` walks the integrand and collects every **distinct
subexpression that depends on \(x\)**, except \(x\) itself and the whole
integrand. Lists, relations and logical heads (`List`, `Less`, `Equal`, `And`,
`Inequality`, ...) are structure, not values, so they are not kernels; their
subexpressions still are. `sort_kernels` orders the list by leaf count, simplest
first. The order only affects which answer is found first. The differentiation
check makes every answer correct whatever the order.

There is one exception to "not the whole integrand". An exponential
\(f = e^{cx+d}\) is its own kernel, since \(f/f' = 1/c\). Without that rule,
\(3e^x\) would close through its subexpression \(e^x\) while plain \(e^x\) would
not:

```mathematica
In[3]:= Integrate[x Exp[x^2], x, Method -> "DerivativeDivides"]
Out[3]= 1/2 E^x^2

In[4]:= Integrate[Exp[x], x, Method -> "DerivativeDivides"]
Out[4]= E^x
```

Two gates decline before any kernel is tried. If the integrand is free of \(x\),
or \(x\) is not a symbol, the method declines. It also declines if
`has_symbolic_power_of` finds a power of an \(x\)-dependent base with a
non-numeric exponent, such as \(x^{k-1}\). On those, the `Together`/`Cancel`
normalisation of the quotient sends `PolynomialGCD` into a pseudo-remainder
blow-up (see §6).

---

## 3. Pass 1: the direct quotient

For each kernel \(w\), `try_direct_kernel` computes

\[
q = \mathrm{Cancel}\bigl[\mathrm{Together}[f / D[w, x]]\bigr],
\qquad q_u = q \,/.\, w \to u ,
\]

with \(u\) a fresh symbol `Integrate`DerivativeDivides`u$n`. If \(q_u\) is free of
\(x\), `integrate_in` calls `Integrate[q_u, u]`. If that closes, the result is
substituted back and checked by `differentiates_back`, which accepts only when
`PossibleZeroQ[D[r, x] - f]` is `True`. This pass emits no diagnostics. It
picks the correct radical branch by construction, because it never squares
anything.

```mathematica
In[5]:= Integrate[Cos[x] Exp[Sin[x]]/(1 + Exp[Sin[x]]), x, Method -> "DerivativeDivides"]
Out[5]= Log[1 + E^Sin[x]]

In[6]:= Integrate[Exp[x]/(1 + Exp[2 x]), x, Method -> "DerivativeDivides"]
Out[6]= ArcTan[E^x]
```

`In[5]` is the plain case. The simplest kernel, \(\sin x\), already works:
the quotient is \(e^u/(1+e^u)\), and the cascade integrates that in \(u\). `In[6]` is not. The
kernel \(e^x\) leaves \(1/(1 + e^{2x})\), and \(e^{2x}\) is `Power[E, 2 x]`, not a
power of \(e^x\), so the replacement leaves \(x\) behind. It closes through the
third of the repairs below. When the replacement alone leaves \(x\) behind, these
are tried in order.

**A sum kernel absorbed by `Cancel`.** `Together` can merge a kernel such as
\(w = 1 + (1+x)\log^2 x\) into a larger sum, so \(w\) is no longer a
subexpression of \(q\). For a `Plus` kernel the code therefore substitutes
*before* forming the quotient,
\((f \,/\!/.\, w \to u)/(w' \,/\!/.\, w \to u)\), using `ReplaceRepeated`.

**A unit-root kernel** \(w = x^{1/n}\) (`kernel_root_degree`). The leftover
\(x\) is replaced by \(u^n\), and `PowerExpand` folds \((u^n)^{p/n}\) to
\(u^p\). The answer stays in the integrand's own radical:

```mathematica
In[7]:= Integrate[Cos[Sqrt[x]]/Sqrt[x], x, Method -> "DerivativeDivides"]
Out[7]= 2 Sin[Sqrt[x]]

In[8]:= Integrate[Sqrt[x + Sqrt[x]], x, Method -> "DerivativeDivides"]
Out[8]= 2 (1/3 x Sqrt[Sqrt[x] + x] - 5/6 (1/2 Sqrt[x] Sqrt[Sqrt[x] + x] - 3/4 (Sqrt[Sqrt[x] + x] - 1/2 Log[1 + 2 Sqrt[x] + 2 Sqrt[Sqrt[x] + x]]))) + 2 (1/2 Sqrt[x] Sqrt[Sqrt[x] + x] - 3/4 (Sqrt[Sqrt[x] + x] - 1/2 Log[1 + 2 Sqrt[x] + 2 Sqrt[Sqrt[x] + x]]))
```

**An exponential kernel** \(w = e^{cx+d}\), under the explicit method only
(`kernel_inverse`, gated on `dd_explicit_depth`). The leftover \(x\) is
replaced by \(x = (\log u - d)/c\), so the other powers of the same exponential
become powers of \(u\). The inverse must *eliminate* \(x\), not just rename it.
If a bare `Log[u]` survives, the kernel is declined; otherwise every exponential
integrand would "close" by the change of variable \(x = \log u\).

```mathematica
In[9]:= F1 = Integrate[E^x Log[E^(2 x) - E^x - 1], x, Method -> "DerivativeDivides"]
Out[9]= -2 E^x + Sqrt[5] ArcTanh[(-1 + 2 E^x)/Sqrt[5]] - 1/2 Log[-1 - E^x + E^(2 x)] + E^x Log[-1 - E^x + E^(2 x)]

In[10]:= Simplify[D[F1, x] - E^x Log[E^(2 x) - E^x - 1]]
Out[10]= 0

In[11]:= Integrate[E^x Log[E^(2 x) - E^x - 1], x]
Out[11]= 1/2 (-4 E^x - Log[1/2 (-1 - Sqrt[5] + 2 E^x)] - Sqrt[5] Log[1/2 (-1 - Sqrt[5] + 2 E^x)] - Log[1/2 (-1 + Sqrt[5] + 2 E^x)] + Sqrt[5] Log[1/2 (-1 + Sqrt[5] + 2 E^x)] + 2 E^x Log[-1 - E^x + E^(2 x)])
```

The Automatic cascade does not use the exponential inverse. A later stage (here
stage 13, `RischTranscendental`) closes these integrands anyway. On other inputs
the inverse was measured to give a *larger* answer than the later stages:
\(2/(2 + a + e^{2x})^{1/3}\) came out at 253 leaves instead of 114.

---

## 4. Pass 2: the Eliminate/Solve branch search

When no kernel closes in Pass 1, `try_eliminate_kernel` treats the substitution
as a system of differential relations. With fresh symbols \(u, y\):

\[
\mathrm{Eliminate}\bigl[\{\,Dt[y] = f\,Dt[x],\; u = w(x),\; Dt[u = w(x)]\,\},\;
\{x, Dt[x]\}\bigr],
\]

then `Solve` for \(Dt[y]\), and reduce each solution with
`Cancel[PowerExpand[Factor //@ (Dt[y] /. sol)] / Dt[u]]`. Every branch that is
free of \(x\), \(Dt[x]\) and \(Dt[u]\) is integrated in \(u\) and passes through
the same differentiation check. The check is what discards the wrong sign of a
squared radical. This pass handles algebraic entanglement that a structural
replacement cannot see. In `In[12]`, `Cancel` writes \(1/\cos x\) as
\(\sec x\), so no literal \(\cos x\) is left. In `In[13]`, the kernel
\(\sqrt{\tan x}\) reduces \(\sqrt{\tan x}\,dx\) to the rational integrand
\(2u^2/(1+u^4)\,du\):

```mathematica
In[12]:= Integrate[Sin[x]/Cos[x]^2, x, Method -> "DerivativeDivides"]
Out[12]= Sec[x]

In[13]:= Integrate[Sqrt[Tan[x]], x, Method -> "DerivativeDivides"]
Out[13]= ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + ArcTan[1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + Log[1 - Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2]) - Log[1 + Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2])
```

Eliminate's advisory `::ifun`, `::alg` and `::nlin` messages are muted while it
runs (`eliminate_suppress_messages`), because the user did not ask for an
elimination. For a kernel \(w = e^{cx+d}\) or \(w = \log(cx+d)\), a branch that
is just the kernel's inverse in disguise is skipped. Such a branch contains
`Log[u]` or an exponential linear in \(u\), so it renames \(x\) without
simplifying anything.

!!! note "Pass 2 runs only on the outermost integrand"
    The Eliminate + Solve + Factor + PowerExpand chain costs roughly 0.1–1 s per
    kernel. The reduced integral \(\int h(u)\,du\) re-enters the cascade, and
    so re-enters this method, so running Pass 2 at every level turned a chain of
    a dozen radical sub-integrals into a multi-second near-hang. `dd_core`
    therefore runs Pass 2 only when `dd_depth == 0`. Nested frames use the direct
    quotient only.

---

## 5. Pinning the kernel: `"Substitution" -> u`

The list form `Method -> {"DerivativeDivides", "Substitution" -> u}` replaces the
kernel search with the single kernel you give (`integrate_derivdivides_with_sub`).
Both passes still run, and the result is still checked by differentiation. The
pin matters when the good kernel is not a literal subexpression. `Sin[x]^3` has
only the kernels `Sin[x]` and `Sin[x]^3`, and neither closes. Pinning
\(u = \cos x\) lets Eliminate apply \(\sin^2 x = 1 - u^2\):

```mathematica
In[14]:= Integrate[Sin[x]^3, x, Method -> "DerivativeDivides"]
Out[14]= Integrate[Sin[x]^3, x, Method -> "DerivativeDivides"]

In[15]:= Integrate[Sin[x]^3, x, Method -> {"DerivativeDivides", "Substitution" -> Cos[x]}]
Out[15]= -Cos[x] + 1/3 Cos[x]^3

In[16]:= Integrate[Sqrt[x]/(1 + Sqrt[x]), x, Method -> {"DerivativeDivides", "Substitution" -> Sqrt[x]}]
Out[16]= -2 Sqrt[x] + x + 2 Log[1 + Sqrt[x]]
```

The pin is **strict**. If the kernel does not close the integral, the result is
unevaluated, with no fallback to the automatic kernel search. A pinned kernel
that is free of \(x\) is rejected outright.

```mathematica
In[17]:= Integrate[x Sin[x^2], x, Method -> {"DerivativeDivides", "Substitution" -> Cos[x]}]
Out[17]= Integrate[x Sin[x^2], x, Method -> {"DerivativeDivides", "Substitution" -> Cos[x]}]
```

---

## 6. Worked examples, graded

**Easy: a power of the kernel times its derivative.**

```mathematica
In[18]:= Integrate[Sec[x]^2 Tan[x]^3, x, Method -> "DerivativeDivides"]
Out[18]= 1/4 Tan[x]^4

In[19]:= Integrate[ArcSin[x]/Sqrt[1 - x^2], x, Method -> "DerivativeDivides"]
Out[19]= 1/2 ArcSin[x]^2
```

**Composed substitutions.** The reduced integral re-enters `Integrate`, and that
call can run the direct quotient again. Here \(u = \log x\) leaves
\(1/(u \log u)\), which closes with a second substitution \(v = \log u\):

```mathematica
In[20]:= Integrate[1/(x Log[x] Log[Log[x]]), x, Method -> "DerivativeDivides"]
Out[20]= Log[Log[Log[x]]]
```

**The same integral, a different form.** The kernel \(1 + x^2\) gives a sum of
powers of the radicand. The Automatic cascade answers at stage 04,
`QuadraticRadicals`, ahead of this method, with its own Euler-substitution form:

```mathematica
In[21]:= Integrate[x^3 Sqrt[1 + x^2], x, Method -> "DerivativeDivides"]
Out[21]= -1/3 (1 + x^2)^(3/2) + 1/5 (1 + x^2)^(5/2)

In[22]:= Integrate[x^3 Sqrt[1 + x^2], x]
Out[22]= 1/15 (-2 Sqrt[1 + x^2] + x^2 Sqrt[1 + x^2] + 3 x^4 Sqrt[1 + x^2])
```

**Inverse compositions.** With \(u = \tanh x\), \(\int \tanh^2 x\,dx\) becomes
\(\int u^2/(1-u^2)\,du = \operatorname{artanh} u - u\). The explicit method
returns that back-substitution as it stands. The cascade's wrapper
`try_derivdivides` (in `integrate.c`) also runs `dd_unwind_inverse_compositions`,
which rewrites `ArcTanh[Tanh[u]]` to `u`, and likewise for the ArcTan/Tan,
ArcCot/Cot, ArcCoth/Coth, ArcTanh/Coth and ArcCoth/Tanh pairs. Each pair has
derivative \(u'\) identically, so the rewrite changes the antiderivative only by
a locally constant amount, and it removes a sawtooth:

```mathematica
In[23]:= Integrate[Tanh[x]^2, x, Method -> "DerivativeDivides"]
Out[23]= ArcTanh[Tanh[x]] - Tanh[x]

In[24]:= Integrate[Tanh[x]^2, x]
Out[24]= x - Tanh[x]
```

**A non-elementary integrand: a reduction, and a certificate elsewhere.** This
method never proves anything about elementarity. On \(e^{x^2}/x\) with the
kernel \(u = x^2\), the direct quotient is \(e^{x^2}/(2x^2)\). Over a power
kernel \(u = x^d\) every \(x^m\) with \(d \mid m\) is read exactly as
\(u^{m/d}\), so `x^-2` is \(u^{-1}\) and the quotient is \(e^u/(2u)\), free of
\(x\). The reduced integral goes back to the cascade, which returns
\(\tfrac12\operatorname{Ei}(u)\). So the pinned method, with or without the
kernel named, gives the same special-function form as Automatic. The proof that
the integral is not elementary comes from the Risch decision procedure:

```mathematica
In[25]:= Integrate[Exp[x^2]/x, x, Method -> "DerivativeDivides"]
Out[25]= 1/2 ExpIntegralEi[x^2]

In[26]:= Integrate[Exp[x^2]/x, x, Method -> {"DerivativeDivides", "Substitution" -> x^2}]
Out[26]= 1/2 ExpIntegralEi[x^2]

In[27]:= Risch`ElementaryIntegralQ[Exp[x^2]/x, x]
Out[27]= False

In[28]:= Integrate[Exp[x^2]/x, x]
Out[28]= 1/2 ExpIntegralEi[x^2]
```

**Structural declines.** `Tan[x]` is atomic, so it exposes no \(\cos x\) kernel.
A symbolic exponent trips the `has_symbolic_power_of` gate before any kernel is
tried:

```mathematica
In[29]:= Integrate[Tan[x], x, Method -> "DerivativeDivides"]
Out[29]= Integrate[Tan[x], x, Method -> "DerivativeDivides"]

In[30]:= Integrate[x^(k - 1) Exp[x^k], x, Method -> "DerivativeDivides"]
Out[30]= Integrate[E^x^k x^(-1 + k), x, Method -> "DerivativeDivides"]
```

The method has no partial or residual output form. It returns a complete,
checked antiderivative or nothing.

---

## 7. Interaction with neighbouring methods

- **Ahead of it.** Stages 01–11 run first: the rational integrator, the linear,
  quadratic and linear-ratio radical substitutions, Chebychev binomials,
  Fresnel, GammaPower, Trager and Bronstein, the early Risch probe, Linearity,
  the linear-argument substitution and Weierstrass. A rational trigonometric
  integrand therefore reaches Weierstrass first, which gives a longer
  half-angle form than the substitution \(u = \sin x\) would:

```mathematica
In[31]:= Integrate[Cos[x]/(1 + Sin[x]^2), x, Method -> "DerivativeDivides"]
Out[31]= ArcTan[Sin[x]]

In[32]:= Integrate[Cos[x]/(1 + Sin[x]^2), x]
Out[32]= -ArcTan[1/2 Tan[1/2 x]] - ArcTan[1/2 (-5 Tan[1/2 x] - Tan[1/2 x]^3)]
```

- **Pseudo-elliptic integrands.** If `has_pseudoelliptic_radical` (a Sqrt or
  other root of a polynomial of degree \(\ge 3\)) or `has_elliptic_sqrt_kernel`
  holds, `try_derivdivides` runs the direct quotient only
  (`integrate_derivdivides_try_cascade`). The Eliminate search spends seconds per
  branch re-expressing the same elliptic integrand in \(u\). These integrands
  belong to GeneralisedGoursat (stage 17) and the elliptic stage.
- **Chebychev binomials proved non-elementary.** When
  `integrate_chebychev_nonelementary` holds, the cascade skips this stage
  entirely: the substitution search spends 1–3 s and closes nothing. The 2F1
  answer comes from `integrate_chebychev_hypergeometric` at the tail.
- **After it.** A second Chebychev slot (`integrate_chebychev_general_try`) runs
  right after this stage, then RischTranscendental (13), the tables, PolyLog,
  Holonomic, the by-parts stages, ParallelMixedTower (16), GeneralisedGoursat
  (17) and ParallelMixedSpecial (18). Any reduced integral this method creates is
  finished by that same cascade.

---

## 8. Scope and how it fits the cascade

**Pinning.** `Method -> "DerivativeDivides"` runs `integrate_derivdivides_full`:
Pass 1, then Pass 2, with the exponential inverse enabled and **no** time
budget. `Method -> {"DerivativeDivides", "Substitution" -> u}` runs one kernel.
The bare package function `Integrate`DerivativeDivides[f, x]` behaves like the
explicit method:

```mathematica
In[33]:= Integrate`DerivativeDivides[2 x Exp[x^2], x]
Out[33]= E^x^2
```

**Cascade slot.** The stage label is **`12 DerivativeDivides`** in the profile
table (`MATHILDA_INTEGRATE_PROFILE=1`). It runs `try_derivdivides`, which is
`integrate_derivdivides_full_cascade` (both passes) except on the pseudo-elliptic
shapes above.

**Budgets.** These are set in `dd_cascade` and apply only in the Automatic
cascade:

| Bound | Value | What it limits |
|---|---|---|
| `DD_CASCADE_CANDIDATE_SECONDS` | 0.5 s CPU | each kernel trial at the outermost frame, sub-integral included |
| `DD_CANDIDATE_WALL_FACTOR` | 8× | hard elapsed-time backstop per kernel (4 s) |
| `DD_CASCADE_TOTAL_SECONDS` | 3.0 s CPU | the whole stage, summed over kernels |
| `DD_MAX_DEPTH` | 8 | nesting of the method inside its own sub-integrals |

The kernel budget is measured in process CPU time (`clock()`), so the *answer*
does not depend on machine load. When the budget was measured in elapsed time,
a loaded CI runner abandoned a kernel that closes in 0.16 s, and Trager answered
with a 253-leaf RootSum instead. Single sub-evaluations (`Integrate[q_u, u]`, `Eliminate`, `Solve`) are
wrapped by `dd_eval_bounded` in a `TimeConstrained` with the remaining budget,
scaled by the load ratio seen so far. A kernel that runs out is abandoned, the
next one is tried, and the cascade continues. Unlike Trager and Bronstein (stage
17b), this stage is **not** resumed later.

**Recursion guards.** `dd_seen` memoises every integrand attempted in the
current top-level descent. The key is the integrand with its integration variable
renamed to the sentinel `Integrate`DerivativeDivides`$var`, so recurrences that
differ only in the fresh variable are caught. A repeat returns `NULL`
immediately. `dd_depth` and `dd_explicit_depth` are registered with
`tc_register_unwind_counter`, so a `TimeConstrained` abort restores them.

**Correctness.** Every answer passes `PossibleZeroQ[D[r, x] - f]`. A
deliberate design choice drops the follow-up `Simplify` confirmation, which cost
about 1.1 s on `Sqrt[Tan[x]]` and changed no verdict. The method is therefore
exactly as sound as `PossibleZeroQ`'s zero test.

**Known limits.**

- Kernels must occur literally (§6): `Tan[x]` exposes no `Cos[x]`, and
  `Sin[x]^3` exposes no `Cos[x]`.
- The direct replacement is structural: a kernel \(x^2\) does not match a
  quotient that carries \(x^{-2}\).
- Symbolic exponents of \(x\) decline up front.
- The reduced integral must close in the cascade, or the kernel is discarded.
- There is no certificate of non-elementarity and no partial answer.

---

Next: **[Rational functions: Hermite reduction and the Lazard–Rioboo–Trager log part](bronstein-rational.md)** · [All integration methods](index.md)
