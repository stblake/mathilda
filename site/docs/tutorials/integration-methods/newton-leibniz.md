# Definite integration by the Newton–Leibniz rule

`Method -> "NewtonLeibniz"` evaluates a definite integral the way calculus
textbooks do: find an antiderivative \(F\), then take \(F(b) - F(a)\). The rule
is short. Most of the work is the bookkeeping around it, because the
antiderivatives a computer algebra system returns are often **not continuous**
on the interval of integration. The integrand can have poles inside it, and the
antiderivative can cross a branch cut or jump where its formula changes.

```mathematica
In[1]:= Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}, Method -> "NewtonLeibniz"]
Out[1]= (2 Pi)/Sqrt[3]

In[2]:= Integrate[E^(-x) Log[x], {x, 0, Infinity}, Method -> "NewtonLeibniz"]
Out[2]= -EulerGamma
```

The first integrand is smooth and positive, but the textbook antiderivative
\(\tfrac{2}{\sqrt3}\arctan\!\big(\tan(x/2)/\sqrt3\big)\) jumps at \(x=\pi\). Fed
naively into \(F(2\pi)-F(0)\), it gives \(0\) (see §6). The second is improper at
both ends: \(\log x\) is singular at \(0\), the range is infinite, and both
boundary values of \(F\) exist only as **limits**.

Newton–Leibniz is the general-purpose real-axis mechanism of the definite path.
Every specialised definite method (residue, symmetry, Beta, Mellin, King, …) runs
before it and owns its own family. Newton–Leibniz then takes whatever has an
antiderivative, which makes it the definite-integral form of the whole
indefinite cascade.

---

## 1. The mathematical idea

### The fundamental theorem, and when it applies

**Theorem (Newton–Leibniz).** If \(f\) is integrable on \([a,b]\) and \(F\) is
*continuous* on \([a,b]\) with \(F' = f\) on \((a,b)\), then
\(\int_a^b f(x)\,dx = F(b) - F(a)\).

Continuity is the hypothesis that fails in practice. A symbolic antiderivative
is a formula, correct where its derivative equals \(f\), and that can include
points where the formula itself jumps. Jeffrey calls these *spurious
discontinuities*. They come from three sources:

1. **Poles of the integrand.** At a pole of \(f\) inside \((a,b)\) there is no
   continuous \(F\) to begin with. The integral is improper and must be split
   there.
2. **Branch cuts of \(F\).** \(\log\), fractional powers, \(\arg\) and the
   two-argument \(\arctan(u,v)\) jump across their cuts. If \(F\) contains
   \(\log g(x)\) and \(g\) crosses the negative real axis inside \((a,b)\), then
   \(F\) jumps there by \(2\pi i\) times its coefficient, even though \(f\) is
   smooth.
3. **Periodic substitutions.** The Weierstrass substitution \(t=\tan(x/2)\)
   leaves \(\arctan(c\tan(x/2))\), which jumps by \(\pi\) at every odd multiple
   of \(\pi\).

### Improper integrals as limits

If \(p_1<\dots<p_m\) are the interior singular points and \(p_0=a\),
\(p_{m+1}=b\), then on each open piece \((p_i, p_{i+1})\) the antiderivative is
continuous and

\[
\int_a^b f \;=\; \sum_{i=0}^{m} \Big( \lim_{x\to p_{i+1}^-} F(x) \;-\; \lim_{x\to p_i^+} F(x) \Big),
\]

with the integral **convergent** exactly when every one-sided limit is finite.
An infinite endpoint is the plain limit \(x\to\pm\infty\).

### Divergence and the principal value

At a pole of order \(k\ge1\) the integral diverges. For odd \(k\), \(f\) changes
sign across the pole and the two one-sided divergences have opposite signs. The
symmetric excision

\[
\mathrm{PV}\!\int_a^b f \;=\; \lim_{\varepsilon\to0^+}\Big(\int_a^{p-\varepsilon} f + \int_{p+\varepsilon}^b f\Big)
\]

then exists: this is the **Cauchy principal value**. For even \(k\) both sides
diverge with the same sign and no principal value exists. The trap for an
implementation is that the telescoping sum above *silently computes the
principal value* when an odd pole's two infinite limits cancel. For example,
\(\log|x|\) telescopes to \(0\) on \([-1,1]\). An ordinary integral must
therefore test divergence *before* telescoping.

### What Liouville's theorem contributes

The method is exactly as strong as the antiderivative search behind it. When
the indefinite cascade proves \(f\) has no elementary antiderivative (via the
Risch decision procedure and its extensions), Newton–Leibniz has nothing to
evaluate and declines. The definite integral may still have a closed form, and
that case is the reason the specialised definite methods exist.

### References

1. D. J. Jeffrey, "The importance of being continuous", *Mathematics Magazine*
   67 (1994) 294–300.
2. D. J. Jeffrey, A. D. Rich, "The evaluation of trigonometric integrals
   avoiding spurious discontinuities", *ACM Trans. Math. Software* 20 (1994)
   124–135.
3. D. J. Jeffrey, "Integration to obtain expressions valid on domains of maximum
   extent", *Proc. ISSAC '93*, ACM, 34–41.
4. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005 — §2.8, real rational functions and Rioboo's continuous
   arctangent form.
5. T. M. Apostol, *Mathematical Analysis*, 2nd ed., Addison-Wesley, 1974 — the
   fundamental theorem and improper integrals.

---

## 2. Entry points and dispatch

`builtin_integrate` sends any `{x, a, b}` range spec to `integrate_definite`
in `src/calculus/integrate.c`. That function folds iterated specs from the
**last (innermost)** spec outward and runs the definite cascade on each real
range. Newton–Leibniz is `integrate_newton_leibniz_try_pv` in
`src/calculus/integrate_newton_leibniz.c`. It is also exposed directly:

```mathematica
In[3]:= Integrate`NewtonLeibniz[1/(1 + x^2), {x, 0, 1}]
Out[3]= 1/4 Pi
```

Under `Automatic`, and under every pinned *indefinite* method name, the
definite cascade ends in Newton–Leibniz. A pinned indefinite method is passed
through to the inner antiderivative call as `Method -> name`, so that method
supplies \(F\) and Newton–Leibniz evaluates it:

```mathematica
In[4]:= Integrate[Log[x], {x, 1, 2}, Method -> "RischTranscendental"]
Out[4]= -1 + 2 Log[2]
```

Pinning `"NewtonLeibniz"` itself runs Newton–Leibniz with an `Automatic` inner
search (`definite_parse_method` passes `NULL`). The other definite mechanisms
are skipped. Three things still run ahead of it whatever the method:

- the complete-elliptic recogniser for trigonometric quadratics
  (`integrate_elliptic_trig_quadratic`);
- the empty-interval identity, which gives \(0\);
- `DiracDelta` sifting.

Iterated integrals reduce innermost first, so an inner bound may depend on an
outer variable:

```mathematica
In[5]:= Integrate[x^2 + y^2, {x, 0, 1}, {y, 0, 1 - x}]
Out[5]= 1/6
```

---

## 3. Stage 1: the antiderivative

The method calls `Integrate[f, x]`. If the result still contains an `Integrate`
head, the method returns `NULL` and the integral stays unevaluated. It never
fabricates a value. When both bounds are numeric with \(a<b\), the call is
wrapped in `Block[{Integrate`$DefiniteInterval = {a, b}}, …]`. This tells a
stage whose antiderivative carries a piecewise-constant branch term (the
polylogarithm ladder's `Log[G] - L`, which jumps by \(2\pi i\)) to return the
form valid on \((a,b)\).

A proof of non-elementarity is a clean decline, and the indefinite cascade's
`Integrate::nonelem` message is passed on to the user:

```mathematica
In[6]:= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}, Method -> "NewtonLeibniz"]
Out[6]= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, 1/2 Pi}, Method -> "NewtonLeibniz"]
```

The value is \(\pi/4\), which King's rule finds without an antiderivative
([King](king.md)).

---

## 4. Stage 2: the interior poles of the integrand

Poles are collected on the **integrand \(f\) only** (`nl_collect_poles`). A
continuous \(f\) has an antiderivative that is \(C^1\) wherever \(f\) is
continuous. Scanning \(F\) as well would invent breakpoints from the way \(F\) is
written, such as the `Cos[x/2]` hidden in `ArcTan[Tan[x/2]]`. Two sources are
combined:

- the real roots of `Denominator[Together[f]]`, found by
  `Solve[den == 0, x, Reals]` (`nl_add_zero_roots`);
- the zeros of `Cos[u]` under any `Tan[u]`/`Sec[u]`, and of `Sin[u]` under
  `Cot[u]`/`Csc[u]` (`nl_collect_trig_poles`). These are invisible to
  `Together`, because the evaluator keeps the atomic trig head.

The same detector is available as `Integrate`SingularPoints`:

```mathematica
In[7]:= Integrate`SingularPoints[Tan[x] + 1/(x^2 - 2), {x, 0, 5}]
Out[7]= {Sqrt[2], 1/2 Pi, 3/2 Pi}

In[8]:= Integrate`SingularPoints[1/(x^3 - x), {x, -2, 2}]
Out[8]= {-1, 0, 1}
```

`nl_add_zero_roots` handles several cases:

- It solves each factor of a product separately, so a never-zero factor
  cannot spoil the root set.
- It skips `E^u`.
- When `Solve` cannot handle `base^p`, it solves the base instead.
- A periodic family such as `Pi/2 + C[1] Pi` with
  `Element[C[1], Integers]` is expanded into its concrete interior members
  (`nl_enum_periodic_pole`, up to \(10^5\) members).

Each root is classified against the endpoints (`nl_classify`). The test is
order-independent, so reversed limits are handled. A symbolic root such as
\(x=a\) is classified by `Refine` under the call's `Assumptions`
(`nl_classify_symbolic`). If that cannot decide, the pole set is marked
**undecidable** and the method declines:

```mathematica
In[9]:= Integrate[1/(x - a), {x, 0, 1}, Method -> "NewtonLeibniz"]
Out[9]= Integrate[1/(-a + x), {x, 0, 1}, Method -> "NewtonLeibniz"]

In[10]:= Integrate[1/(x - a), {x, 0, 1}, Assumptions -> a > 1, Method -> "NewtonLeibniz"]
Out[10]= Log[-1 + a] - Log[a]
```

There is one rescue. If `Solve` returns only spurious complex conditional roots
(typical for a nowhere-zero trig denominator such as \(2+\cos x\)), then
`nl_denominator_interior_root_scan` samples the denominator at 513 points for a
sign change or near-zero. If it finds no real root, the method proceeds with
the **numeric cross-check forced on** (§6).

---

## 5. Stage 3: divergence before telescoping

For an ordinary (non-PV) integral, `nl_nonintegrable_at` tests every interior
pole **and** every finite endpoint. The point \(p\) is non-integrable when
\(\lim_{x\to p}(x-p)f(x)\) is nonzero or infinite, which means a pole of order
\(\ge1\). A finite value of \(f\) at \(p\) by direct substitution
short-circuits the test. The test reads the integrand, not \(F\)'s boundary
limits. Inside a nested evaluation context those limits can come back as
finite when they are not. On divergence the method emits `Integrate::idiv` and
returns unevaluated:

```mathematica
In[11]:= Integrate[1/x, {x, -1, 1}, Method -> "NewtonLeibniz"]
Out[11]= Integrate[1/x, {x, -1, 1}, Method -> "NewtonLeibniz"]

In[12]:= Integrate[1/(1 - x^2), {x, 0, 1}, Method -> "NewtonLeibniz"]
Out[12]= Integrate[1/(1 - x^2), {x, 0, 1}, Method -> "NewtonLeibniz"]

In[13]:= Integrate[Tan[x], {x, 0, Pi}, Method -> "NewtonLeibniz"]
Out[13]= Integrate[Tan[x], {x, 0, Pi}, Method -> "NewtonLeibniz"]
```

The first would telescope to \(0\) (the principal value). The second has a
boundary pole at \(x=1\). The third has a pole at \(\pi/2\) that only
`nl_collect_trig_poles` can see. Integrable singularities pass through:

```mathematica
In[14]:= Integrate[1/Sqrt[x], {x, 0, 1}, Method -> "NewtonLeibniz"]
Out[14]= 2

In[15]:= Integrate[Log[x], {x, 0, 1}, Method -> "NewtonLeibniz"]
Out[15]= -1
```

---

## 6. Stage 4: cuts, the telescoping sum, and the guards

### Branch cuts of F join the breakpoints

`nl_collect_cuts` walks \(F\) for the following nodes:

- a two-argument `ArcTan[u, v]`, whose cut is where \(v\) changes sign;
- a `Log`, `Arg` or fractional `Power` of a non-real argument, whose cut is
  the zeros of `ComplexExpand[Im[g]]`;
- a `Log`, or a fractional power with a non-polynomial radicand, of a real
  argument, whose cut is where the argument changes sign.

Each crossing inside \((a,b)\) becomes a breakpoint at which \(F\) is taken by
its one-sided limits, never by substitution. A finite endpoint that lies on a
cut is treated the same way. An over-approximated crossing costs one extra
limit and changes nothing. An undecidable crossing set forces the numeric
cross-check.

### Boundary evaluation

`nl_eval_at` substitutes at an ordinary finite point and calls `Refine` under
the assumptions. It falls back to a one-sided `Limit` (`Direction ->
"FromAbove"` at a left end, `"FromBelow"` at a right end) in these cases:

- the substituted value contains a singular sentinel;
- it contains an undecided `0^p`;
- it contains an unresolved `Limit` or `Integrate`;
- a cut head's argument diverges there (`nl_cut_head_arg_diverges`).

At \(\pm\infty\) it uses the plain `Limit`.

### Why substitution alone is wrong, and when it is right

Here is the Weierstrass antiderivative of \(1/(2+\cos x)\) as the indefinite
cascade returns it, beside the bare `ArcTan` form:

```mathematica
In[16]:= F1 = Integrate[1/(2 + Cos[x]), x]
Out[16]= (2 ArcTan[Tan[1/2 x]/Sqrt[3]])/Sqrt[3] + (2 Pi Floor[(-Pi + x)/(2 Pi)])/Sqrt[3]

In[17]:= (F1 /. x -> 2 Pi) - (F1 /. x -> 0)
Out[17]= (2 Pi)/Sqrt[3]

In[18]:= F2 = 2 ArcTan[Tan[x/2]/Sqrt[3]]/Sqrt[3]
Out[18]= (2 ArcTan[Tan[1/2 x]/Sqrt[3]])/Sqrt[3]

In[19]:= (F2 /. x -> 2 Pi) - (F2 /. x -> 0)
Out[19]= 0
```

The `Floor` term cancels the \(\arctan\) jump exactly, so \(F_1\) is continuous
and plain substitution is correct. \(F_2\) has the same derivative and gives
\(0\). Newton–Leibniz cannot tell a correction term from a coincidence, so it
**fingerprints** \(F\) for the shapes that can carry an uncorrected jump. Any
one of these forces the NIntegrate cross-check (§7):

| Fingerprint | Detector |
|---|---|
| a step head over \(x\): `Floor`, `Ceiling`, `Round`, `Sign`, `UnitStep`, `Piecewise`, `Mod`, `Quotient` | `nl_has_step_head` |
| `ArcTan`/`ArcCot`/`ArcTanh`/`ArcCoth` over a `Tan`/`Cot`/`Sec`/`Csc` | `nl_has_arctrig_over_pole` |
| `ArcTan`/`ArcCot` of a quotient with an \(x\)-denominator | `nl_has_arctan_of_quotient` |
| a radical whose radicand changes sign or vanishes inside \((a,b)\) (257-point scan) | `nl_find_radical_hazard` |
| `Log`/`PolyLog` of an argument containing \(e^{cx}\) | `nl_has_exp_polylog` |
| `EllipticF`/`EllipticE`/`EllipticPi` over \(x\) | `nl_has_elliptic_head` |

Here is a smooth trigonometric rational whose antiderivative is written with a
two-argument `ArcTan` whose cut sits at \(x=\pi/2\). The cut becomes a
breakpoint, and the value agrees with quadrature:

```mathematica
In[20]:= Integrate[Sin[x] Sin[11 x]/(26/25 - 2/5 Cos[2 x]), {x, 0, Pi}, Method -> "NewtonLeibniz"]
Out[20]= 1/7500 Pi

In[21]:= Chop[N[Pi/7500] - NIntegrate[Sin[x] Sin[11 x]/(26/25 - 2/5 Cos[2 x]), {x, 0, Pi}]]
Out[21]= 0
```

---

## 7. Stage 5: checks on the telescoped value

After the sum is formed, five checks run in order.

**1. Divergence sentinel.** An infinite or `Indeterminate` total emits
`Integrate::idiv` and declines.

**2. Undecided residue.** A surviving `Limit`, `Integrate` or `Interval`, a
stray \(x\), a buried singular value, or an undecided `0^p` means the method
declines.

**3. Complex value of a real integrand.** If \(f\) has no explicit `Complex`
and the total is numerically complex, the method samples \(f\) at seven
interior points (`nl_complex_valued_inside`). If \(f\) is real everywhere, the
imaginary part is a branch-crossing artifact at a missed singularity: idiv,
decline. If \(f\) itself is complex inside \((a,b)\), the value is legitimate
and is accepted only if it matches a complex `NIntegrate`
(`nl_crosscheck_complex_ok`):

```mathematica
In[22]:= Integrate[Log[x], {x, -1, 1}, Method -> "NewtonLeibniz"]
Out[22]= -2 + I Pi

In[23]:= Integrate[1/x^(1/3), {x, -1, 8}, Method -> "NewtonLeibniz"]
Out[23]= 6 - 3/2 (-1)^(2/3)
```

`x^(-1/3)` is the principal branch, so it is complex for \(x<0\). It is not the
real cube root.

**4. Real form.** A real value telescoped from a complex-written antiderivative
is passed through `Simplify[ComplexExpand[…]]`. The rewrite is adopted only if
it is free of `I` and numerically equal to the original. This is limited to
values under 400 nodes that carry `PolyLog`, `Catalan` or `Log`:

```mathematica
In[24]:= Integrate[x Csc[x], {x, 0, Pi/2}, Method -> "NewtonLeibniz"]
Out[24]= 2 Catalan
```

**5. Continuity guard.** If a fingerprint fired, or pole detection was
incomplete, the value must agree with `NIntegrate` to a relative \(10^{-3}\)
(`nl_crosscheck_ok`). The bounds must also be numeric or \(\pm\infty\).
Otherwise the method declines. The tolerance is loose on purpose: an
uncorrected branch jump is \(O(\pi)\), far above quadrature noise.

Afterwards the dispatcher applies `fe_reduce_definite_result` (special-value
cleanup), a `Refine` under any `Assumptions`, and a last guard that discards a
result still depending on \(x\).

---

## 8. Principal values

`PrincipalValue -> True` routes interior poles to `nl_principal_value`. The
**odd-order gate** probes \(f\) at \(p\pm\delta\), where \(\delta\) is a
thousandth of the distance to the nearest feature, capped at \(10^{-3}\), and
requires a sign change at every pole. A symbolic pole must instead be provably
*simple*: \(\lim (x-p)f\) is a nonzero finite residue under the assumptions.
The value is then \(\operatorname{Re}[F(b)-F(a)]\) with the real-branch
antiderivative. The \(\pm i\pi\,\mathrm{Res}\) picked up crossing each odd pole
is purely imaginary, and taking `Re` removes it. An even-order pole emits idiv.

```mathematica
In[25]:= Integrate[1/x, {x, -1, 2}, PrincipalValue -> True, Method -> "NewtonLeibniz"]
Out[25]= Log[2]

In[26]:= Integrate[1/x^2, {x, -1, 1}, PrincipalValue -> True, Method -> "NewtonLeibniz"]
Out[26]= Integrate[1/x^2, {x, -1, 1}, PrincipalValue -> True, Method -> "NewtonLeibniz"]

In[27]:= Integrate[1/(x - a), {x, 0, 1}, PrincipalValue -> True, Assumptions -> 0 < a < 1, Method -> "NewtonLeibniz"]
Out[27]= Log[1 - a] - Log[a]

In[28]:= Integrate[x/(x^2 - 4), {x, 0, 3}, PrincipalValue -> True, Method -> "NewtonLeibniz"]
Out[28]= 1/2 (-2 Log[2] + Log[5])
```

With symbolic bounds, `Assumptions` are required. Under assumptions,
`nl_split_logs` rewrites the real part as logs of moduli, which is why In[27]
comes out as `Log[1 - a] - Log[a]` rather than inside `Re[...]`.

---

## 9. Worked examples, easy to hard

A proper rational integral, and a classical improper one with an infinite end:

```mathematica
In[29]:= Integrate[1/(1 + x^3), {x, 0, 1}, Method -> "NewtonLeibniz"]
Out[29]= Pi/(3 Sqrt[3]) + 1/3 Log[2]

In[30]:= Integrate[x E^(-x), {x, 0, Infinity}, Method -> "NewtonLeibniz"]
Out[30]= 1
```

A symbolic endpoint, closed by `Refine` of the boundary value
(`ArcSin[a/Sqrt[a^2]]` becomes `Pi/2` for \(a>0\)):

```mathematica
In[31]:= Integrate[1/Sqrt[a^2 - x^2], {x, 0, a}, Assumptions -> a > 0, Method -> "NewtonLeibniz"]
Out[31]= 1/2 Pi
```

An improper integral with an antiderivative check:

```mathematica
In[32]:= Integrate[1/(x Log[x]^2), {x, 2, Infinity}, Method -> "NewtonLeibniz"]
Out[32]= 1/Log[2]

In[33]:= G = Integrate[1/(x Log[x]^2), x]
Out[33]= -1/Log[x]

In[34]:= Simplify[D[G, x] - 1/(x Log[x]^2)]
Out[34]= 0
```

Special-function antiderivatives: the inverse-tangent integral, and the sine
integral at infinity:

```mathematica
In[35]:= Integrate[ArcTan[x]/x, {x, 0, 1}, Method -> "NewtonLeibniz"]
Out[35]= Catalan

In[36]:= Integrate[Sin[x]/x, {x, 0, Infinity}, Method -> "NewtonLeibniz"]
Out[36]= 1/2 Pi
```

Two full periods of a Weierstrass integrand. The `Floor` correction is
continuous across \(x=\pi\) and \(3\pi\), and the cross-check confirms it:

```mathematica
In[37]:= Integrate[1/(5 + 4 Cos[x]), {x, 0, 4 Pi}, Method -> "NewtonLeibniz"]
Out[37]= 4/3 Pi
```

Reversed and half-infinite reversed limits:

```mathematica
In[38]:= Integrate[x^2, {x, 1, 0}, Method -> "NewtonLeibniz"]
Out[38]= -1/3

In[39]:= Integrate[1/(1 + x^2), {x, 2, -Infinity}, Method -> "NewtonLeibniz"]
Out[39]= -1/2 Pi - ArcTan[2]
```

---

## 10. Interaction with neighbouring methods

- **Residue, Symmetry, Beta, Mellin, King, …** run first under `Automatic`
  (confidence-first ordering). Each closes a family *without* an
  antiderivative, so Newton–Leibniz only sees what they decline. That is why
  `Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}]` is \(\pi/4\) under
  `Automatic` even though Newton–Leibniz has no answer for it (In[6]).
- **Roach PV** runs after Newton–Leibniz under `PrincipalValue -> True`. The
  dispatcher brackets the Newton–Leibniz call with
  `integrate_idiv_defer_begin/end`, so its idiv is held until Roach's PV theorem has also declined.
- **DiffUnderInt, elliptic, Roach late, and the G&R table** run after it. They
  are the fallbacks for parameter-dependent and special-function integrals.

**Symmetry** needs the half integral in closed form. When the half has no
closed antiderivative, Symmetry declines. Newton–Leibniz can still telescope a
complex-written antiderivative of the whole interval to the exact \(0\):

```mathematica
In[40]:= Integrate[x^3 Cos[x]/(1 + x^4), {x, -1, 1}, Method -> "NewtonLeibniz"]
Out[40]= 0
```

---

## 11. Scope and how it fits the cascade

**Pinning.** Use `Method -> "NewtonLeibniz"` or
`Integrate`NewtonLeibniz[f, {x, a, b}]`. The second takes no options, so pin
the method when you need `Assumptions` or `PrincipalValue`.

**Cascade position.** This is a stage of the *definite* dispatcher
(`integrate_definite`), not of the indefinite stage table. It has no
`NN` label in the `MATHILDA_INTEGRATE_PROFILE` list (`08b Trager`,
`16 ParallelMixedTower`, `17 GeneralisedGoursat`, `17b Trager/Bronstein
resumed`, …). Those labels profile the inner `Integrate[f, x]` it calls. Under
`Automatic` it runs after Roach's early Meijer-G stage and before
`SinPowerMonomial`/`RationalLog` (pinned only), `DiffUnderInt`, the late
elliptic/Roach stages and the G&R table.

**Budgets.** Newton–Leibniz has no clock of its own. Its cost is the inner
antiderivative search, which runs under the cascade's `TimeConstraint`: a 3 s
default armed once per top-level evaluation (`integrate_arm_budget`). Pass
`TimeConstraint -> t` (or `Infinity`) on the definite call to change it. A
pinned indefinite method is unbounded unless you pass `TimeConstraint`. The
definite stage only sees the `F` that the budgeted search returns. The
NIntegrate cross-checks are numeric gates, not budgets.

**What it declines.**

- an antiderivative containing `Integrate`;
- an undecidable pole set that the numeric scan cannot clear;
- a divergent integral (emits `Integrate::idiv`);
- an unresolved boundary limit;
- a complex value of a real integrand (emits `Integrate::idiv`);
- a fingerprinted value that fails, or cannot run, its NIntegrate cross-check.

**Endpoints that need a one-sided limit.**

An **endpoint exactly at a Weierstrass pole** of a `Floor`-corrected
antiderivative is read by a one-sided limit. `Limit` resolves a `Floor`,
`Ceiling`, `Round` or `IntegerPart` wherever it sits in the antiderivative:
off its jump set the head is locally constant, and at a jump the side of the
directed limit picks the value. At \(x=3\pi\) both one-sided limits of the
antiderivative are \(\pi/\sqrt3\), so the value is \(\sqrt3\,\pi\):

```mathematica
In[41]:= Integrate[1/(2 + Cos[x]), {x, 0, 3 Pi}, Method -> "NewtonLeibniz"]
Out[41]= Sqrt[3] Pi
```

A **symbolic-exponent boundary** such as `0^(1 + n)` is decided from the sign
of the exponent: `Refine[0^(1 + n), n > -1]` is `0`, and `Limit` at
\(x\to0\) reads a positive real exponent the same way. The pinned method and
the Beta stage, which owns this family under `Automatic`, agree:

```mathematica
In[42]:= Integrate[x^n, {x, 0, 1}, Assumptions -> n > -1, Method -> "NewtonLeibniz"]
Out[42]= 1/(1 + n)

In[43]:= Integrate[x^n, {x, 0, 1}, Assumptions -> n > -1]
Out[43]= 1/(1 + n)
```

**Known limits.**

- Principal values **without** `Assumptions` can come back with an unevaluated
  `Re[...]` around an equal-but-unsimplified value, because `nl_split_logs`
  only runs under assumptions.

An antiderivative that is, or contains, a singular sentinel (`Indeterminate`,
`ComplexInfinity`) counts as no antiderivative: the stage declines silently and
the cascade continues, rather than telescoping the sentinel into a spurious
`Integrate::idiv`.

!!! note "Decline rather than guess"
    Each heuristic step (the numeric pole scan, the jump fingerprints, the
    real-form rewrite) either is confirmed exactly or numerically, or leads to
    `NULL`. A definite integral left unevaluated can still be handled by a later
    stage or the user. A wrong closed form cannot be caught downstream.

---

Next: **[Definite integrals of piecewise integrands](piecewise.md)** · [All integration methods](index.md)
