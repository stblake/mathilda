# Integration by symmetry: odd and even integrands

`Method -> "Symmetry"` reduces a definite integral over an interval symmetric
about the origin, \([-c, c]\) or the whole line, using the **parity** of the
integrand. An odd integrand integrates to \(0\) and needs no antiderivative. An
even one integrates to twice its half. Most of the benefit is in the second
case. A half-line integral \(\int_0^\infty\) is the natural domain of the
Mellin, Beta and integral-representation machinery, and that machinery does
not apply to the whole line.

```mathematica
In[1]:= Integrate[E^(-x^2), {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[1]= Sqrt[Pi]

In[2]:= Integrate[x^3/(1 + x^2), {x, -a, a}, Method -> "Symmetry"]
Out[2]= 0
```

The Gaussian has no elementary antiderivative. Halved, it becomes the Mellin
transform \(\int_0^\infty e^{-x^2}\,dx=\tfrac12\Gamma(\tfrac12)\). The second
integral is \(0\) for every \(a\), by parity alone.

The method is narrow, and it is deliberately careful about convergence.
"Odd, therefore zero" is the most common way a definite-integration routine
returns a wrong answer: the rule is false whenever the integral diverges.

---

## 1. The mathematical idea

**Theorem.** Let \(f\) be integrable on \([-c,c]\), with \(0<c\le\infty\) and the
integral taken as an absolutely or conditionally convergent improper integral
when \(c=\infty\) or \(f\) has singularities.

- If \(f(-x)=-f(x)\) (odd), then \(\int_{-c}^{c} f = 0\).
- If \(f(-x)=f(x)\) (even), then \(\int_{-c}^{c} f = 2\int_0^c f\).

*Proof.* Substitute \(x\mapsto -x\) on \([-c,0]\):
\(\int_{-c}^0 f(x)\,dx = \int_0^c f(-x)\,dx = \mp\int_0^c f\).

The hypothesis that matters is **convergence of the half**. If
\(\int_0^c f\) diverges, then \(\int_{-c}^c f\) diverges too. In the odd case
the symmetric limit \(\lim_{R\to\infty}\int_{-R}^{R} f\) is still \(0\), but that
limit is the **principal value**, not the integral. Two classic traps:

\[
\int_{-\infty}^{\infty}\frac{x}{1+x^2}\,dx \ \text{diverges, although}\ \mathrm{PV}=0;
\qquad
\int_{-1}^{1}\frac{dx}{x}\ \text{diverges, although}\ \mathrm{PV}=0.
\]

The first diverges at the ends of the line, the second at the centre. The
method checks for both separately.

### References

1. T. M. Apostol, *Calculus*, Vol. 1, 2nd ed., Wiley, 1967 — integrals of
   odd, even and periodic functions.
2. G. H. Hardy, *A Course of Pure Mathematics*, 10th ed., Cambridge, 1952 — on
   infinite integrals and the distinction between convergence and the
   symmetric limit.
3. E. T. Whittaker, G. N. Watson, *A Course of Modern Analysis*, 4th ed.,
   Cambridge, 1927 — improper integrals and the Cauchy principal value.

---

## 2. The algorithm as implemented

The whole method is `integrate_symmetry_try` in
`src/calculus/integrate_symmetry.c`, about 120 lines. The steps:

1. **Symmetric interval** (`interval_is_symmetric`). The interval qualifies if
   it is \((-\infty,\infty)\), with `-Infinity` matched both as
   `DirectedInfinity[-1]` and as `Times[-1, Infinity]`, which is how the parser
   stores it. Otherwise it qualifies if `Simplify[a + b]` is exactly `0`.
   One-sided infinite intervals are rejected.
2. **No pole at the centre** (`pole_at_center`). Compute
   `Limit[x f, x -> 0]`. A nonzero finite value is a simple pole, and a
   non-finite value a higher-order pole; either way the method declines. An
   undecided limit is not treated as a pole.
3. **Reflect.** Evaluate `f /. x -> -x`.
4. **Odd test.** `Simplify[f + f(-x)]` must be literally `0` (or `0.`). This
   is a proof, not `PossibleZeroQ`, which can mistake a fast-decaying
   expression for zero.
5. **Odd case.** Compute the half `Integrate[f, {x, 0, c}]` (`half_integral`).
   If it is a finite value, return `0`. Otherwise decline.
6. **Even test.** `Simplify[f - f(-x)] === 0`.
7. **Even case.** Compute the half. If it is finite, return
   `Simplify[2 half]`. Otherwise decline.

A half counts as **finite** (`is_finite_value`) when it is free of \(x\) and
mentions none of `Infinity`, `ComplexInfinity`, `Indeterminate`, `Undefined`,
`DirectedInfinity` or an unevaluated `Integrate`. A `ConditionalExpression` is
accepted, and zeroing or doubling it stays correct.

!!! note "The half runs the full cascade"
    `half_integral` calls `Integrate[f, {x, 0, c}]` with no `Method`. So even
    under `Method -> "Symmetry"` the half is evaluated by the whole definite
    cascade: residue, Beta, Mellin, Newton–Leibniz, and the rest. The pin only
    stops *this* call from falling through to other methods.
    `Assumptions` and `PrincipalValue` are passed to the half. Any
    `Integrate::idiv` the half raises is held and dropped
    (`integrate_idiv_defer_begin/end`), because it would name \(\{0, c\}\)
    rather than the interval the user gave.

### Parity is proved, not guessed

```mathematica
In[3]:= Integrate[Sin[x]^7 Cos[x]^2, {x, -Sqrt[2], Sqrt[2]}, Method -> "Symmetry"]
Out[3]= 0

In[4]:= Integrate[x^2 Cos[x], {x, -a, a}, Method -> "Symmetry"]
Out[4]= 4 a Cos[a] + (-4 + 2 a^2) Sin[a]

In[5]:= Integrate`Symmetry[x^4, {x, -c, c}]
Out[5]= 2/5 c^5
```

In In[3] the endpoints \(\pm\sqrt2\) pass because `Simplify[-Sqrt[2] + Sqrt[2]]`
is `0`. In In[4] the half \(\int_0^a x^2\cos x\,dx\) is evaluated by
Newton–Leibniz and doubled.

### What it rejects at the gates

An asymmetric interval, an integrand with no parity, and a centre pole are all
declined before any integration is attempted:

```mathematica
In[6]:= Integrate[x^4, {x, -2, 1}, Method -> "Symmetry"]
Out[6]= Integrate[x^4, {x, -2, 1}, Method -> "Symmetry"]

In[7]:= Integrate[Sin[x] + Cos[x], {x, -1, 1}, Method -> "Symmetry"]
Out[7]= Integrate[Cos[x] + Sin[x], {x, -1, 1}, Method -> "Symmetry"]

In[8]:= Integrate[1/x, {x, -1, 1}, Method -> "Symmetry"]
Out[8]= Integrate[1/x, {x, -1, 1}, Method -> "Symmetry"]
```

An *integrable* singularity at the centre is not a pole by the
`Limit[x f, x -> 0]` test, so it passes:

```mathematica
In[9]:= Integrate[1/Sqrt[Abs[x]], {x, -1, 1}, Method -> "Symmetry"]
Out[9]= 4

In[10]:= Integrate[Log[x^2], {x, -1, 1}, Method -> "Symmetry"]
Out[10]= -4
```

---

## 3. Convergence of the half

The odd rule needs a convergent half. The method asks the shared convergence
certificate first: every singular point of the half and an infinite end are
checked by their local exponents, without integrating. Only when the
certificate cannot decide does it fall back to evaluating the half in closed
form. Three cases show where this matters.

The half of \(x/(1+x^2)\) is \(\tfrac12\log(1+x^2)\big|_0^\infty=\infty\), so the
integral diverges and the method declines instead of answering \(0\). A
rapidly decaying odd integrand has a finite half, and the method returns
\(0\):

```mathematica
In[11]:= Integrate[x/(1 + x^2), {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[11]= Integrate[x/(1 + x^2), {x, -Infinity, Infinity}, Method -> "Symmetry"]

In[12]:= Integrate[x E^(-x^2), {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[12]= 0

In[13]:= Integrate[Sin[x]/(1 + x^2), {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[13]= 0
```

The half of In[13] is non-elementary (a combination of the hyperbolic sine and
cosine integrals), but the definite cascade closes it, which is enough.

**A finite half that the cascade cannot close.** The cascade has no closed
form for \(\int_0^1 x^3\cos x/(1+x^4)\,dx\), but the integrand is bounded on a
finite interval, so the certificate proves the half convergent and the odd rule
returns \(0\) without it:

```mathematica
In[14]:= Integrate[x^3 Cos[x]/(1 + x^4), {x, -1, 1}, Method -> "Symmetry"]
Out[14]= 0
```

The same certificate closes \(\sin x\,e^{x^2}\) on a symmetric interval,
\(\sin x/\sqrt{|x|}\) (an integrable centre), and \(x e^{-x^2}\cos x^3\) on the
whole line. It never certifies \(\tan x\) on \([-2,2]\) or \(\sin x/x^2\) on
\([-1,1]\).

---

## 4. Worked examples, easy to hard

The even reduction pays off on the whole line, where it hands a non-rational
integrand to the Mellin and Ramanujan stages, which only work on
\([0,\infty)\):

```mathematica
In[15]:= Integrate[1/Sqrt[1 + x^4], {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[15]= Gamma[1/4]^2/(2 Sqrt[Pi])

In[16]:= Chop[N[Gamma[1/4]^2/(2 Sqrt[Pi])] - NIntegrate[1/Sqrt[1 + x^4], {x, -Infinity, Infinity}]]
Out[16]= 0

In[17]:= Integrate[Exp[-x^4], {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[17]= 1/2 Gamma[1/4]
```

A parametric Gaussian (`Assumptions` reach the half), a Gaussian Fourier
transform, and a power of the sinc function:

```mathematica
In[18]:= Integrate[E^(-a x^2), {x, -Infinity, Infinity}, Assumptions -> a > 0, Method -> "Symmetry"]
Out[18]= Sqrt[Pi/a]

In[19]:= Integrate[Cos[x] E^(-x^2), {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[19]= Sqrt[Pi]/E^(1/4)

In[20]:= Integrate[Sin[x]^4/x^4, {x, -Infinity, Infinity}, Method -> "Symmetry"]
Out[20]= 2/3 Pi
```

In In[20], `Limit[x Sin[x]^4/x^4, x -> 0]` is \(0\), so the removable
singularity at the centre is not mistaken for a pole.

**Principal values.** With `PrincipalValue -> True` the half is also taken as a
principal value. Halving the line moves the pole at \(x=-1\) out of the
interval, and the pole at \(x=1\) is handled by the half's own PV computation:

```mathematica
In[21]:= Integrate[Cos[x]/(x^2 - 1), {x, -Infinity, Infinity}, PrincipalValue -> True, Method -> "Symmetry"]
Out[21]= -Pi Sin[1]
```

---

## 5. Interaction with neighbouring methods

The definite dispatcher (`integrate_definite` in `src/calculus/integrate.c`)
places Symmetry **after** these stages:

- the empty-interval and `DiracDelta` identities;
- the whole-line `Log[Abs[affine]]/quadratic` stage;
- `Piecewise` splitting;
- `Residue`.

It places Symmetry **before** these:

- the Mellin-log, `[0,1]` Beta/series/Feynman block;
- trig-power, King;
- Ramanujan;
- Newton–Leibniz.

The placement was chosen for these reasons:

- **Residue first.** It owns the rational and Fourier families on the line,
  and running Symmetry ahead of it changed residue's established output forms.
- **Piecewise first.** Under `Automatic`, `Abs`, `Sign` and the other step
  heads are split by the piecewise stage before Symmetry sees them.
- **Mellin/Ramanujan after.** The even reduction exists to feed them, as in
  In[1] and In[15]–In[17].
- **Newton–Leibniz after.** On a decline, Newton–Leibniz still sees the whole
  interval. It does its own divergence test (idiv on In[8] and In[11]).
- **Undefined functions.** Under `Automatic` an integrand containing an
  undefined `f[x]` skips the stage (`def_has_undefined_function`). A pinned
  method still runs. `Integrate[f[x] - f[-x], {x, -1, 1}, Method -> "Symmetry"]`
  and `Integrate`Symmetry[f[x] - f[-x], {x, -1, 1}]` decline all the same,
  because nothing proves an unknown \(f\) integrable.

Because residue runs first, an even rational integral keeps residue's answer.
Pinned, Symmetry still handles a step head such as `Abs`, because the half's
own cascade splits it:

```mathematica
In[22]:= Integrate[x^2/(1 + x^4), {x, -Infinity, Infinity}]
Out[22]= Pi/Sqrt[2]

In[23]:= Integrate[Abs[x], {x, -2, 2}, Method -> "Symmetry"]
Out[23]= 4
```

---

## 6. Scope and how it fits the cascade

**Pinning.** `Method -> "Symmetry"` is strict: Newton–Leibniz and every other
mechanism are skipped for that call, though not for the half. The explicit
entry point `Integrate`Symmetry[f, {x, a, b}]` accepts `Assumptions` and
`PrincipalValue` options.

**Cascade position.** This is a definite-path stage. It has no `NN` label in
the indefinite profile table (`08b Trager`, `16 ParallelMixedTower`,
`17 GeneralisedGoursat`, `17b Trager/Bronstein resumed`, `18
ParallelMixedSpecial`, …), which covers only antiderivative searches.

**Budgets.** None of its own. The cost is two `Simplify` proofs, one `Limit`,
and the half integral. The half's antiderivative search runs under the
cascade's `TimeConstraint` (3 s default, `TimeConstraint -> t` on the call).
That is why a decline can take seconds: when the certificate cannot decide,
the time goes on the half.

**What it declines.**

- an interval not symmetric about \(0\), including half-lines (unless it is a
  full period of a trigonometric integrand, which is moved to the centred one);
- a pole of order \(\ge1\) at \(x=0\);
- no provable parity;
- a half that is divergent, or that neither the certificate nor a closed form
  shows convergent.

**Known limits.**

- Parity is about the origin only. Symmetry about another centre
  (\(f(a+b-x)=\pm f(x)\)) is the job of [King's rule](king.md).
- Periodicity is used only to move an interval. For a trigonometric \(f\) with
  \(f(x+T)=f(x)\) proved by `Simplify`, and \(T=b-a\) a rational multiple of
  \(\pi\), the integral over \([a,b]\) is the integral over the centred period
  \([-T/2,T/2]\), where the parity rules apply: \(\sin^5x\) on
  \([\pi/3,\pi/3+2\pi]\) is \(0\), and \(\cos^4x\) on \([1,1+\pi]\) is \(3\pi/8\).
  A full period is not reduced to a shorter one.
- The odd rule needs a convergence proof: the certificate, or a closed-form
  half (§3).

---

Next: **[King's rule: reflection about the midpoint](king.md)** · [All integration methods](index.md)
