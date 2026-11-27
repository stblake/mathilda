# Wallis integrals: the TrigPower method

`Method -> "TrigPower"` evaluates the **Wallis-type integrals**

\[
\int_0^{c} \sin^m x\,\cos^n x\,dx, \qquad c \in \{\tfrac{\pi}{2},\ \pi,\ 2\pi\},
\]

for exponents \(m, n\) that may be fractional, negative or symbolic. It is
one of the Euler–Beta reductions in `src/calculus/integrate_beta.c`, and the
entry point is `integrate_trigpower_try`. The explicit builtin is
`` Integrate`TrigPower[f, {x, 0, c}] ``.

```mathematica
In[1]:= Integrate[Sqrt[Sin[x]] Sqrt[Cos[x]], {x, 0, Pi/2}, Method -> "TrigPower"]
Out[1]= Gamma[3/4]^2/Sqrt[Pi]

In[2]:= Integrate[Sin[x]^a Cos[x]^b, {x, 0, Pi/2}, Method -> "TrigPower"]
Out[2]= ConditionalExpression[1/2 Beta[1/2 (1 + a), 1/2 (1 + b)], 1/2 (1 + Re[a]) > 0 && 1/2 (1 + Re[b]) > 0]
```

The first integrand has no elementary antiderivative, so the Newton–Leibniz
route (find \(F\), then evaluate \(F(\pi/2) - F(0)\)) cannot work. The definite
integral is still a single Beta value. The method exists for this class: the
antiderivative is an *incomplete* Beta function, but over a quarter, half or
full period the integral is a *complete* Beta function, which needs no
antiderivative. Before it existed, a symbolic-exponent integrand like `In[2]`
sent the cascade into an elementary-antiderivative search that could not
succeed.

---

## 1. The mathematical idea

### The Beta function in trigonometric form

Substitute \(t = \sin^2 x\) on \([0, \pi/2]\). Then \(dt = 2\sin x\cos x\,dx\),
\(\cos^2 x = 1 - t\), and

\[
\int_0^{\pi/2} \sin^m x\,\cos^n x\,dx
 \;=\; \tfrac12 \int_0^1 t^{\frac{m-1}{2}} (1-t)^{\frac{n-1}{2}}\,dt
 \;=\; \tfrac12\, B\!\left(\tfrac{m+1}{2},\, \tfrac{n+1}{2}\right),
\]

valid exactly when the Beta integral converges:
\(\operatorname{Re} m > -1\) and \(\operatorname{Re} n > -1\). With
\(B(p,q) = \Gamma(p)\Gamma(q)/\Gamma(p+q)\) this is the classical Wallis
formula. For \(m = 2k\), \(n = 0\) it gives

\[
W_{2k} = \int_0^{\pi/2} \sin^{2k} x\,dx = \frac{(2k-1)!!}{(2k)!!}\cdot\frac{\pi}{2},
\qquad
W_{2k+1} = \frac{(2k)!!}{(2k+1)!!},
\]

and \(W_{2k}/W_{2k+1} \to 1\) is Wallis' product for \(\pi/2\).

### Why there is no antiderivative to use

Under the same substitution, \(\sin^m x \cos^n x\,dx\) becomes the binomial
differential \(\tfrac12 t^{p}(1-t)^{q}\,dt\) with \(p = (m-1)/2\),
\(q = (n-1)/2\). Chebyshev's theorem on binomial differentials, a special case
of Liouville's theorem, says \(\int t^p (1-t)^q\,dt\) is elementary **iff** one
of \(p\), \(q\), \(p+q\) is an integer. For \(m = n = 1/2\) these are
\(-1/4, -1/4, -1/2\), so \(\int \sqrt{\sin x \cos x}\,dx\) is not elementary.
The definite value is still \(\Gamma(3/4)^2/\sqrt\pi\). TrigPower uses the
*definite* identity and never needs the indefinite integral.

### Extending to a half and a full period

Two reflections reduce \([0,\pi]\) and \([0,2\pi]\) to the quarter period:

- \(x \mapsto \pi - x\) fixes \(\sin x\) and negates \(\cos x\). So on
  \([0, \pi]\) the integral is \(0\) when \(n\) is an odd integer, and twice the
  quarter-period value when \(n\) is an even integer. Because \(\sin x \ge 0\)
  on \([0,\pi]\), \(m\) may stay symbolic.
- \(x \mapsto 2\pi - x\) negates \(\sin x\). So on \([0, 2\pi]\) the integral
  is \(0\) when \(m\) is odd, and by the same argument \(0\) when \(n\) is odd.
  When both are even it is four times the quarter-period value.

### References

1. J. Wallis, *Arithmetica Infinitorum*, Oxford, 1656. The product formula
   for \(\pi/2\).
2. P. L. Chebyshev, "Sur l'intégration des différentielles irrationnelles,"
   *J. Math. Pures Appl.* **18** (1853) 87–111. The binomial-differential
   theorem.
3. NIST *Digital Library of Mathematical Functions*, §5.12 (Beta function),
   eq. 5.12.2, [dlmf.nist.gov/5.12](https://dlmf.nist.gov/5.12).
4. I. S. Gradshteyn, I. M. Ryzhik, *Table of Integrals, Series, and Products*,
   7th ed., Academic Press, 2007, §3.62.

---

## 2. Recognition: what the code checks

`integrate_trigpower_try` is a short, strictly structural recognizer:

1. **Lower limit.** `a` must be the literal integer `0`.
2. **Upper limit.** `trig_interval(b)` simplifies \(b/\pi\) and accepts only
   `1/2`, `1` or `2`. Anything else, including \([0, \pi/4]\) or
   \([\pi/2, \pi]\), declines.
3. **Factor walk.** `for_each_factor` visits each factor of a `Times` and
   `trig_visit` sorts it:
   - an \(x\)-free factor is folded into the constant \(C\);
   - `Sin[x]` or `Cos[x]`, with an argument of exactly `x`, adds 1 to \(m\)
     or \(n\);
   - `Sin[x]^e` or `Cos[x]^e`, with an \(x\)-free exponent `e`, adds `e`;
   - **any other factor rejects the integrand.**

   So `Sin[2 x]`, `Tan[x]`, `Sec[x]`, `Csc[x]` and `x Sin[x]` are all out of
   scope. This matters because the evaluator rewrites `Sin[x]^(-1)` as `Csc[x]`
   and `Sin[x]^(-1) Cos[x]` as `Cot[x]`. A negative *integer* power therefore
   usually reaches the method in a form it does not read. Fractional powers
   are not rewritten, so `Sin[x]^(1/3) Cos[x]^(-1/3)` stays readable.
4. **Parity gate.** On \([0,\pi]\), \(n\) must be a non-negative integer. On
   \([0, 2\pi]\), both \(m\) and \(n\) must be. If they are not, the method
   declines.

---

## 3. The algorithm

**Stage 1: the quarter-period value.** The method builds
\(Q = \tfrac12 B\big(\tfrac{m+1}{2}, \tfrac{n+1}{2}\big)\) with the two Beta
arguments simplified.

**Stage 2: the interval multiplier.** On \([0,\pi/2]\) the multiplier is 1. On
\([0,\pi]\) it is 2 for even \(n\), and the value is \(0\) for odd \(n\). On
\([0,2\pi]\) it is 4 when \(m, n\) are both even, and the value is \(0\)
otherwise.

**Stage 3: the convergence gate.** `beta_gate` (shared with the `[0,1]` Beta
stage) asks the sign prover whether
\(\tfrac{m+1}{2} > 0 \wedge \tfrac{n+1}{2} > 0\) holds under the
`Assumptions`, retrying with `Refine` when `Simplify` leaves it open. The
three outcomes are:

| Verdict | Result |
|---|---|
| proved | the bare value \(C \cdot \text{mult} \cdot Q\) |
| refuted | decline (unevaluated) |
| undecided | `ConditionalExpression[value, Re[...] > 0 && Re[...] > 0]` |

A value that comes out non-finite (`mentions_nonfinite`) also declines. There
is no numerical cross-check: the identity is exact once the strip holds.

```mathematica
In[3]:= Integrate[Sin[x]^4 Cos[x]^2, {x, 0, Pi/2}, Method -> "TrigPower"]
Out[3]= 1/32 Pi

In[4]:= Integrate[c Sin[x]^3 Cos[x]^5, {x, 0, Pi/2}, Method -> "TrigPower"]
Out[4]= 1/24 c
```

`In[4]` is \(\tfrac12 B(2, 3) = \tfrac12 \cdot \tfrac{1!\,2!}{4!} = 1/24\), and
the constant `c` is carried through.

---

## 4. Worked examples

### 4.1 Wallis numbers and the Gamma form

```mathematica
In[5]:= Table[Integrate[Sin[x]^(2 k), {x, 0, Pi/2}, Method -> "TrigPower"], {k, 1, 5}]
Out[5]= {1/4 Pi, 3/16 Pi, 5/32 Pi, 35/256 Pi, 63/512 Pi}

In[6]:= Integrate[Sin[x]^(2 n), {x, 0, Pi/2}, Method -> "TrigPower", Assumptions -> n > 0] /. Beta[p_, q_] :> Gamma[p] Gamma[q]/Gamma[p + q]
Out[6]= (Sqrt[Pi] Gamma[1/2 + n])/(2 Gamma[1 + n])

In[7]:= Integrate[Sin[x]^(2 n + 1), {x, 0, Pi/2}, Method -> "TrigPower", Assumptions -> n > 0] /. Beta[p_, q_] :> Gamma[p] Gamma[q]/Gamma[p + q]
Out[7]= (Sqrt[Pi] Gamma[1 + n])/(2 Gamma[3/2 + n])
```

`In[6]` and `In[7]` are \(W_{2n}\) and \(W_{2n+1}\) for real \(n\). The
assumption \(n > 0\) proves the strip, so the value is bare.

### 4.2 Fractional and negative exponents

```mathematica
In[8]:= Integrate[Sin[x]^(1/3) Cos[x]^(-1/3), {x, 0, Pi/2}, Method -> "TrigPower"]
Out[8]= Pi/Sqrt[3]

In[9]:= Integrate[Cos[x]^(-1/2), {x, 0, Pi/2}, Method -> "TrigPower"]
Out[9]= Gamma[1/4]^2/(2 Sqrt[2] Sqrt[Pi])

In[10]:= Integrate[Sin[x]^2/Sqrt[Cos[x]], {x, 0, Pi/2}, Method -> "TrigPower"]
Out[10]= Gamma[1/4]^2/(3 Sqrt[2] Sqrt[Pi])
```

`In[8]` is \(\tfrac12 B(2/3, 1/3) = \tfrac12\Gamma(\tfrac23)\Gamma(\tfrac13) =
\pi/(2\sin\frac{\pi}{3})\), which is the reflection formula. `In[9]` has an
integrable endpoint singularity at \(\pi/2\) (\(n = -1/2 > -1\)).

A numerical check of `In[1]`:

```mathematica
In[11]:= N[Gamma[3/4]^2/Sqrt[Pi]]
Out[11]= 0.847213

In[12]:= NIntegrate[Sqrt[Sin[x]] Sqrt[Cos[x]], {x, 0, Pi/2}]
Out[12]= 0.847213
```

### 4.3 Half and full periods

```mathematica
In[13]:= Integrate[Sin[x]^a, {x, 0, Pi}, Method -> "TrigPower"]
Out[13]= ConditionalExpression[Beta[1/2 (1 + a), 1/2], 1/2 (1 + Re[a]) > 0]

In[14]:= Integrate[Sin[x]^a Cos[x]^2, {x, 0, Pi}, Method -> "TrigPower"]
Out[14]= ConditionalExpression[Beta[1/2 (1 + a), 3/2], 1/2 (1 + Re[a]) > 0]

In[15]:= Integrate[Sin[x]^4 Cos[x]^6, {x, 0, 2 Pi}, Method -> "TrigPower"]
Out[15]= 3/128 Pi

In[16]:= Integrate[Sin[x]^5 Cos[x]^6, {x, 0, 2 Pi}, Method -> "TrigPower"]
Out[16]= 0
```

On \([0,\pi]\) the factor 2 is absorbed: \(2 \cdot \tfrac12 B = B\).
`In[16]` vanishes by the \(x \mapsto 2\pi - x\) symmetry and needs no Beta
value.

### 4.4 The residual form

With assumptions that settle only one half of the strip, the other half is
carried. The method never drops an undischarged convergence condition:

```mathematica
In[17]:= Integrate[Sin[x]^a Cos[x]^b, {x, 0, Pi/2}, Method -> "TrigPower", Assumptions -> a > 0]
Out[17]= ConditionalExpression[1/2 Beta[1/2 (1 + a), 1/2 (1 + b)], 1/2 (1 + Re[b]) > 0]

In[18]:= Integrate[Sin[x]^a Cos[x]^b, {x, 0, Pi/2}, Method -> "TrigPower", Assumptions -> a < -1]
Out[18]= Integrate[Cos[x]^b Sin[x]^a, {x, 0, 1/2 Pi}, Method -> "TrigPower", Assumptions -> a < -1]
```

In `In[18]` the assumption refutes \(\operatorname{Re} a > -1\). The integral
diverges at \(x = 0\), so the method declines.

### 4.5 Declines

Each of these is out of scope, for the reason given:

```mathematica
In[19]:= Integrate[Sin[x]^2 Cos[x]^a, {x, 0, Pi}, Method -> "TrigPower"]
Out[19]= Integrate[Cos[x]^a Sin[x]^2, {x, 0, Pi}, Method -> "TrigPower"]

In[20]:= Integrate[Sin[x]^a Cos[x]^2, {x, 0, 2 Pi}, Method -> "TrigPower"]
Out[20]= Integrate[Cos[x]^2 Sin[x]^a, {x, 0, 2 Pi}, Method -> "TrigPower"]

In[21]:= Integrate[Tan[x]^(1/3), {x, 0, Pi/2}, Method -> "TrigPower"]
Out[21]= Integrate[Tan[x]^(1/3), {x, 0, 1/2 Pi}, Method -> "TrigPower"]

In[22]:= Integrate[Sin[2 x]^2, {x, 0, Pi/2}, Method -> "TrigPower"]
Out[22]= Integrate[Sin[2 x]^2, {x, 0, 1/2 Pi}, Method -> "TrigPower"]

In[23]:= Integrate[Sin[x]^2, {x, 0, Pi/4}, Method -> "TrigPower"]
Out[23]= Integrate[Sin[x]^2, {x, 0, 1/4 Pi}, Method -> "TrigPower"]
```

- `In[19]`: on \([0,\pi]\) a symbolic `Cos` exponent has no parity to read,
  and \(\cos^a x\) is not real for \(x > \pi/2\) anyway.
- `In[20]`: on \([0,2\pi]\) both exponents must be non-negative integers.
- `In[21]`: `Tan[x]` is not a `Sin`/`Cos` power.
- `In[22]`: the argument must be exactly `x`. The factor walk does not rescale
  `2 x`.
- `In[23]`: \(\pi/4\) is not a canonical interval.

---

## 5. Interaction with neighbouring methods

**Newton–Leibniz** also closes the integer-power cases, because then
\(p\), \(q\) or \(p+q\) is an integer and the antiderivative is elementary:

```mathematica
In[24]:= Integrate[Sin[x]^4 Cos[x]^2, {x, 0, Pi/2}, Method -> "NewtonLeibniz"]
Out[24]= 1/32 Pi
```

TrigPower runs *before* Newton–Leibniz under `Automatic`, so integer powers
over a canonical interval come straight from the Beta value. For fractional
powers Newton–Leibniz has no elementary antiderivative to evaluate. Pinned on
the integrand of `In[1]`, it spent over 12 s and returned no value.

**Residue** owns rational functions of \(\sin x, \cos x\) over a *full
period* (Family C in [residue.md](residue.md), with \(z = e^{ix}\)). It runs
earlier in the cascade, so on \([0,2\pi]\) with integer powers it usually
answers first. It cannot handle a quarter period or a symbolic exponent, and
those cases belong to TrigPower:

```mathematica
In[25]:= Integrate[Sin[x]^2 Cos[x]^2, {x, 0, 2 Pi}, Method -> "Residue"]
Out[25]= 1/4 Pi

In[26]:= Integrate[Sin[x]^2 Cos[x]^2, {x, 0, Pi/2}, Method -> "Residue"]
Out[26]= Integrate[Cos[x]^2 Sin[x]^2, {x, 0, 1/2 Pi}, Method -> "Residue"]
```

**Beta** and **Mellin** are its siblings. The Beta stage owns
\(x^{k-1}(1-x)^{l-1}\) on \([0,1]\), and Mellin owns \(x^{s-1} f(x)\) on
\([0,\infty)\). Each declines a trigonometric integrand:

```mathematica
In[27]:= Integrate[Sin[x]^a Cos[x]^b, {x, 0, Pi/2}, Method -> "Beta"]
Out[27]= Integrate[Cos[x]^b Sin[x]^a, {x, 0, 1/2 Pi}, Method -> "Beta"]

In[28]:= Integrate[Sin[x]^a Cos[x]^b, {x, 0, Pi/2}, Method -> "Mellin"]
Out[28]= Integrate[Cos[x]^b Sin[x]^a, {x, 0, 1/2 Pi}, Method -> "Mellin"]
```

The `"Beta"` method's \(t = \tan x\) reduction (`integrate_tanbeta_try`)
covers \([0, b]\) with \(0 < b \le \pi/4\), the range that TrigPower's
canonical-interval gate refuses.

Under `Automatic`, a `Tan` power that TrigPower cannot read is closed by a
later stage. This one comes back unsimplified but correct
(\(\pi/(2\cos\frac{\pi}{6}) = \pi/\sqrt3\)):

```mathematica
In[29]:= Integrate[Tan[x]^(1/3), {x, 0, Pi/2}]
Out[29]= Pi/(4 Sqrt[3]) + 1/4 Sqrt[3] Pi
```

---

## 6. Scope and how it fits the cascade

- **Pinning.** `Method -> "TrigPower"` runs only `integrate_trigpower_try`,
  with no fallback: if it declines, the integral is returned unevaluated. The
  same function is reachable as `` Integrate`TrigPower[f, {x, 0, c}] ``, which
  accepts only an `Assumptions` option.
- **Cascade position.** TrigPower is a *definite-integral* method, so it is
  not in the indefinite stage table (08b Trager … 18 ParallelMixedSpecial). In
  the definite dispatch of `src/calculus/integrate.c`, the `Automatic` order
  is: Piecewise, Residue, Symmetry, the `[0,1]` log/series/Feynman stages,
  the Beta family (Beta, Euler 2F1, Half-Beta, tan-Beta, inverse-trig Beta),
  then **TrigPower**, then log-sine, Poisson-log, King, Raabe, Mellin, …, and
  Newton–Leibniz last. Like every pre-FTC stage it is skipped for an integrand
  that contains an undefined function (`has_undef`).
- **Budgets.** It has none of its own and needs none: the recognizer is a
  single factor walk plus one `Simplify` per Beta argument, typically well
  under a millisecond. The definite path's `TimeConstraint` option arms the
  budget of the indefinite search that Newton–Leibniz runs. It does not govern
  TrigPower.
- **Declines.** Non-zero lower limit, a non-canonical upper limit, any factor
  other than a constant or a `Sin[x]`/`Cos[x]` power, a symbolic `Cos` exponent
  on \([0,\pi]\), a non-integer exponent on \([0,2\pi]\), and a refuted strip.

!!! note "Known limit: the vanishing branch is not gated"
    On \([0,\pi]\) with \(n\) odd, the method returns `0` without checking the
    \(\sin\) exponent's convergence condition \(\operatorname{Re} m > -1\).
    The symmetry argument is valid only when the integral converges, so for
    \(m \le -1\) (for example `Sin[x]^(-3/2) Cos[x]`, which diverges at both
    ends) the `0` is wrong, and a symbolic \(m\) should give a
    `ConditionalExpression`. Supply a convergent exponent, or check \(m > -1\)
    yourself.

!!! note "Pinning on an indefinite integral"
    TrigPower is definite-only. In the indefinite dispatch switch,
    `METHOD_TRIG_POWER` falls through to the case shared by the definite-only
    methods, and that case runs `try_roach_indefinite`. So
    `Integrate[f, x, Method -> "TrigPower"]` is in effect a request for the
    indefinite Meijer-G method, not an error.

---

Next: **[Sine-power integrals: the SinPowerMonomial method](sin-power-monomial.md)** · [All integration methods](index.md)
