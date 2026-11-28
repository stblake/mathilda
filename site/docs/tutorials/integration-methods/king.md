# King's rule: reflection about the midpoint

`Method -> "King"` (synonym `"Reflection"`) evaluates a definite integral over a
finite interval with the reflection \(x \mapsto a+b-x\), which maps \([a,b]\)
onto itself. Many contest-style integrals have no elementary antiderivative but
become trivial once \(f\) is added to its own reflection:

```mathematica
In[1]:= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}, Method -> "King"]
Out[1]= 1/4 Pi

In[2]:= Integrate[Log[1 + Tan[x]], {x, 0, Pi/4}, Method -> "King"]
Out[2]= 1/8 Pi Log[2]
```

For In[1], \(f(x)+f(\pi/2-x) = \frac{1}{1+\tan^s x}+\frac{1}{1+\cot^s x} = 1\)
for every real \(s\), so the integral is half the interval's length. The
antiderivative is non-elementary for irrational \(s\), and the Risch machinery
proves it (§5). For In[2], \(\log(1+\tan x)+\log\!\big(1+\tan(\tfrac\pi4-x)\big)
=\log 2\).

The method covers two cases of the technique: a **constant reflected sum**,
and a reflected sum that is merely **simpler** than \(f\), whose integral
the cascade then closes. It is a narrow, numeric-gated stage, and this page
states its exact recognition conditions.

---

## 1. The mathematical idea

**King's property.** For \(f\) integrable on a finite \([a,b]\),

\[
\int_a^b f(x)\,dx \;=\; \int_a^b f(a+b-x)\,dx
\;=\; \tfrac12\int_a^b \big(f(x)+f(a+b-x)\big)\,dx .
\]

The first equality is the substitution \(u=a+b-x\), which reverses the interval
and preserves length. The second is the average of the first two
expressions. This is the **averaging trick**: the integral of \(f\) equals the
integral of its symmetrisation \(h(x) = \tfrac12\big(f(x)+\tilde f(x)\big)\),
where \(\tilde f(x)=f(a+b-x)\).

**Corollary (constant sum).** If \(f(x)+f(a+b-x)\equiv c\) on \((a,b)\), then

\[
\int_a^b f \;=\; \frac{c\,(b-a)}{2}.
\]

The typical source is a "complementary" pair \(g\), \(\tilde g\) with
\(f = g/(g+\tilde g)\). Then \(f+\tilde f = 1\) identically, whatever \(g\) is.
This is why the method closes \(\sqrt{\sin x}/(\sqrt{\sin x}+\sqrt{\cos x})\),
\(x^5/(x^5+(1-x)^5)\) and \(\sqrt{\log(9-x)}/(\sqrt{\log(9-x)}+\sqrt{\log(x+3)})\)
with the same identity.

**Averaging (simpler sum).** King's property holds for every integrable
\(f\), with no condition on the sum. It pays whenever
\(f+\tilde f\) is simpler than \(f\), as when a non-elementary part of \(f\)
cancels against its reflection: \(\cos x/(1+e^x)\) on \([-\pi/2,\pi/2]\) has
\(f+\tilde f=\cos x\).

**Corollary (antisymmetric about the midpoint).** If \(f(a+b-x)=-f(x)\), the
integral is \(0\). This is the case \(c=0\), and it is the analogue for an
arbitrary centre of the odd rule in [Symmetry](symmetry.md).

**A related identity: the moment form.** If \(g(a+b-x)=g(x)\), then
\(\int_a^b x\,g(x)\,dx = \tfrac{a+b}{2}\int_a^b g(x)\,dx\). Here \(f+\tilde f =
(a+b)\,g\) is not constant, so the corollary above does not apply. Mathilda
implements this case for \(a=0\) in a separate stage (§4).

### References

1. 41st William Lowell Putnam Mathematical Competition (1980), problem A3:
   \(\int_0^{\pi/2} dx/(1+(\tan x)^{\sqrt2})\).
2. P. J. Nahin, *Inside Interesting Integrals*, Springer, 2015 — Ch. 2, on
   symmetry and substitution tricks for definite integrals.
3. "Tough integrals that can be easily beaten by using simple techniques",
   Mathematics Stack Exchange, question 1821075. This is the source of the
   repository's `tests/MseTrickIntegralsCorpus.m`, family A.

---

## 2. Recognition conditions, as the code checks them

The method is `integrate_king_try` in `src/calculus/integrate_king.c`. It runs
these checks in order and declines (`NULL`) at the first failure. Every check
below is in the code. Nothing else is required.

1. **Shape.** \(x\) is a symbol, \(f\) depends on \(x\), and neither bound
   depends on \(x\).
2. **Finite numeric bounds.** `N[a]` and `N[b]` must be machine reals, with
   \(|b-a|>10^{-12}\). So infinite and symbolic intervals are rejected.
3. **No interior pole** (`king_interior_pole`). Sample
   `Denominator[Together[f]]` at the 255 interior points \(a+(b-a)\,i/256\). A
   sample equal to zero, or a sign change between consecutive samples, is a
   pole, and the method declines. A constant reflected sum does not prove
   convergence. \(1/x\) on \([-1,1]\) has \(f+\tilde f=0\), and a symmetric
   quadrature also averages to about \(0\), so neither later check would
   catch it. A pole the denominator scan cannot see, inside an atomic head
   (`Tan[x]`) or inside an argument (`E^(1/x)`), is found by the shared pole
   detector (`integrate_nl_interior_poles`). When it places a pole in
   \((a,b)\), the integral must be proved convergent by the shared
   convergence certificate, or the method declines.
4. **Numeric integrand.** \(f\) must evaluate to a finite machine real at one
   of \(a+\tfrac12(b-a)\), \(a+\tfrac13(b-a)\), \(a+\tfrac23(b-a)\). This cheaply
   rejects any **parametric** integrand before any `Simplify` work.
5. **Reflected sum.** Form \(h = f + f(a+b-x)\) by `ReplaceAll`.
6. **Candidate constant.** \(c = \) `Simplify[h /. x -> (a+b)/2]`, under the
   `Assumptions` if any are given. It must be free of \(x\) and of
   `Infinity`/`ComplexInfinity`/`Indeterminate`/`Undefined`/`Integrate`, and
   must evaluate to a real number. Otherwise the method tries the averaging
   step (below).
7. **Numeric constancy screen.** Evaluate \(h\) at the six points
   \(a+(b-a)\,t\) for \(t\in\{\tfrac15,\tfrac13,\tfrac25,\tfrac35,\tfrac34,\tfrac45\}\).
   Any finite sample that differs from \(c\) by more than
   \(10^{-6}(1+|c|)\) means \(h\) is not constant, and the method tries the
   averaging step. Non-finite samples are skipped. At least three agreeing
   points, counting the midpoint, are required.
8. **Value.** \(V = \) `Simplify[c (b - a)/2]`, again checked to be free of
   \(x\) and of divergence symbols.
9. **NIntegrate backstop.** `NIntegrate[f, {x, a, b}]` must be a real that
   agrees with \(V\) to \(10^{-3}(1+|V|)\) (`king_crosscheck_ok`).

**Averaging step** (`king_average`), for a non-constant \(h\):
`Simplify[h]` must still depend on \(x\), and be *simpler* than \(f\)
(`kernels_shrink`): over the exponential field its transcendental kernels lie
in the span of \(f\)'s and are strictly fewer. A rearrangement of the same
kernels does not count, so the step never takes over an integral the cascade
closes directly. The value is \(\tfrac12\)`Integrate[h, {x, a, b}]` by the
ordinary definite cascade, at most one level deep, and it passes the same
`NIntegrate` backstop.

!!! note "Why constancy is screened numerically"
    The obvious test, `Simplify[h] === c`, fails on exactly the integrals the
    method exists for. `Simplify` cannot prove
    \(1/(1+\tan^{\sqrt2}x)+1/(1+\cot^{\sqrt2}x)=1\): irrational exponents and
    cofunction identities defeat the symbolic zero test. So \(c\) is read
    exactly at one point and confirmed numerically, and the final value is
    confirmed against quadrature. If \(h\) is not constant, \(c(b-a)/2\) fails
    step 9, so a constancy that the screen misdetects still ends in a decline.

---

## 3. Worked examples, easy to hard

Both method names, and the explicit entry point
`Integrate`King[f, {x, a, b}]`, reach the same code:

```mathematica
In[3]:= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}, Method -> "Reflection"]
Out[3]= 1/4 Pi

In[4]:= Integrate`King[Sqrt[Sin[x]]/(Sqrt[Sin[x]] + Sqrt[Cos[x]]), {x, 0, Pi/2}]
Out[4]= 1/4 Pi
```

Complementary pairs on intervals not starting at \(0\). For In[5], \(a+b=3\).
For In[6], \(f(x)+f(-x) = \frac1{1+2^x}+\frac{2^x}{2^x+1}=1\):

```mathematica
In[5]:= Integrate[Sqrt[x]/(Sqrt[x] + Sqrt[3 - x]), {x, 1, 2}, Method -> "King"]
Out[5]= 1/2

In[6]:= Integrate[1/(1 + 2^x), {x, -1, 1}, Method -> "King"]
Out[6]= 1
```

A full period. Here \(\sin(2\pi-x)=-\sin x\), and
\(\frac1{1+e^{s}}+\frac1{1+e^{-s}}=1\):

```mathematica
In[7]:= Integrate[1/(1 + E^Sin[x]), {x, 0, 2 Pi}, Method -> "King"]
Out[7]= Pi
```

Polynomial and logarithmic complementary pairs:

```mathematica
In[8]:= Integrate[x^5/(x^5 + (1 - x)^5), {x, 0, 1}, Method -> "King"]
Out[8]= 1/2

In[9]:= Integrate[Sqrt[Log[9 - x]]/(Sqrt[Log[9 - x]] + Sqrt[Log[x + 3]]), {x, 2, 4}, Method -> "King"]
Out[9]= 1
```

**Antisymmetry about the midpoint** (\(c=0\)). On \([1,3]\),
\(\log\frac{4-x}{x}\) changes sign under \(x\mapsto4-x\). On \([0,\pi/2]\),
\(\sin x-\cos x\) changes sign under \(x\mapsto\pi/2-x\) while
\(1+\sin x\cos x\) is unchanged:

```mathematica
In[10]:= Integrate[Log[(4 - x)/x]^3, {x, 1, 3}, Method -> "King"]
Out[10]= 0

In[11]:= Integrate[(Sin[x] - Cos[x])/(1 + Sin[x] Cos[x]), {x, 0, Pi/2}, Method -> "King"]
Out[11]= 0
```

**The constant is returned as read.** \(\arctan x+\arctan(1/x)=\pi/2\) for
\(x>0\), so the integral over \([1,3]\) is \(\pi\). Step 6 reads \(c\) at the
midpoint \(x=2\) as `ArcTan[2] + ArcTan[1/2]`. The evaluator leaves that sum
as it is, and the method's `Simplify` reduces it to \(\pi/2\), so the answer is
\(\pi\):

```mathematica
In[12]:= K1 = Integrate[ArcTan[x] + ArcTan[1/x], {x, 1, 3}, Method -> "King"]
Out[12]= Pi

In[13]:= FullSimplify[ArcTan[1/2] + ArcTan[2]]
Out[13]= 1/2 Pi
```

A numeric confirmation of In[1]:

```mathematica
In[14]:= Chop[NIntegrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}] - N[Pi/4]]
Out[14]= 0
```

### Declines

Each of the following fails a specific step of §2:

```mathematica
In[15]:= Integrate[1/(1 + Tan[x]^a), {x, 0, Pi/2}, Method -> "King"]
Out[15]= Integrate[1/(1 + Tan[x]^a), {x, 0, 1/2 Pi}, Method -> "King"]

In[16]:= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, a}, Method -> "King"]
Out[16]= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, a}, Method -> "King"]

In[17]:= Integrate[Log[x]/(1 + x^2), {x, 0, Infinity}, Method -> "King"]
Out[17]= Integrate[Log[x]/(1 + x^2), {x, 0, Infinity}, Method -> "King"]

In[18]:= Integrate[1/x, {x, -1, 1}, Method -> "King"]
Out[18]= Integrate[1/x, {x, -1, 1}, Method -> "King"]

In[19]:= Integrate[Sin[x]^2, {x, 0, Pi}, Method -> "King"]
Out[19]= Integrate[Sin[x]^2, {x, 0, Pi}, Method -> "King"]
```

- In[15] fails step 4: the integrand is parametric, even though the identity
  holds for every real \(a\).
- In[16] fails step 2: symbolic endpoint.
- In[17] fails step 2: infinite interval. The value \(0\) comes from the
  reflection \(x\mapsto1/x\), which this method does not try.
- In[18] fails step 3: interior pole.
- In[19] fails step 7: \(h=2\sin^2x\) is not constant. Nor is it simpler
  than \(f\), since it has the same kernel, so the averaging step declines too.

**Averaging to a simpler reflected sum.** For \(\cos x/(1+e^x)\) on
\([-\pi/2,\pi/2]\), \(f+\tilde f = \cos x\), so the integral is
\(\tfrac12\int\cos x = 1\). The sum \(h\) is not constant, but it is
*simpler* than \(f\): its transcendental kernels are a proper subset of
\(f\)'s (the reflection cancelled \(e^x\)). King then integrates
\(\tfrac12 h\) instead, and cross-checks the value against `NIntegrate` as in
the constant case:

```mathematica
In[20]:= Integrate[Cos[x]/(1 + E^x), {x, -Pi/2, Pi/2}, Method -> "King"]
Out[20]= 1

In[21]:= Integrate[Cos[x]/(1 + E^x), {x, -Pi/2, Pi/2}]
Out[21]= 1
```

The averaging identity of §1 is exact, so only the "is \(h\) simpler?"
decision is a choice, and the backstop guards the value.

---

## 4. The moment form: `integrate_kingreflect_try`

The \(x\,g(x)\) identity lives in `src/calculus/integrate_beta.c`
(`integrate_kingreflect_try`). It runs under `Automatic`, under
`Method -> "King"`, and from `Integrate`King`. The recognition conditions:

- \(a\) is the integer \(0\);
- \(b\) is finite (no infinity symbol);
- \(f\) is a `Times` with a bare \(x\) factor;
- \(g = \) `Cancel[f/x]` depends on \(x\);
- `Simplify[g(b - x) - g(x)]` is \(0\).

The value is \(\tfrac b2\)`Integrate[g, {x, 0, b}]`, which must close.

```mathematica
In[22]:= Integrate[x Sin[x]/(1 + Cos[x]^2), {x, 0, Pi}]
Out[22]= 1/4 Pi^2

In[23]:= Integrate[x Sin[x]/(1 + Cos[x]^2), {x, 0, Pi}, Method -> "King"]
Out[23]= 1/4 Pi^2

In[24]:= Integrate[x/(1 + Sin[x]), {x, 0, Pi}]
Out[24]= Pi
```

Here the invariance test is a symbolic `Simplify` proof, and there is no
numeric screen, because the reduced integral is computed exactly. The finite-\(b\)
gate exists because the reflection \(x\to\infty-x\) once raised a spurious
`Infinity::indet`, which made `Check[]` reject a half-line integral that a
later stage then closed.

---

## 5. Interaction with neighbouring methods

**Newton–Leibniz.** For an irrational exponent the antiderivative is not
elementary. The indefinite cascade proves this, and Newton–Leibniz declines
with the certificate `Integrate::nonelem: The integrand 1/(1 + Tan[x]^Sqrt[2])
has no antiderivative elementary in x.` King runs **before** Newton–Leibniz
under `Automatic`, so the user gets \(\pi/4\) without that message. For an
integer exponent an antiderivative exists, and Newton–Leibniz agrees:

```mathematica
In[25]:= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}, Method -> "NewtonLeibniz"]
Out[25]= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, 1/2 Pi}, Method -> "NewtonLeibniz"]

In[26]:= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}]
Out[26]= 1/4 Pi

In[27]:= Integrate[1/(1 + Tan[x]^3), {x, 0, Pi/2}, Method -> "NewtonLeibniz"]
Out[27]= 1/4 Pi
```

**Trig-power, log-trig, Poisson-log.** These run before King and own their
canonical-interval families. \(\log\sin x\) on \([0,\pi/2]\) has a non-constant
reflected sum (\(\log\sin x+\log\cos x\)), so King declines on it. The log-trig table stage has the value:

```mathematica
In[28]:= Integrate[Log[Sin[x]], {x, 0, Pi/2}]
Out[28]= -1/2 Pi Log[2]
```

**Symmetry.** On an interval symmetric about \(0\), Symmetry runs first and
takes odd and even integrands. King's \(c=0\) case is the generalisation to any
centre, and its constant case covers integrands with no parity at all, such as
In[6].

**Undefined functions.** Under `Automatic` an integrand with an undefined `f[x]`
skips King (`!has_undef` guards the call in `integrate_definite`). A pinned
method still runs, and declines, because such an integrand is not numeric
(step 4).

---

## 6. Scope and how it fits the cascade

**Pinning.** Use `Method -> "King"`, `Method -> "Reflection"` (both map to
`METHOD_KING` in `method_from_string`), or `Integrate`King[f, {x, a, b}]`,
which accepts `Assumptions`. The pin is strict: Newton–Leibniz and the other
definite stages are skipped for \(f\) itself. Only the averaging step's half
integral of the simpler \(h\) goes through the full definite cascade. On the indefinite form,
`Integrate[f, x, Method -> "King"]` is left unevaluated, because the method is
definite-only.

**Cascade position.** This is a definite-path stage (`integrate_definite`).
Under `Automatic` it runs after residue, symmetry, the \([0,1]\)
Beta/series/Feynman block, trig-power, log-trig, Poisson-log and the moment
form (§4). It runs before Raabe, Kummer, Ramanujan/Mellin, the
integral-representation and Meijer stages, Roach-early, and Newton–Leibniz. It
has no `NN` label in the indefinite profile table (`08b Trager`, `08c
Bronstein`, `16 ParallelMixedTower`, `17 GeneralisedGoursat`, `17b
Trager/Bronstein resumed`, `18 ParallelMixedSpecial`), because it never
searches for an antiderivative.

**Budgets and gates.** It has no time budget. The cost is two `Simplify` calls,
a few hundred machine evaluations (255 pole samples, up to 3 domain samples, 6
constancy samples), and one `NIntegrate`. The
examples on this page take milliseconds. The numeric gates are fixed
constants: \(10^{-12}\) interval width, \(10^{-6}\) constancy, \(10^{-3}\) backstop.

**What it declines.**

- infinite or symbolic bounds;
- an interior pole of `Denominator[Together[f]]`;
- a parametric integrand;
- a non-constant reflected sum that is not simpler than \(f\), or whose
  half integral does not close;
- a backstop mismatch;
- `NIntegrate` failure.

**Known limits.**

- The averaging step needs the reflected sum to lose a kernel. A sum that only
  rearranges the kernels of \(f\) (In[19]) declines. The moment form handles
  only \([0,b]\).
- It is numeric-only. A family identity such as \(1/(1+\tan^a x)\) for symbolic
  \(a\) is out of scope, though the identity itself is exact.
- The pole scan only sees zeros of `Denominator[Together[f]]` that change sign
  or hit a sample exactly. An even-order pole lying strictly between two
  samples would be missed by that scan. The \(10^{-3}\) quadrature backstop is
  then the remaining guard.
- The constant is returned as `Simplify` leaves it (In[12] reduces to
  \(\pi\)); a constant `Simplify` cannot reduce stays unreduced.

---

Next: **[Euler Beta integrals](beta.md)** · [All integration methods](index.md)
