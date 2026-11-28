# Integral representations

`Method -> "IntegralRepresentation"` evaluates a half-line integral that **is** the
classical integral representation of a special function. It does not compute the
integral: it recognises the integrand as the right-hand side of a standard identity,
proves that identity's convergence condition from `Assumptions`, and returns the
left-hand side:

```mathematica
In[1]:= Integrate[Exp[-A Cosh[x]] Cosh[n x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> A > 0]
Out[1]= BesselK[n, A]

In[2]:= Integrate[Cos[x^3/3 + x], {x, 0, Infinity}, Method -> "IntegralRepresentation"]
Out[2]= Pi AiryAi[1]
```

These integrands have no elementary antiderivative, so Newton–Leibniz cannot reach
them. Their values are special functions *by definition*: `Out[1]` is the Schläfli
representation of \(K_n\), and `Out[2]` is Airy's integral. A general method (Mellin
transforms, Meijer G convolution) can rederive some of them at much greater cost. A
recogniser gives the value in microseconds, and the value is correct by
construction once the shape matches and the gate is proved.

!!! note "What the method is not"
    The name suggests the other use of an integral representation: *replace* a
    special function in the integrand by its integral, swap the order of
    integration, and integrate the inner integral. The code does not do that. It
    recognises six fixed families on \([0, \infty)\), listed in §2. There is no
    order swap, no substitution search and no numeric cross-check. Anything outside
    the six shapes is a decline.

---

## 1. The mathematical idea

Each family is an identity that holds on a stated domain of the parameters. The
recogniser's whole job is (a) to match the shape exactly and (b) to *prove* the
domain condition. These are the six identities, with the conditions the code checks:

\[
\begin{aligned}
&\text{Laplace–Bessel:} && \int_0^\infty e^{-px} J_\nu(qx)\,dx = \frac{\big(\sqrt{p^2+q^2}-p\big)^{\nu}}{q^{\nu}\sqrt{p^2+q^2}}, && p > 0,\ (q > 0 \text{ if } \nu \ne 0);\\
&\text{Weber–Schafheitlin:} && \int_0^\infty J_0(ax)\cos bx\,dx = \begin{cases} (a^2-b^2)^{-1/2} & a > b > 0\\ 0 & b > a > 0\end{cases}
&& \int_0^\infty J_0(ax)\sin bx\,dx = \begin{cases} 0 & a > b > 0\\ (b^2-a^2)^{-1/2} & b > a > 0;\end{cases}\\
&\text{Schläfli:} && \int_0^\infty e^{-A\cosh x}\cosh nx\,dx = K_n(A), && A > 0;\\
&\text{Bessel-K (exponential):} && \int_0^\infty x^{\nu-1} e^{-Ax - B/x}\,dx = 2\Big(\frac{B}{A}\Big)^{\nu/2} K_\nu\big(2\sqrt{AB}\big), && A, B > 0;\\
&\text{Airy:} && \int_0^\infty \cos(px^3 + qx)\,dx = \pi(3p)^{-1/3}\operatorname{Ai}\!\big(q(3p)^{-1/3}\big), && p > 0,\ q \in \mathbb{R};\\
&\text{Lerch:} && \int_0^\infty \frac{x^{s-1}e^{-Ax}}{d_0 + d_1 e^{-cx}}\,dx = \frac{\Gamma(s)}{d_0\,c^{s}}\,\Phi\!\Big(z, s, \frac{A}{c}\Big),\ z = -\frac{d_1}{d_0}, && A, c > 0,\ \begin{cases} z < 1,\ s > 0 \\ z = 1,\ s > 1.\end{cases}
\end{aligned}
\]

When \(z = 1\), \(\Phi(1, s, a) = \zeta(s, a)\) is the Hurwitz zeta function.

The Airy case is \(\operatorname{Ai}(x) = \pi^{-1}\int_0^\infty \cos(t^3/3 + xt)\,dt\)
after \(t = (3p)^{1/3}u\). The Lerch case is the geometric series
\(1/(1 - z e^{-cx}) = \sum_k z^k e^{-kcx}\) integrated term by term against
\(x^{s-1}e^{-Ax}\), which is valid for \(|z| < 1\). It continues to real
\(z \le 1\), where the denominator has no zero on \((0,\infty)\). The Weber–Schafheitlin
pair is discontinuous at \(a = b\), where the integral diverges, so the code proves one
strict ordering or declines. There is no Liouville-type theory here. The method makes
no claim about integrability. It evaluates a definition.

### References

1. G. N. Watson, *A Treatise on the Theory of Bessel Functions*, 2nd ed., Cambridge,
   1944: §6.22 (Schläfli's integral for \(K_\nu\)), §13.2 (Lipschitz–Hankel, the
   Laplace transform of \(J_\nu\)), §13.42 (Weber–Schafheitlin).
2. I. S. Gradshteyn, I. M. Ryzhik, *Table of Integrals, Series, and Products*, 7th
   ed., 2007: 3.471.9 (the \(e^{-Ax-B/x}\) integral), 6.611.1, 6.671.
3. G. B. Airy, *On the intensity of light in the neighbourhood of a caustic*, Trans.
   Camb. Phil. Soc. **6** (1838), 379–402; NIST DLMF §9.5.
4. NIST DLMF §25.11 (Hurwitz zeta) and §25.14 (Lerch's transcendent), the integral
   representations 25.11.25 and 25.14.5.

---

## 2. The recogniser, as the code runs it

Everything is in `src/calculus/integrate_intrep.c`. The entry point is
`integrate_intrep_try(f, x, a, b, assumptions)`. It is reached through
`Method -> "IntegralRepresentation"`, through the Automatic definite cascade, and
through the builtin `` Integrate`IntegralRepresentation[f, {x, 0, Infinity}] `` (which
also accepts `Assumptions -> ...`).

**Gates.** The interval must be exactly \([0, \infty)\): `a` the integer 0 and `b`
`Infinity` (or `DirectedInfinity[1]`). \(f\) must depend on \(x\). Then the six
recognisers run in a fixed order, and the first non-`NULL` result wins:
`rec_laplace_bessel`, `rec_bessel_cossin`, `rec_besselk_cosh`, `rec_besselk_exp`,
`rec_airy`, `rec_lerch_hurwitz`.

**Matching.** Each recogniser splits \(f\) into its top-level `Times` factors
(`collect_factors`, at most 16). It multiplies the \(x\)-free factors into a constant
\(C\), and requires each \(x\)-dependent factor to be one expected head, taken at most
once. Any other \(x\)-factor is an immediate decline. Linear and polynomial arguments
are read with `Coefficient`, and the reconstruction is checked by
`Simplify[...] === 0`. So \(e^{-px}\) must have no constant term, \(J_\nu(qx)\) must
have \(qx\) exactly, and \(px^3 + qx\) must have no \(x^2\) or constant term.

**Proving the gate.** `prove(pred, as)` evaluates `Simplify[pred, Assumptions]` and
reads `True` as +1, `False` as −1, and anything else as 0. A gate passes only on +1,
so an undecided condition is a decline, never an assumption. Two details:

- A literal number passes `prove_real` directly.
- In the Lerch family, \(A/c > 0\) is proved as \(A > 0\) and \(c > 0\) separately,
  because `Simplify` does not discharge a scaled inequality such as \(a/2 > 0\)
  from \(a > 0\).

**Output.** The closed form is built symbolically, times \(C\), and passed through
`Simplify` under the assumptions. The \(e^{-Ax-B/x}\) family then applies `TrigToExp`
as the very last step, so that a half-integer \(\nu\) lands on the elementary
\(\sqrt{\pi/A}\,e^{-2\sqrt{AB}}\) instead of a `Cosh`/`Sinh` form.

---

## 3. The six families

### Laplace–Bessel

\(J_\nu(qx)\) against \(e^{-px}\). The case \(\nu = 0\) needs only \(p > 0\). Any
other \(\nu\) also needs \(q > 0\), for the \(q^{-\nu}\) factor:

```mathematica
In[3]:= Integrate`IntegralRepresentation[Exp[-x] BesselJ[0, x], {x, 0, Infinity}]
Out[3]= 1/Sqrt[2]

In[4]:= Integrate`IntegralRepresentation[Exp[-p x] BesselJ[0, q x], {x, 0, Infinity}]
Out[4]= Integrate`IntegralRepresentation[BesselJ[0, q x]/E^(p x), {x, 0, Infinity}]

In[5]:= Integrate`IntegralRepresentation[Exp[-p x] BesselJ[0, q x], {x, 0, Infinity}, Assumptions -> p > 0]
Out[5]= ConditionalExpression[1/Sqrt[p^2 + q^2], p > Im[q] && p + Im[q] > 0]

In[6]:= Integrate[Exp[-p x] BesselJ[nu, q x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> p > 0 && q > 0]
Out[6]= ConditionalExpression[(-p + Sqrt[p^2 + q^2])^nu/(q^nu Sqrt[p^2 + q^2]), Re[nu] > -1]

In[7]:= Integrate[Exp[-2 x] BesselJ[0, 3 x], {x, 0, Infinity}, Method -> "IntegralRepresentation"]
Out[7]= 1/Sqrt[13]

In[8]:= Integrate[Exp[-x] BesselJ[2, x], {x, 0, Infinity}, Method -> "IntegralRepresentation"]
Out[8]= -2 + 3/Sqrt[2]
```

`In[4]` declines: without assumptions \(p > 0\) is undecided. Convergence is
proved by the shared convergence certificate, and what it cannot discharge from
the assumptions is returned as a `ConditionalExpression`. In `In[5]` \(q\) may
be complex, and the growth of \(J_0(qx)\sim e^{|\operatorname{Im}q|\,x}\) gives
\(p > |\operatorname{Im} q|\). In `In[6]` the condition at \(x=0\),
\(J_\nu(qx)\sim x^\nu\), gives \(\operatorname{Re}\nu > -1\). `Out[8]` is
\((\sqrt2 - 1)^2/\sqrt2\).

### Weber–Schafheitlin

Order 0 only, with `Cos` or `Sin`. The code asks `Simplify` to prove
\(a > b > 0\) and then \(b > a > 0\), and returns the branch that is proved:

```mathematica
In[9]:= Integrate[BesselJ[0, a x] Cos[b x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> a > b > 0]
Out[9]= 1/Sqrt[a^2 - b^2]

In[10]:= Integrate[BesselJ[0, a x] Cos[b x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> b > a > 0]
Out[10]= 0

In[11]:= Integrate[BesselJ[0, a x] Sin[b x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> b > a > 0]
Out[11]= 1/Sqrt[-a^2 + b^2]

In[12]:= Integrate[BesselJ[0, a x] Cos[b x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> a > 0 && b > 0]
Out[12]= Integrate[BesselJ[0, a x] Cos[b x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> a > 0 && b > 0]
```

`In[12]` is the important decline. Both signs are possible, the two branches differ,
and \(a = b\) diverges. A verdict of `False` on one ordering is never taken as proof of
the other.

### Schläfli's integral for \(K_n\)

The exponent must be \(-A\cosh x\) with \(A\) free of \(x\), and \(A > 0\) must be
proved. The `Cosh[n x]` factor may be absent (\(n = 0\)):

```mathematica
In[13]:= Integrate[Exp[-3 Cosh[x]], {x, 0, Infinity}, Method -> "IntegralRepresentation"]
Out[13]= BesselK[0, 3]
```

### \(x^{\nu-1}e^{-Ax-B/x}\)

The exponent times \(x\) must be exactly \(-Ax^2 - B\). The power of \(x\) may be
absent (\(\nu = 1\)):

```mathematica
In[14]:= Integrate[x^(nu - 1) Exp[-A x - B/x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> A > 0 && B > 0]
Out[14]= (2 B^(1/2 nu) BesselK[nu, 2 Sqrt[A B]])/A^(1/2 nu)

In[15]:= Integrate[Exp[-A x - B/x]/Sqrt[x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> A > 0 && B > 0]
Out[15]= Sqrt[Pi]/(Sqrt[A] E^(2 Sqrt[A B]))

In[16]:= Integrate[x^(1/2) Exp[-2 x - 1/x], {x, 0, Infinity}, Method -> "IntegralRepresentation"]
Out[16]= Sqrt[Pi]/(2 E^(2 Sqrt[2])) + Sqrt[Pi]/(4 Sqrt[2] E^(2 Sqrt[2]))
```

Half-integer orders are elementary: \(K_{1/2}\) in `Out[15]`, and
\(K_{3/2}(z) = \sqrt{\pi/(2z)}\,e^{-z}(1 + 1/z)\) in `Out[16]`.

### Airy

A single `Cos` factor whose argument is \(px^3 + qx\), with \(p > 0\) and \(q\) real.
There is no `Sin` family (that would be Scorer's \(\operatorname{Gi}\)):

```mathematica
In[17]:= Integrate[Cos[p x^3 + q x], {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> p > 0 && Element[q, Reals]]
Out[17]= (Pi AiryAi[q/(3^(1/3) p^(1/3))])/(3^(1/3) p^(1/3))

In[18]:= Integrate[Cos[x^3 - 2 x], {x, 0, Infinity}, Method -> "IntegralRepresentation"]
Out[18]= (Pi AiryAi[-2/3^(1/3)])/3^(1/3)
```

### Lerch and Hurwitz

The factors must be a power \(x^{s-1}\) (a bare \(x\) counts), one exponential
\(e^{-Ax}\), and one reciprocal \(1/(d_0 + d_1 e^{-cx})\) whose denominator has exactly
one \(x\)-term. A constant in the exponent folds into \(C\). The Hurwitz branch is
taken only when \(z = -d_1/d_0\) evaluates to the integer 1. In every other case the
code requires a proof of \(1 - z > 0\) and \(s > 0\):

```mathematica
In[19]:= Integrate[x^(s - 1) Exp[-a x]/(1 - Exp[-x]), {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> a > 0 && s > 1]
Out[19]= Gamma[s] HurwitzZeta[s, a]

In[20]:= Integrate[x^(s - 1) Exp[-x]/(1 - Exp[-x]), {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> s > 1]
Out[20]= Gamma[s] Zeta[s]

In[21]:= Integrate[x^(s - 1) Exp[-a x]/(1 + Exp[-x]), {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> a > 0 && s > 0]
Out[21]= (Gamma[s] (Zeta[s, 1/2 a] - Zeta[s, 1/2 (1 + a)]))/2^s

In[22]:= L1 = Integrate[x^(s - 1) Exp[-a x]/(2 - Exp[-3 x]), {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> a > 0 && s > 0]
Out[22]= (Gamma[s] LerchPhi[1/2, s, 1/3 a])/(2 3^s)

In[23]:= N[L1 /. {s -> 3/2, a -> 7/5}] - NIntegrate[x^(1/2) Exp[-7/5 x]/(2 - Exp[-3 x]), {x, 0, Infinity}] // Chop
Out[23]= 0
```

`Out[21]` is \(\Phi(-1, s, a)\), which `LerchPhi` evaluates as the alternating Hurwitz
difference. `In[23]` checks `Out[22]` against quadrature at a sample point.

---

## 4. Declines, graded

The method has no "not elementary" certificate, and no partial or residual output.
It answers, or it leaves the integral unevaluated without a message. The useful cases
to know are the near misses:

```mathematica
In[24]:= Integrate[x^(s - 1) Exp[-a x]/(1 - Exp[-x]), {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> a > 0 && s > 0]
Out[24]= Integrate[x^(-1 + s)/(E^(a x) (1 - E^(-x))), {x, 0, Infinity}, Method -> "IntegralRepresentation", Assumptions -> a > 0 && s > 0]

In[25]:= Integrate[Exp[-p x] BesselJ[0, q x], {x, 0, 5}, Method -> "IntegralRepresentation", Assumptions -> p > 0]
Out[25]= Integrate[BesselJ[0, q x]/E^(p x), {x, 0, 5}, Method -> "IntegralRepresentation", Assumptions -> p > 0]

In[26]:= Integrate[Exp[-x] BesselJ[1, x + 1], {x, 0, Infinity}, Method -> "IntegralRepresentation"]
Out[26]= Integrate[BesselJ[1, 1 + x]/E^x, {x, 0, Infinity}, Method -> "IntegralRepresentation"]

In[27]:= Integrate[Exp[-x] BesselJ[1, x] x, {x, 0, Infinity}, Method -> "IntegralRepresentation"]
Out[27]= Integrate[(x BesselJ[1, x])/E^x, {x, 0, Infinity}, Method -> "IntegralRepresentation"]
```

- `In[24]`: with \(z = 1\) the integral diverges at \(x = 0\) unless \(s > 1\), and
  \(s > 0\) does not prove that.
- `In[25]`: the interval is not \([0, \infty)\).
- `In[26]`: the Bessel argument has a constant term.
- `In[27]`: an extra power of \(x\) is an unrecognised factor in the Laplace–Bessel
  shape. (The integral is \(\tfrac{d}{dp}\) of that shape, which is what
  [DiffUnderInt](diffunderint.md) does.)

---

## 5. Interaction with neighbouring methods

Under `Method -> Automatic`, `integrate_intrep_try` runs inside the definite cascade
of `src/calculus/integrate.c`. That is after the Ramanujan/Mellin stage and the Mellin
principal-value stage, and before `MeijerConvolution`, the early Roach slot,
Newton–Leibniz and DiffUnderInt. The general Mellin stage gets first crack. On the
Laplace–Bessel shape with a symbolic order, it answers first, in a different form,
and *with* the convergence condition:

```mathematica
In[28]:= Integrate[Exp[-p x] BesselJ[nu, q x], {x, 0, Infinity}, Assumptions -> p > 0 && q > 0]
Out[28]= ConditionalExpression[(p^(-1 - nu) q^nu Hypergeometric2F1[1/2 (1 + nu), 1/2 (2 + nu), 1 + nu, -q^2/p^2])/2^nu, nu > -1]
```

On the other families the Automatic answer is the recogniser's:

```mathematica
In[29]:= Integrate[x^(s - 1) Exp[-a x]/(2 - Exp[-3 x]), {x, 0, Infinity}, Assumptions -> a > 0 && s > 0]
Out[29]= (Gamma[s] LerchPhi[1/2, s, 1/3 a])/(2 3^s)

In[30]:= Integrate[Exp[-A Cosh[x]] Cosh[n x], {x, 0, Infinity}, Assumptions -> A > 0]
Out[30]= BesselK[n, A]

In[31]:= Integrate[Cos[x^3/3 + x], {x, 0, Infinity}]
Out[31]= Pi AiryAi[1]
```

Neighbours:

- [Mellin transforms](mellin.md) (`"RamanujanMasterTheorem"` / `"Mellin"`) owns the
  unshifted Bose and Fermi integrals \(x^{s-1}/(e^x \mp 1)\) (\(\Gamma(s)\zeta(s)\),
  polylogarithms). The Lerch recogniser is their \(e^{-Ax}\)-shifted companion.
- [Roach's Meijer G method](roach.md) covers the Bessel families as products of two
  G functions, through a far heavier pipeline (Mellin convolution, the PBM
  conditions, `FunctionExpand`, a numeric check). It runs later in the cascade.
- The Euler finite-interval generalisation
  \(\int_0^1 x^{a-1}(1-x)^{b-1}(\alpha+\beta x)^e\,dx\) is handled by the `"Beta"`
  mechanism, not here.

---

## 6. Scope and how it fits the cascade

**Pinning.** `Method -> "IntegralRepresentation"` on a definite integral, or the
builtin `` Integrate`IntegralRepresentation[f, {x, 0, Infinity}, Assumptions -> ...] ``,
which returns unevaluated on anything it does not recognise. There are no synonyms.
Apart from a few method-independent pre-passes of the definite path (the Dirac-delta
stage, the complete-elliptic trigonometric recogniser), the pinned method runs this
recogniser alone. Newton–Leibniz is explicitly excluded for it.

**Stage.** This is a definite-only mechanism, so it has no indefinite cascade label.
In the definite cascade it is the slot just before `MeijerConvolution`. Under
`Automatic` it is skipped when the integrand contains an undefined function
(`has_undef`); a pinned method still runs.

!!! note "On an indefinite integral"
    `Integrate[f, x, Method -> "IntegralRepresentation"]` is not left unevaluated.
    In the indefinite method switch, `case METHOD_INTEGRAL_REP` falls through to
    `case METHOD_ROACH`, so the call runs Roach's eq. 26 antiderivative stage (see
    the [Roach page](roach.md#10-scope-and-how-it-fits-the-cascade)).

**Budgets.** None. Every step is a structural match plus a handful of `Simplify`
calls. Each example above takes under 20 ms.

**What it declines.** Any interval other than \([0, \infty)\); any unrecognised
\(x\)-dependent factor; a constant term in a Bessel or exponential argument (other
than the Lerch exponent); a gate that `Simplify` does not prove from the assumptions;
the Weber–Schafheitlin pair at an undecided or equal \(a, b\); Bessel orders other than
0 in the Weber–Schafheitlin shape.

**Known limits.**

- The Laplace–Bessel identity needs \(\operatorname{Re}\nu > -1\) at \(x = 0\).
  With a symbolic \(\nu\) the condition is returned (`In[6]`). With an explicit
  \(\nu < -1\) that is not an integer the integral diverges, and the method
  emits `Integrate::idiv` and declines
  (`Integrate[Exp[-x] BesselJ[-7/5, x], {x, 0, Infinity}]`).
- The Lerch branch decides \(z = 1\) syntactically. A symbolic \(z\) equal to 1 goes
  to the \(z < 1\) gate and declines.
- Six fixed shapes. There is no general "replace and swap" engine. Integrands that
  need one belong to [DiffUnderInt](diffunderint.md), [Roach](roach.md) or the
  Mellin stage.

---

Next: **[Definite integrals by the Meijer-G convolution theorem](meijer-convolution.md)** · [All integration methods](index.md)
