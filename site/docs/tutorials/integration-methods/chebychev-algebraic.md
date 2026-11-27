# Chebyshev's binomial differentials

`Method -> "ChebychevAlgebraic"` integrates the **binomial differential**
\(x^p (a x^r + b)^q\), with \(p, q, r\) rational and \(a, b\) free of \(x\). A
theorem of Chebyshev says exactly when such an integral is elementary, and in every
elementary case it supplies a substitution that turns the integrand into a rational
function. The method applies that substitution, integrates the rational function,
and substitutes back.

```mathematica
In[1]:= F1 = Integrate[x^(-5/6) Sqrt[x^(1/3) - 1], x, Method -> "ChebychevAlgebraic"]
Out[1]= 3 Sqrt[-1 + x^(1/3)] x^(1/6) - 3 ArcTanh[Sqrt[-1 + x^(1/3)]/x^(1/6)]

In[2]:= Integrate[Sqrt[x] (1 + x)^(1/3), x]
Out[2]= 2/3 x^(3/2) Hypergeometric2F1[-1/3, 3/2, 5/2, -x]
```

The first integrand has three nested radicals, \(x^{1/6}\), \(x^{1/3}\) and
\(\sqrt{x^{1/3}-1}\), and no one of the linear or quadratic radical substitutions
removes them all. The second looks simpler, but Chebyshev's theorem proves it has
**no** elementary antiderivative. The pinned method then declines. In the Automatic
cascade the same test sends the integrand straight to a branch-safe Gauss
hypergeometric closed form and skips the search stages, which could only grind on
it. The binomials are the oldest class of algebraic integrands with a complete
decision procedure. Chebyshev's 1853 theorem settled them about a century before
Risch's algorithm and over a century before Trager's.

---

## 1. The mathematical idea

### The incomplete beta integral

Put \(z = -a x^r / b\) and \(\mu = (p+1)/r\). Then

\[
\int x^p (a x^r + b)^q \, dx
\;=\; \frac{b^{q}}{r} \Bigl(-\frac{b}{a}\Bigr)^{\mu} \int z^{\mu - 1} (1 - z)^{q}\, dz ,
\]

an incomplete beta function \(B_z(\mu, q+1)\). So every binomial differential is
one function of two parameters, \(\mu\) and \(q\). In hypergeometric form,
\(B_z(\mu, q+1) = \mu^{-1} z^{\mu}\, {}_2F_1(-q, \mu; \mu + 1; z)\).

### Chebyshev's theorem

**Theorem (Chebyshev, 1853).** For rational \(p, q, r\) with \(r \ne 0\) and
\(a, b \ne 0\), the integral \(\int x^p (a x^r + b)^q\,dx\) is elementary **if and
only if** at least one of

\[
q, \qquad \frac{p+1}{r}, \qquad q + \frac{p+1}{r}
\]

is an integer.

The "if" direction is constructive. Each integer case has a substitution that makes
the integrand rational (§3–§4). The "only if" direction is the deep half. It follows
from Liouville's theorem: an elementary antiderivative of an algebraic function \(f\)
must have the form \(v_0 + \sum c_k \log v_k\), with \(v_k\) in the function field
of \(f\). For the curve \(w^s = z^{m}(1-z)^{n}\) this restricted shape can be ruled
out unless the beta integral above reduces to a rational one. Chebyshev's own proof
built on Liouville's work on algebraic integrals. Marchisotto and Zakeri
(reference 3) give a modern proof from Liouville's theorem.

### The three substitutions

Write \(q = q_n / s\) in lowest terms, so \(s\) is the denominator of \(q\).

| Type | Condition | Substitution | New integrand |
|------|-----------|--------------|---------------|
| I    | \(q \in \mathbb{Z}\) | \(x = u^N\), \(N = \operatorname{lcm}(\operatorname{den} p, \operatorname{den} r)\) | \(N u^{N-1+Np}(a u^{Nr} + b)^q\) |
| II   | \(k = \frac{p+1}{r} \in \mathbb{Z}\) | \(u^s = a x^r + b\) | \(\frac{s}{a r}\, u^{s q + s - 1} \bigl(\frac{u^s - b}{a}\bigr)^{k-1}\) |
| III  | \(m = q + \frac{p+1}{r} \in \mathbb{Z}\) | \(t^s = (a x^r + b)/x^r\) | \(-\frac{s}{r}\, b^{m}\, t^{s q + s - 1} (t^s - a)^{-(m+1)}\) |

These are the closed forms `ch_core` builds in `src/calculus/integrate_chebychev.c`.
In each case the new exponents are integers by the case condition, so the result is
a rational function of one variable. Mathilda's rational integrator decides that
part completely.

### References

1. P. L. Chebyshev, *Sur l'intégration des différentielles irrationnelles*,
   Journal de Mathématiques Pures et Appliquées **18** (1853), 87–111 — the theorem.
2. J. F. Ritt, *Integration in Finite Terms*, Columbia University Press, 1948 —
   Liouville's theory, with the binomial case as an application.
3. E. A. Marchisotto and G.-A. Zakeri, *An invitation to integration in finite
   terms*, College Mathematics Journal **25** (1994), 295–308 — a modern proof of
   Chebyshev's theorem from Liouville's.
4. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005 — Chapter 2, the rational integrator the reduced integrals go to.
5. NIST *Digital Library of Mathematical Functions*, §8.17 (incomplete beta
   function) and §15.4 — the hypergeometric form of the non-elementary case.

---

## 2. Recognition and type selection

`recognise` scans the integrand once, structurally, with no expansion. It splits a
`Times` into three groups of factors:

- factors free of \(x\), multiplied into a constant prefactor \(C\);
- pure powers \(x^e\), whose exponents add up to \(p\);
- exactly **one** power \(B^q\) with rational \(q\), whose base `parse_binom` reads
  as a two-term sum \(a x^r + b\). One term must be free of \(x\), and the other
  must be a monomial \(c\,x^r\) with \(r \ne 0\) rational.

Anything else is rejected: a second binomial, a three-term base, an exponent that
is not a rational number, or \(x\) inside a transcendental function. After that the
type is chosen in the order of the table. The three numbers are easy to compute by
hand. For the two integrands of `In[1]` and `In[2]`:

```mathematica
In[3]:= With[{p = 1/2, q = 1/3, r = 1}, {q, (p + 1)/r, q + (p + 1)/r}]
Out[3]= {1/3, 3/2, 11/6}

In[4]:= With[{p = -5/6, q = 1/2, r = 1/3}, {q, (p + 1)/r, q + (p + 1)/r}]
Out[4]= {1/2, 1/2, 1}
```

\(\sqrt{x}\,(1+x)^{1/3}\) has none of the three numbers integral, so it is not
elementary. `In[1]` is a Type III integrand (\(m = 1\)).

Type I also needs \(N \ge 2\). When \(p\) and \(r\) are both integers and \(q\) is
an integer, the integrand is a rational function, which BronsteinRational already
handles, and the method declines it (§7).

---

## 3. Type I: \(q\) an integer

The binomial is a polynomial (or reciprocal polynomial) in \(x^r\), and only the
fractional powers of \(x\) need to be cleared. With \(x = u^N\) every power of
\(x\) becomes an integer power of \(u\):

```mathematica
In[5]:= Integrate[x^(1/3) (2 Sqrt[x] + 3)^3, x, Method -> "ChebychevAlgebraic"]
Out[5]= 1/5236 (106029 x^(4/3) + 154224 x^(11/6) + 80784 x^(7/3) + 14784 x^(17/6))

In[6]:= Integrate[x^(1/2)/(1 + x^(1/3)), x, Method -> "ChebychevAlgebraic"]
Out[6]= -6 x^(1/6) + 2 Sqrt[x] - 6/5 x^(5/6) + 6/7 x^(7/6) + 6 ArcTan[x^(1/6)]
```

In `In[6]`, \(p = 1/2\), \(r = 1/3\), \(q = -1\), so \(N = 6\). The rationalised
integrand is \(6 u^5 \cdot u^3/(1+u^2)\), and you can integrate it yourself:

```mathematica
In[7]:= Integrate[6 u^8/(1 + u^2), u]
Out[7]= -6 u + 2 u^3 - 6/5 u^5 + 6/7 u^7 + 6 ArcTan[u]
```

Substituting \(u = x^{1/6}\) gives `Out[6]` term for term. The code checks that the
reduced integrand really is rational in \(u\). After `Cancel[Together[...]]`,
`is_rational_in` requires the numerator and denominator to be polynomials in
\(u\). Only then does it call `Integrate[g, u]`. If the recursive call returns
anything containing an unevaluated `Integrate`, `integrate_in` rejects it.

---

## 4. Type II and Type III

### Type II: \((p+1)/r\) an integer

Here the substitution \(u^s = a x^r + b\) takes the root of the binomial itself, and
the back-substitution is \(u \to (a x^r + b)^{1/s}\). The answers come out in powers
of the original radical:

```mathematica
In[8]:= Integrate[x^3 (1 + x^2)^(1/3), x, Method -> "ChebychevAlgebraic"]
Out[8]= -3/8 (1 + x^2)^(4/3) + 3/14 (1 + x^2)^(7/3)

In[9]:= Integrate[1/(x Sqrt[1 + x^3]), x, Method -> "ChebychevAlgebraic"]
Out[9]= -2/3 ArcTanh[1/Sqrt[1 + x^3]]
```

The coefficients \(a, b\) may be symbolic, because they enter only as constants of
the rational integral in \(u\). Here \(p = -3\) and \(r = 2\), so \(k = -1\):

```mathematica
In[10]:= F2 = Integrate[(a x^2 + b)^(1/3)/x^3, x, Method -> "ChebychevAlgebraic"]
Out[10]= -(b + a x^2)^(1/3)/(2 x^2) - (a ArcTan[1/Sqrt[3] + (2 (b + a x^2)^(1/3))/(Sqrt[3] b^(1/3))])/(2 Sqrt[3] b^(2/3)) + (a Log[-b^(1/3) + (b + a x^2)^(1/3)])/(6 b^(2/3)) - (a Log[b^(2/3) + b^(1/3) (b + a x^2)^(1/3) + (b + a x^2)^(2/3)])/(12 b^(2/3))

In[11]:= Simplify[D[F2, x] - (a x^2 + b)^(1/3)/x^3]
Out[11]= 0
```

The cube root splits the denominator \(u^3 - b\) over \(\mathbb{Q}(b^{1/3})\). That
is where the `ArcTan` and the two logarithms come from.

### Type III: \(q + (p+1)/r\) an integer

This is the subtle case. The classical substitution is \(t = ((a x^r + b)/x^r)^{1/s}\),
a root of a *quotient*. Substituting that combined radical back is wrong on part of
the domain: \(\sqrt{(u-1)/u}\) and \(\sqrt{u-1}/\sqrt{u}\) differ by a sign when
\(u < 0\). So `ch_core` integrates in \(t\) but back-substitutes the **split**
radical

\[
t \;\to\; (a x^r + b)^{1/s} \, x^{-r/s},
\]

and every radical in the answer is then the principal root of a subexpression of
the integrand. `In[1]` came out this way, and it differentiates back exactly:

```mathematica
In[12]:= Simplify[D[F1, x] - x^(-5/6) Sqrt[x^(1/3) - 1]]
Out[12]= 0

In[13]:= F3 = Integrate[1/(x^2 (1 + x^2)^(3/2)), x, Method -> "ChebychevAlgebraic"]
Out[13]= (-1 - 2 x^2)/(x Sqrt[1 + x^2])

In[14]:= N[(D[F3, x] - 1/(x^2 (1 + x^2)^(3/2))) /. {{x -> 1.5}, {x -> -1.5}}]
Out[14]= {0.0, 0.0}
```

`In[14]` checks both half-lines. With the combined radical
\(\sqrt{(1+x^2)/x^2}\), the result would be wrong for \(x < 0\).

!!! note "No differentiate-back gate"
    Types I and II introduce one principal radical through an exact bijection.
    Type III's split back-substitution keeps every radical principal. So the
    method is **correct by construction** and never verifies by differentiation.
    With symbolic \(a, b\) that check is both branch-fragile and expensive. This
    mirrors the LinearRadicals and LinearRatioRadicals stages.

---

## 5. The generalised base

A base such as \(x^3(1+x)\) or \(2c\,x^{5/2} + 4d\,x^3\) is not literally
\(a x^r + b\), but it becomes one after a monomial is factored out. The second
entry point, `integrate_chebychev_general_try`, accepts these. `parse_binom_general`
first runs a cheap gate, `plausible_monomial_sum`, so that `Expand` is paid only on
a sum or product of monomials. It then expands the base and requires exactly two
distinct exponents \(e_1 < e_2\). That gives \(s = e_1\), \(r = e_2 - e_1\), and
\(a\), \(b\) as the coefficient sums. The integrand becomes

\[
x^{p + s q}\,(a x^r + b)^q \cdot W,
\qquad
W = \frac{\text{base}^q}{x^{s q}\,(a x^r + b)^q}.
\]

\(W\) is **locally constant** (\(W' = 0\) wherever it is analytic), so it rides
along in the constant prefactor. It is kept even though it equals 1 for \(x > 0\).
For \(x < 0\), \(\sqrt{x^3 B}\) and \(x^{3/2}\sqrt{B}\) differ by a sign, and
dropping \(W\) would leave an antiderivative that is right on only half the line.
You can see \(W\) in the answer as the outer factor
\(\sqrt{x^3(1+x)}/(x^{3/2}\sqrt{1+x})\):

```mathematica
In[15]:= F5 = Integrate[Sqrt[x^3 (1 + x)], x, Method -> "ChebychevAlgebraic"]
Out[15]= (Sqrt[x^3 (1 + x)] (((3 Sqrt[1 + x])/Sqrt[x] + (8 (1 + x)^(3/2))/x^(3/2) - (3 (1 + x)^(5/2))/x^(5/2))/(24 (-1 + (1 + x)/x)^3) + 1/8 ArcTanh[Sqrt[x]/Sqrt[1 + x]]))/(x^(3/2) Sqrt[1 + x])

In[16]:= N[(D[F5, x] - Sqrt[x^3 (1 + x)]) /. {{x -> 2.}, {x -> -3.}}]
Out[16]= {-1.33227*^-15, 8.88178*^-16 + 2.77556*^-17*I}
```

The residual vanishes for \(x > 0\) and for \(x < -1\), the two intervals where the
integrand is real.

---

## 6. Worked examples, graded

### 6.1 An elementary Type III, and a known limit

```mathematica
In[17]:= F4 = Integrate[1/(1 + x^4)^(1/4), x, Method -> "ChebychevAlgebraic"]
Out[17]= -1/2 ArcTan[(1 + x^4)^(1/4)/x] + 1/2 ArcTanh[x/(1 + x^4)^(1/4)]

In[18]:= Simplify[D[F4, x] - 1/(1 + x^4)^(1/4)]
Out[18]= 0

In[19]:= N[{F4 /. x -> 10^-6, F4 /. x -> -10^-6}]
Out[19]= {-0.785397, 0.785397}
```

Here \(p = 0\), \(r = 4\), \(q = -1/4\), so \(m = 0\). The answer is a correct
antiderivative on \(x > 0\) and on \(x < 0\), but it **jumps by \(\pi/2\) at
\(x = 0\)**, where the integrand is smooth. The Type III variable
\(t = (1+x^4)^{1/4}/x\) has a pole at \(x = 0\), and no continuity correction is
applied. A definite integral across the origin has to be split there. (Compare
the Jeffrey–Rich correction of the [Weierstrass](weierstrass.md) method, which
repairs exactly this kind of jump for \(\tan(x/2)\).)

### 6.2 The "not elementary" verdict

When none of the three numbers is an integer, the pinned method stays unevaluated.
It never returns a partial answer:

```mathematica
In[20]:= Integrate[Sqrt[x] (1 + x)^(1/3), x, Method -> "ChebychevAlgebraic"]
Out[20]= Integrate[Sqrt[x] (1 + x)^(1/3), x, Method -> "ChebychevAlgebraic"]

In[21]:= Integrate`Trager[Sqrt[x] (1 + x)^(1/3), x]
Out[21]= {"not elementary", "Kummer piece: the Hermite remainder is a nonzero holomorphic differential (no residues)"}
```

The verdict itself is `integrate_chebychev_nonelementary`, a pure exponent test
(Chebyshev's theorem) that the Automatic cascade consults. `In[21]` is an
independent confirmation: [Trager's algorithm](trager.md) reaches the same verdict
from the curve's divisor computation, without consulting the theorem.

### 6.3 The non-elementary closed form

For a strict binomial that the theorem proves non-elementary,
`integrate_chebychev_hypergeometric` builds

\[
\int x^p (a x^r + b)^q\,dx \;=\;
C\,\frac{x^{p+1}}{p+1}\;
\frac{(a x^r + b)^q}{(1 + a x^r/b)^{q}}\;
{}_2F_1\!\Bigl(-q,\ \mu;\ \mu + 1;\ -\frac{a}{b}x^r\Bigr),
\qquad \mu = \frac{p+1}{r}.
\]

The middle factor is locally constant. It is written \(b^q\) only when
`Positive[b]` is `True`. Otherwise it is kept as the quotient, which is what makes
the form right off the principal branch:

```mathematica
In[22]:= F6 = Integrate[x^3/Sqrt[2 + x^6], x]
Out[22]= (x^4 Hypergeometric2F1[1/2, 2/3, 5/3, -1/2 x^6])/(4 Sqrt[2])

In[23]:= N[(D[F6, x] - x^3/Sqrt[2 + x^6]) /. x -> 1.9]
Out[23]= 1.11022*^-16

In[24]:= F7 = Integrate[1/Sqrt[-1 + x^6], x]
Out[24]= (x Sqrt[1 - x^6] Hypergeometric2F1[1/2, 1/6, 7/6, x^6])/Sqrt[-1 + x^6]

In[25]:= N[(D[F7, x] - 1/Sqrt[-1 + x^6]) /. {{x -> 0.5}, {x -> 2.5}}]
Out[25]= {0.0 - 2.78423*^-16*I, 3.05311*^-16 + 6.10623*^-16*I}
```

With \(b = -1\), writing the factor as \((-1)^{-1/2}\) would have been wrong for
\(|x| < 1\). `In[25]` checks both sides of \(|x| = 1\).

Before returning the \({}_2F_1\), the stage asks `FunctionExpand` for a named form,
wrapped in `TimeConstrained[Quiet[...], 3]` (`CH_NAMED_FORM_SECONDS`). It keeps the
result only if no `Hypergeometric2F1`, `HypergeometricPFQ` or `MeijerG` remains.
The elliptic pencils come back this way:

```mathematica
In[26]:= F8 = Integrate[1/Sqrt[1 + x^4], x]
Out[26]= (x EllipticF[ArcSin[(-x^4)^(1/4)], -1])/(-x^4)^(1/4)

In[27]:= PossibleZeroQ[D[F8, x] - 1/Sqrt[1 + x^4]]
Out[27]= True
```

The integration probes inside that `FunctionExpand` are themselves binomials of
this class. A nesting counter, `ch_named_depth`, stops them from trying to name
their own \({}_2F_1\), and it is registered with the `TimeConstrained` unwind
registry so an abort cannot leave it raised.

---

## 7. Interaction with neighbouring methods

**Earlier stages take the simpler shapes.** With \(r = 1\) the binomial is a
linear radical, and stage 03 LinearRadicals closes it first. The pinned method
gives the same answer:

```mathematica
In[28]:= Integrate[x^2 Sqrt[1 + x], x]
Out[28]= 2/3 (1 + x)^(3/2) - 4/5 (1 + x)^(5/2) + 2/7 (1 + x)^(7/2)
```

**The generalised slot runs after DerivativeDivides.** The strict recogniser has an
early slot, `06 ChebychevAlgebraic`, right after the three radical stages. The
generalised recogniser runs in a second slot, under the same profile label, *after*
`12 DerivativeDivides`. DerivativeDivides keeps the integrand's own radical on
shapes such as \(\sqrt{x + \sqrt x}\), and that form is preferred:

```mathematica
In[29]:= Integrate[Sqrt[x + Sqrt[x]], x]
Out[29]= 2 (1/3 x Sqrt[Sqrt[x] + x] - 5/6 (1/2 Sqrt[x] Sqrt[Sqrt[x] + x] - 3/4 (Sqrt[Sqrt[x] + x] - 1/2 Log[1 + 2 Sqrt[x] + 2 Sqrt[Sqrt[x] + x]]))) + 2 (1/2 Sqrt[x] Sqrt[Sqrt[x] + x] - 3/4 (Sqrt[Sqrt[x] + x] - 1/2 Log[1 + 2 Sqrt[x] + 2 Sqrt[Sqrt[x] + x]]))

In[30]:= Integrate[Sqrt[x + Sqrt[x]], x, Method -> "ChebychevAlgebraic"]
Out[30]= (Sqrt[Sqrt[x] + x] ((-(3 (1 + Sqrt[x])^(5/2))/x^(5/4) + (8 (1 + Sqrt[x])^(3/2))/x^(3/4) + (3 Sqrt[1 + Sqrt[x]])/x^(1/4))/(12 (-1 + (1 + Sqrt[x])/Sqrt[x])^3) + 1/4 ArcTanh[x^(1/4)/Sqrt[1 + Sqrt[x]]]))/(Sqrt[1 + Sqrt[x]] x^(1/4))
```

The pinned answer is a Type III result in \(x^{1/4}\) with the locally constant
\(W\) in front. The cascade's answer comes from DerivativeDivides.

**Trager can get there first.** A generalised binomial with integer exponents
inside one radical, such as \(\sqrt{x^3(1+x)}\), is an algebraic function that
stage 08b Trager accepts. Trager runs before the generalised Chebychev slot, so the
Automatic answer is Trager's:

```mathematica
In[31]:= Integrate[Sqrt[x^3 (1 + x)], x]
Out[31]= (-3 Sqrt[x^3 + x^4] + 2 x Sqrt[x^3 + x^4] + 8 x^2 Sqrt[x^3 + x^4])/(24 x) + 1/16 Log[(x + 2 x^2 + 2 Sqrt[x^3 + x^4])/x]
```

Compare it with the pinned `Out[15]`.

**A non-elementary binomial skips the search.** When
`integrate_chebychev_nonelementary` holds, the cascade sets `binom_nonelem`. That
skips DerivativeDivides, which spent 1–3 s on these integrands and closed nothing.
It also cuts ParallelMixedSpecial's budget from 10 s (`PMS_CASCADE_BUDGET_SECONDS`)
to 1 s (`PMS_BINOMIAL_BUDGET_SECONDS`): that stage closes only the elliptic pencils
there, in under 0.2 s. In the Roach slot, profile label `19 RoachMeijerG`, it calls
`integrate_chebychev_hypergeometric` instead of the general Meijer-G route. That
route cost about 6 s when the \({}_2F_1\) had no named form, and it wrote
\((b + a x^r)^q\) as \(b^q(1 + a x^r/b)^q\), which is wrong off the principal branch.

**DSolve.** `DSolve`'s autonomous reduction (`src/calculus/dsolve_autonomous.c`)
calls `integrate_chebychev_general_try` directly for its spin-guarded quadratures.

---

## 8. Scope and how it fits the cascade

**Pinning.** `Integrate[f, x, Method -> "ChebychevAlgebraic"]` runs
`integrate_chebychev_general_try`, which accepts both strict and generalised bases,
and returns only an elementary answer. The package head
`Integrate`ChebychevAlgebraic[f, x]` does the same:

```mathematica
In[32]:= Integrate`ChebychevAlgebraic[x^2 Sqrt[1 + x^3], x]
Out[32]= 2/9 (1 + x^3)^(3/2)
```

The pinned method never returns the \({}_2F_1\) of §6.3. That form exists only in
the Automatic cascade.

**Cascade stages.** Profile label `06 ChebychevAlgebraic` covers two slots: the
strict recogniser (`integrate_chebychev_try`) after 05 LinearRatioRadicals, and the
generalised one after 12 DerivativeDivides. The non-elementary \({}_2F_1\) fills the
`19 RoachMeijerG` slot. It, and the shortened ParallelMixedSpecial budget, are
skipped under `g_integrate_no_special`, the flag for speculative sub-integrals. Set
`MATHILDA_INTEGRATE_PROFILE=1` to see which slot closed an integrand.

**Budgets and gates.** The elementary path has no time budget. It is a structural
scan followed by one rational integral. The guards are the recursion depth
`CH_MAX_DEPTH = 8`, the exactness gate `is_rational_in`, and the rejection of any
result that still contains `Integrate`. Unlike Trager and Bronstein, the stage has
no timed-out state and is never resumed at 17b. Only the `FunctionExpand` naming
step of §6.3 is timed, at 3 s, and an enclosing abort is passed on rather than
answered.

**What it declines.**

```mathematica
In[33]:= Integrate[x (1 + x^2)^3, x, Method -> "ChebychevAlgebraic"]
Out[33]= Integrate[x (1 + x^2)^3, x, Method -> "ChebychevAlgebraic"]

In[34]:= Integrate[Sqrt[1 + x + x^2], x, Method -> "ChebychevAlgebraic"]
Out[34]= Integrate[Sqrt[1 + x + x^2], x, Method -> "ChebychevAlgebraic"]

In[35]:= Integrate[x^n Sqrt[1 + x^2], x, Method -> "ChebychevAlgebraic"]
Out[35]= Integrate[x^n Sqrt[1 + x^2], x, Method -> "ChebychevAlgebraic"]

In[36]:= Integrate[1/Sqrt[x (1 + x^2)], x, Method -> "ChebychevAlgebraic"]
Out[36]= Integrate[1/Sqrt[x (1 + x^2)], x, Method -> "ChebychevAlgebraic"]
```

In order:

- a rational integrand (Type I with \(N = 1\)), which BronsteinRational handles;
- a trinomial base, which QuadraticRadicals handles;
- a symbolic exponent, for which the theorem cannot be applied;
- a generalised binomial (\(p = -1/2\), \(r = 2\), \(q = -1/2\), so the three
  numbers are \(-1/2, 1/4, -1/4\)) that is not elementary. It is an elliptic
  integral.

The method also declines a product of two binomials and any \(x\) inside a
transcendental function.

**Known limits.**

- Type III answers can be discontinuous where \(x^r\) has a zero or pole (§6.1).
- The generalised recogniser keeps the locally constant \(W\), so its answers carry
  a visible extra quotient of radicals. This is the price of being right for
  \(x < 0\).
- The non-elementary verdict that drives the cascade is computed for strict bases
  only. A generalised base that is not elementary, such as `In[36]`, goes through
  the ordinary search stages and not the direct \({}_2F_1\).
- Naming the \({}_2F_1\) can cost up to the 3 s bound when `FunctionExpand` has no
  named form. `In[22]` takes about 2 s for this reason.

---

Next: **[The continuous Weierstrass substitution](weierstrass.md)** · [All integration methods](index.md)
