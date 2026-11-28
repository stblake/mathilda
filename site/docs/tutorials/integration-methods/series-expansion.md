# Term-by-term series integration

`Method -> "SeriesExpansion"` (synonym `"SeriesTermByTerm"`) evaluates a
**log-weighted rational integral on \([0,1]\)**,

\[
\int_0^1 R(x)\,\log^k x\,dx, \qquad k\ge 1,
\]

when the denominator of \(R\) divides a **cyclotomic binomial** \(1\pm x^d\).
It expands \(1/(1\mp x^d)\) as a geometric series, integrates each term
exactly, and hands the resulting \(p\)-series to `Sum[]` to resum.

```mathematica
In[1]:= Integrate[Log[x]/(1 + x^2), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[1]= -Catalan

In[2]:= Integrate[Log[x]^2/(1 + x^2), {x, 0, 1}, Method -> "SeriesTermByTerm"]
Out[2]= 1/16 Pi^3
```

The first line is one of the standard definitions of Catalan's constant,
\(G=\sum_{n\ge0}(-1)^n/(2n+1)^2\). The antiderivative of \(\log x/(1+x^2)\)
involves the dilogarithm at imaginary arguments, but the definite value needs
none of that: the integral *is* a Dirichlet series in disguise. The method is
the textbook technique of "expand, swap, resum". The implementation is narrow,
and that is deliberate. It accepts only the cases where the coefficient of
every term follows from exact polynomial division, rather than being guessed
from sample terms, and where the interchange of sum and integral is provably
justified.

!!! note "Scope in one line"
    This is not a general "integrate any power series" engine. The code
    (`src/calculus/integrate_series.c`, 335 lines) handles one family: the
    interval is exactly `{x, 0, 1}`, the integrand is a \(\log^k x\) weight
    (\(1\le k\le 20\)) times a rational function with no pole at \(0\), and
    the denominator divides \(1\pm x^d\) for some \(d\le 24\). Symbolic
    parameters are allowed in a constant factor, and the numeric cross-check
    samples them from the assumption region (§2, stage 5).

---

## 1. The mathematical idea

### The two identities

The method rests on two exact facts. The first is the **log-moment** integral,
obtained by differentiating \(\int_0^1x^{s}\,dx=1/(s+1)\) \(k\) times with
respect to \(s\):

\[
\int_0^1 x^{m}\log^k x\,dx \;=\; \frac{(-1)^k\,k!}{(m+1)^{k+1}}, \qquad m>-1 .
\]

The second is the geometric series for a cyclotomic binomial. With
\(\varepsilon=\pm1\),

\[
\frac{1}{1-\varepsilon x^d} \;=\; \sum_{n\ge0}\varepsilon^n x^{dn}, \qquad 0\le x<1 .
\]

### Putting them together

Suppose \(Q\mid 1-\varepsilon x^d\) and \(N\) is a polynomial. Write
\(N/Q = \tilde N/(1-\varepsilon x^d)\), and divide
\(\tilde N = P\,(1-\varepsilon x^d) + S\) with \(\deg S<d\). If
\(P=\sum_m c_m x^m\) and \(S=\sum_{j<d}s_jx^j\), then

\[
\int_0^1 \frac{N}{Q}\log^k x\,dx
 = (-1)^k k!\left[\sum_m \frac{c_m}{(m+1)^{k+1}}
 + \sum_{j=0}^{d-1} s_j \sum_{n\ge0}\frac{\varepsilon^n}{(dn+j+1)^{k+1}}\right].
\]

Each inner sum is a Hurwitz zeta value when \(\varepsilon=+1\), and a
difference of two Hurwitz values (a Dirichlet \(\beta\) or \(\eta\) value) when
\(\varepsilon=-1\):

\[
\sum_{n\ge0}\frac{1}{(dn+r)^{s}} = d^{-s}\zeta\!\left(s,\tfrac{r}{d}\right),\qquad
\sum_{n\ge0}\frac{(-1)^n}{(dn+r)^{s}} = (2d)^{-s}\!\left[\zeta\!\left(s,\tfrac{r}{2d}\right)-\zeta\!\left(s,\tfrac{r+d}{2d}\right)\right].
\]

### Why the swap is legal

With \(k\ge1\), every resummed series is a \(p\)-series with \(p=k+1\ge2\), so
it converges **absolutely**. The header comment in `integrate_series.h` takes
that as the guarantee. A direct argument, on the integral side, runs as
follows. For \(\varepsilon=+1\), the terms
\(x^{dn}|\log x|^k\) all have one sign, so monotone convergence applies. For
\(\varepsilon=-1\), the partial sums of \(\sum(-x^d)^n\) are bounded by \(2\) on
\([0,1]\), so \(2\,|\tilde N(x)|\,|\log x|^k\) is an integrable dominating
function. The requirement \(k\ge1\) also matters for convergence itself. For
\(\varepsilon=+1\) and \(k=0\), the integral diverges at \(x=1\), and the factor
\(\log^k x\) is exactly what cancels the pole there.

### References

1. T. J. I'A. Bromwich, *An Introduction to the Theory of Infinite Series*,
   2nd ed., Macmillan, 1926 — term-by-term integration of series.
2. G. Boros, V. H. Moll, *Irresistible Integrals*, Cambridge, 2004 —
   log-rational integrals and Catalan's constant.
3. NIST *Digital Library of Mathematical Functions*, §25.11 (Hurwitz zeta),
   §25.15 (Dirichlet \(L\)-functions).
4. I. S. Gradshteyn, I. M. Ryzhik, *Table of Integrals, Series, and Products*,
   7th ed., §4.231–4.233.

---

## 2. The algorithm, stage by stage

The whole method is `integrate_series_try` in `src/calculus/integrate_series.c`.

### Stage 1: gate and strip the logarithm

The interval must be literally `{x, 0, 1}`. The routine walks the top-level
`Times` and collects every `Log[x]` and every `Log[x]^n` with integer
\(n\ge1\) into \(k\). It requires \(1\le k\le 20\). Everything else forms the
*rest*.

```mathematica
In[3]:= Integrate[Log[x]^2/(1 + x), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[3]= 3/2 Zeta[3]

In[4]:= Integrate[Log[x]/(1 + x), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[4]= -1/12 Pi^2
```

### Stage 2: a rational rest with no pole at the origin

The rest goes through `Together`, `Numerator` and `Denominator`. Both parts must
satisfy `PolynomialQ` in \(x\), the denominator \(Q\) must actually depend on
\(x\), and \(Q(0)\ne0\). The constant multiplier is factored out first: the
\(x\)-free factors of the integrand, and the content \(Q(0)\) of the
denominator, so `c Log[x]/(1 + x^2)` and `Log[x]/(c + c x^2)` reach the
cyclotomic test as \(\log x/(1+x^2)\) times \(c\) and \(1/c\).

### Stage 3: the cyclotomic divisor

For \(d=1,2,\dots,\) `SERIES_DMAX` \(=24\), and for \(\varepsilon=-1\) before
\(\varepsilon=+1\), the routine tests `PolynomialRemainder[1 - ε x^d, Q, x] == 0`.
The first hit fixes \(d\) and \(\varepsilon\), and the cofactor
`PolynomialQuotient[1 - ε x^d, Q, x]` multiplies the numerator. Because the
remainder is computed exactly, a near-miss leaves a nonzero remainder and the
stage declines. A false match is impossible. Trying \(1+x^d\) first means a
factor such as \(1+x^2\) gets its natural alternating form, not the larger
\(1-x^4\).

```mathematica
In[5]:= v5 = Integrate[Log[x]/(1 + x + x^2), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[5]= 1/9 (-Zeta[2, 1/3] + Zeta[2, 2/3])

In[6]:= N[v5] - NIntegrate[Log[x]/(1 + x + x^2), {x, 0, 1}]
Out[6]= 1.11022*^-16

In[7]:= Integrate[Log[x]^2/(1 - x + x^2), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[7]= 1/108 (Zeta[3, 1/6] + Zeta[3, 1/3] - Zeta[3, 2/3] - Zeta[3, 5/6])

In[8]:= Integrate[Log[x]/((1 + x) (1 + x^2)), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[8]= 1/32 (Pi^2 - 2 Zeta[2, 1/4])
```

Here \(1+x+x^2\) divides \(1-x^3\), and \(1-x+x^2\) divides \(1+x^3\). The
product \((1+x)(1+x^2)\) divides neither \(1+x^d\) nor \(1-x^d\) for \(d<4\),
and \(1+x^4\) is tried before \(1-x^4\), so the hit is \(1-x^4\). `Zeta[s, a]`
with two arguments is the Hurwitz zeta function.

### Stage 4a: the polynomial part

After `Expand`, the numerator is split as \(P\,(1-\varepsilon x^d)+S\). The
quotient \(P\) contributes a *finite* sum of log-moments, through
`logmoment_weight(k, m)`:

```mathematica
In[9]:= Integrate[x^3 Log[x]/(1 + x^2), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[9]= 1/48 (-12 + Pi^2)
```

Here \(d=2\), \(\varepsilon=-1\), and \(x^3 = x\,(1+x^2) - x\), so \(P=x\) and
\(S=-x\). The quotient contributes \(\int_0^1 x\log x\,dx=-\tfrac14\). The remainder
contributes \((-1)(-1)^1 1!\sum_n(-1)^n/(2n+2)^2=\tfrac14\eta(2)=\pi^2/48\).
Together they give \((\pi^2-12)/48\).

### Stage 4b: one `Sum` per residue class

For each nonzero coefficient \(s_j\) of the remainder \(S\), the routine builds

\[
s_j\,(-1)^k k!\;\texttt{Sum}\!\left[\frac{\varepsilon^n}{(dn+j+1)^{k+1}},\{n,0,\infty\}\right]
\]

in a private index `` Integrate`Series`n `` and evaluates it. It rejects the
result if `Sum` comes back unevaluated, if the result still contains \(n\), or
if it is non-finite. The final value goes through `Simplify`, under the
assumptions when any were given.

```mathematica
In[10]:= Integrate[x Log[x]/(1 + x^4), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[10]= -1/4 Catalan

In[11]:= Integrate[Log[x]^3/(1 + x^3), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[11]= 1/216 (-Zeta[4, 1/6] + Zeta[4, 2/3])

In[12]:= v12 = Integrate[Log[x]^2 (1 + x^2)/(1 + x^4), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[12]= 1/256 (Zeta[3, 1/8] + Zeta[3, 3/8] - Zeta[3, 5/8] - Zeta[3, 7/8])

In[13]:= N[v12] - NIntegrate[Log[x]^2 (1 + x^2)/(1 + x^4), {x, 0, 1}]
Out[13]= 0.0
```

The resummation is whatever `Sum[]` returns. When it finds a named constant
(`Catalan`, \(\pi^k\), \(\zeta(3)\)) the answer uses it. Otherwise the answer is
left as Hurwitz zeta values, as in `In[11]` and `In[12]`.

### Stage 5: the numeric backstop

The shared helper `integrate_sample_numeric_agrees`
(`src/calculus/integrate_sample.c`, also used by
[`FeynmanParameter`](feynman-parameter.md)) evaluates `N` of the closed form and
compares it with `NIntegrate` of the original integrand over \([0,1]\), with
warnings muted. Free parameters are given values drawn from the assumption
region (a table of generic rationals, then `FindInstance`), at up to two
points. The two sides must agree to a relative tolerance of \(10^{-3}\), at
least once and never disagree, or the stage declines. This keeps the method's
no-wrong-answer property, and a constant parameter no longer defeats it (§5).

---

## 3. The non-alternating case under a pin

Under `Automatic`, the \(1-x^m\) family is claimed first by the Beta method's
`integrate_ratlog01_try`, which returns a `HurwitzZeta` form (see
[Euler Beta integrals](beta.md) §4.1). A pinned `"SeriesExpansion"` runs only
its own stage, so it handles \(1-x^d\) too, through the \(\varepsilon=+1\)
branch:

```mathematica
In[14]:= Integrate[Log[x]/(1 - x), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[14]= -1/6 Pi^2

In[15]:= Integrate[x^5 Log[x]/(1 - x^6), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[15]= -1/216 Pi^2
```

---

## 4. Graded examples and declines

Easy to hard, the closed cases above run from a single Dirichlet value
(`In[1]`) through polynomial parts (`In[9]`) to several residue classes
(`In[12]`). The method cannot certify that an integral is "not elementary",
since it does not look for antiderivatives at all. What it can certify is that
an input lies outside its family, and then it declines:

```mathematica
In[16]:= Integrate[Log[x]/(2 + x), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[16]= Integrate[Log[x]/(2 + x), {x, 0, 1}, Method -> "SeriesExpansion"]

In[17]:= Integrate[Log[x]/(1 + x^2)^2, {x, 0, 1}, Method -> "SeriesExpansion"]
Out[17]= Integrate[Log[x]/(1 + x^2)^2, {x, 0, 1}, Method -> "SeriesExpansion"]

In[18]:= Integrate[1/(1 + x^2), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[18]= Integrate[1/(1 + x^2), {x, 0, 1}, Method -> "SeriesExpansion"]

In[19]:= Integrate[Log[x]/(1 + x^2), {x, 0, 2}, Method -> "SeriesExpansion"]
Out[19]= Integrate[Log[x]/(1 + x^2), {x, 0, 2}, Method -> "SeriesExpansion"]

In[20]:= Integrate[Log[x]/(1 + x^25), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[20]= Integrate[Log[x]/(1 + x^25), {x, 0, 1}, Method -> "SeriesExpansion"]
```

Each decline has a different cause:

- `In[16]`: \(2+x\) divides no \(1\pm x^d\), because its root \(-2\) is not a
  root of unity.
- `In[17]`: a repeated factor cannot divide the squarefree \(1\pm x^d\). (The
  series still exists, but its coefficients grow linearly in \(n\), and this
  stage does not build that form.)
- `In[18]`: \(k=0\). There is no log weight, and the integral is
  Newton–Leibniz's.
- `In[19]`: the interval is not \([0,1]\).
- `In[20]`: \(d=25 > \) `SERIES_DMAX`.

---

## 5. Interaction with neighbouring methods

Under `Automatic`, the definite dispatcher in `src/calculus/integrate.c` runs
this stage in the **pre-Newton–Leibniz** block. It comes after
`integrate_ratlog01_try` (which owns \(1-x^m\)) and before
[`FeynmanParameter`](feynman-parameter.md) and the remaining Beta stages. The
code comment gives the reason: the antiderivatives are polylogarithmic, so
Newton–Leibniz has to work harder for the same number. In the current build,
Newton–Leibniz *does* close many of these integrals through a `PolyLog`
antiderivative, so the parametric case has two routes:

```mathematica
In[21]:= Integrate[c Log[x]/(1 + x^2), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[21]= -c Catalan

In[22]:= Integrate[c Log[x]/(1 + x^2), {x, 0, 1}]
Out[22]= -c Catalan

In[23]:= Integrate[Log[x]/(1 + x^2), {x, 0, 1}, Method -> "NewtonLeibniz"]
Out[23]= -Catalan
```

In `In[21]` the stage factors out \(c\), resums \(-\text{Catalan}\), and
checks \(-c\,\text{Catalan}\) against `NIntegrate` at sample values of \(c\).
`In[22]` reaches the same value under `Automatic`.

- **\(1-x^m\) denominators** → Beta stage 1 (`integrate_ratlog01_try`) under
  `Automatic`, with a `HurwitzZeta` answer.
- **Half-line \(R(x)\log^n x\)** → `"RationalLog"` / `"Mellin"`. This stage
  needs \([0,1]\).
- **\(\log^k x\) in the denominator**, e.g. \((x^a-1)/\log x\) →
  [`"FeynmanParameter"`](feynman-parameter.md).

---

## 6. Scope and how it fits the cascade

- **Pinning.** `Method -> "SeriesExpansion"` or `"SeriesTermByTerm"`; the two
  names map to the same `METHOD_SERIES` in `method_from_string`. The explicit
  entry point `` Integrate`SeriesExpansion[f, {x, 0, 1}] `` accepts only an
  `Assumptions` option. A pinned definite method has no Newton–Leibniz
  fallback, so a decline returns the input unevaluated, silently. On the
  indefinite form `Integrate[f, x, Method -> "SeriesExpansion"]` the
  dispatcher does nothing (`METHOD_SERIES` is in the definite-only `break`
  group), and the input stays unevaluated.
- **Cascade label.** None: it is a definite-integral stage. The
  `08b … 18` stage table in `integrate.c` numbers only the indefinite cascade.
- **Budgets and caps.** There is no time budget. The hard caps are
  \(1\le k\le20\), \(d\le24\) (`SERIES_DMAX`), at most 64 top-level factors,
  and a \(10^{-3}\) relative tolerance in the `NIntegrate` cross-check. The
  costliest steps are the up to \(2\times 24\) exact `PolynomialRemainder`
  probes, and the `Sum` and `NIntegrate` calls once a match is found.
- **Skipped under `Automatic` when** the integrand contains an undefined
  function of \(x\). A pinned method still runs.
- **Known limits.** Symbolic parameters only in a constant factor or in the
  content of the denominator. No repeated cyclotomic factors. No other
  interval. Only \(\log x\) weights, so \(\log(1-x)\) and \(\log(1+x)\) are
  not handled here. Whether the answer uses a named constant depends on what
  `Sum[]` returns.

---

Next: **[Frullani logarithm integrals ("FeynmanParameter")](feynman-parameter.md)** · [All integration methods](index.md)
