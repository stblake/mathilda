# Radicals of a Möbius ratio

`Method -> "LinearRatioRadicals"` integrates a rational function of \(x\) and of
fractional powers of **one linear-fractional form**
\(r = (a x + b)/(c x + d)\). It substitutes \(u = r^{1/n}\), inverts the Möbius map
to write \(x\) as a rational function of \(u\), integrates the resulting rational
function, and substitutes back.

```mathematica
In[1]:= Integrate[((x - 1)/(x + 1))^(1/3)/x, x, Method -> "LinearRatioRadicals"]
Out[1]= -Sqrt[3] ArcTan[-1/Sqrt[3] + (2 ((-1 + x)/(1 + x))^(1/3))/Sqrt[3]] + Sqrt[3] ArcTan[1/Sqrt[3] + (2 ((-1 + x)/(1 + x))^(1/3))/Sqrt[3]] - Log[-1 + ((-1 + x)/(1 + x))^(2/3)] + 1/2 Log[1 + ((-1 + x)/(1 + x))^(2/3) + ((-1 + x)/(1 + x))^(4/3)]

In[2]:= Integrate[1/((1 - x) Sqrt[(1 + x)/(1 - x)]), x, Method -> "LinearRatioRadicals"]
Out[2]= 2 ArcTan[Sqrt[(1 + x)/(1 - x)]]
```

`In[1]` is a cube root of a ratio. Its curve \(y^3 = (x-1)/(x+1)\) is rational, and
the answer is two arctangents and two logarithms of \(u\). `In[2]` is
\(1/\sqrt{1-x^2}\) in disguise on \((-1, 1)\), and \(2\arctan\sqrt{(1+x)/(1-x)}\)
is \(\arcsin x + \pi/2\) there.

The substitution is classical (Euler, Hardy). It is the general form of which
[`"LinearRadicals"`](linear-radicals.md) is the case \(c = 0\), and for square roots
it overlaps mathematically with [`"QuadraticRadicals"`](quadratic-radicals.md).
In Mathilda it is stage 05 of the Automatic cascade, implemented in
`src/calculus/integrate_linratiorad.c`. Its scan is written so that the three
rationalising stages never claim the same integrand. [Trager](trager.md) (stage
08b) decides all of them and more, at much greater cost.

---

## 1. The mathematical idea

### A Möbius image of a rational curve

Let \(r = (a x + b)/(c x + d)\) with \(a d - b c \ne 0\), so that \(r\) is a
non-degenerate Möbius map, and let \(y = r^{1/n}\). The integrands in scope form the
field \(K = \mathbb{C}(x, y)\). Solving \(y^n = r\) for \(x\):

\[
x = \frac{d\,y^n - b}{a - c\,y^n} \in \mathbb{C}(y),
\]

so \(K = \mathbb{C}(u)\) with \(u = y\). The curve \(y^n = (ax+b)/(cx+d)\) has genus
0, and this is its rational parametrisation. Differentiating,

\[
dx = \frac{n\,(a d - b c)\,u^{n-1}}{(a - c\,u^n)^2}\,du ,
\]

so that

\[
\int R\!\left(x, r^{p_1/q_1}, \ldots\right)dx
= \int R\!\left(\frac{d u^n - b}{a - c u^n},\, u^{p_1 n/q_1}, \ldots\right)
\frac{n\,(ad - bc)\,u^{n-1}}{(a - c u^n)^2}\,du ,
\]

with \(n\) the least common multiple of the \(q_i\). The determinant \(ad - bc\) is
the Jacobian of the Möbius map. If it vanishes, \(r\) is constant and there is no
radical to remove.

### Liouville, specialised

As for the [linear case](linear-radicals.md#liouvilles-theorem-specialised), an
integrand in \(\mathbb{C}(u)\) always has an elementary antiderivative: a rational
part plus logarithms of \(u - \alpha\) over the roots \(\alpha\) of the rationalised
denominator.

!!! note "Theorem"
    Every rational function of \(x\) and of radicals of a single non-degenerate
    Möbius form \((ax+b)/(cx+d)\) has an elementary antiderivative in
    \(\overline{\mathbb{Q}}\bigl(x, r^{1/n}\bigr)\) plus
    \(\overline{\mathbb{Q}}\)-linear combinations of logarithms of elements of
    that field.

So, like its siblings, the method has no "not elementary" outcome on its class.

### Why the radicals must share one spelling

The rewrite \(r^{p/q} \to u^{p n/q}\) is exact because principal powers satisfy
\((r^{1/n})^k = r^{k/n}\) for integer \(k\). It would **not** be exact to combine
different radicals. \((x+1)^{1/3}(x-1)^{-1/3}\) and \(\bigl((x+1)/(x-1)\bigr)^{1/3}\)
differ by a factor \(e^{\pm 2\pi i/3}\) for \(-1 < x < 1\), where \(x - 1 < 0\).
So the scan insists on one structurally shared base and does not try to merge
radicals.

### References

1. L. Euler, *Institutiones calculi integralis*, vol. 1, St Petersburg, 1768,
   sect. I, ch. II.
2. G. H. Hardy, *The Integration of Functions of a Single Variable*, 2nd ed.,
   Cambridge, 1916, § 13: \(R\{x, ((ax+b)/(cx+d))^{1/n}\}\).
3. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005, ch. 2.
4. B. M. Trager, *Integration of Algebraic Functions*, PhD thesis, MIT, 1984.

---

## 2. Recognition: `lrr_scan` and `lrr_mobius_coeffs`

`lrr_core` walks the integrand with `lrr_scan` and looks at every
`Power[base, p/q]` with \(|q| > 1\) and an \(x\)-dependent base. All such bases
must be structurally equal (`expr_eq`), and \(n\) is the LCM of the \(|q|\). Unlike
the scans of the two sibling stages, **no polynomiality is required**. The base is
a ratio, which the evaluator stores as `Times[num, Power[den, -1]]`:

```mathematica
In[3]:= FullForm[Sqrt[(1 - x)/(1 + x)]]
Out[3]= Power[Times[Plus[1, Times[-1, x]], Power[Plus[1, x], -1]], Rational[1, 2]]
```

`lrr_mobius_coeffs` then canonicalises the shared base with
`Cancel[Together[...]]`, expands its numerator and denominator, and requires:

- numerator and denominator are polynomials in \(x\);
- the numerator has degree at most 1;
- the denominator has degree **exactly** 1. A constant denominator means a plain
  linear radical, which is `"LinearRadicals"`' job;
- \(a d - b c \ne 0\).

Because of the canonicalisation, a base written in any rational spelling is
accepted:

```mathematica
In[4]:= Integrate[Sqrt[1/x + 1], x, Method -> "LinearRatioRadicals"]
Out[4]= Sqrt[1 + 1/x] x + ArcTanh[1/Sqrt[1 + 1/x]]
```

Here `1 + 1/x` becomes \((x + 1)/x\), so \(a = b = c = 1\) and \(d = 0\). The
declines follow the bullet list in order:

```mathematica
In[5]:= Integrate[Sqrt[(x^2 + 1)/(x + 1)], x, Method -> "LinearRatioRadicals"]
Out[5]= Integrate[Sqrt[(1 + x^2)/(1 + x)], x, Method -> "LinearRatioRadicals"]

In[6]:= Integrate[Sqrt[(x + 1)/2], x, Method -> "LinearRatioRadicals"]
Out[6]= Integrate[Sqrt[1/2 (1 + x)], x, Method -> "LinearRatioRadicals"]

In[7]:= Integrate[Sqrt[(x + 1)/2], x, Method -> "LinearRadicals"]
Out[7]= 4/3 (1/2 (1 + x))^(3/2)

In[8]:= Integrate[Sqrt[(2 x + 2)/(x + 1)], x, Method -> "LinearRatioRadicals"]
Out[8]= Integrate[Sqrt[(2 + 2 x)/(1 + x)], x, Method -> "LinearRatioRadicals"]
```

`In[5]` has a quadratic numerator (genus 1 after clearing). `In[6]` has a constant
denominator, and `In[7]` shows the sibling stage taking it. In `In[8]` the ratio
cancels to the constant 2, so the denominator degree is 0. The method is refused
before the determinant test is reached.

Two more declines come from the shared-base rule and from the rationality check.
After `poly_subst_radical_to_gen` (\(r^{p/q} \to u^{pn/q}\), bare \(r \to u^n\)), the
numerator and denominator must be polynomials in \(\{x, u\}\):

```mathematica
In[9]:= Integrate[(x + 1)^(1/3) (x - 1)^(-1/3), x, Method -> "LinearRatioRadicals"]
Out[9]= Integrate[(1 + x)^(1/3)/(-1 + x)^(1/3), x, Method -> "LinearRatioRadicals"]

In[10]:= Integrate[Sqrt[(x - 1)/(x + 1)] Log[x], x, Method -> "LinearRatioRadicals"]
Out[10]= Integrate[Sqrt[(-1 + x)/(1 + x)] Log[x], x, Method -> "LinearRatioRadicals"]
```

`In[9]` is the branch example of §1: two bases, so the scan refuses it.

---

## 3. Inverting the Möbius map

With \(a, b, c, d\) and \(n\) known, `lrr_core` creates the fresh symbol
`` Integrate`LinearRatioRadicals`u$k `` and builds

\[
R(x, u)\;\cdot\;\frac{n\,(ad - bc)\,u^{n-1}}{(a - c u^n)^2}\;\Big|_{x \to (d u^n - b)/(a - c u^n)} ,
\]

applies `Cancel[Together[...]]`, and hands the result to the full `Integrate` in
\(u\), where stage 02 (`BronsteinRational`) closes it. The answer is
back-substituted \(u \to r^{1/n}\) with `ReplaceAll`.

By hand, for \(\sqrt{x/(x+1)}\): \(a = 1, b = 0, c = 1, d = 1\) and \(n = 2\), so
\(x = u^2/(1 - u^2)\), \(dx = 2u/(1-u^2)^2\,du\), and the integrand becomes
\(2u^2/(1-u^2)^2\):

```mathematica
In[11]:= Integrate[2 u^2/(1 - u^2)^2, u]
Out[11]= -u/(-1 + u^2) - ArcTanh[u]

In[12]:= F1 = Integrate[2 u^2/(1 - u^2)^2, u] /. u -> Sqrt[x/(x + 1)]
Out[12]= -Sqrt[x/(1 + x)]/(-1 + x/(1 + x)) - ArcTanh[Sqrt[x/(1 + x)]]

In[13]:= F1 === Integrate[Sqrt[x/(x + 1)], x, Method -> "LinearRatioRadicals"]
Out[13]= True

In[14]:= Simplify[D[F1, x] - Sqrt[x/(x + 1)]]
Out[14]= 0
```

The answer keeps \(u^2\) written as \(r\), which is why denominators like
\(-1 + x/(1+x)\) appear. Nothing simplifies them afterwards. They are exactly
\(u^2 - 1\). As with the sibling stages there is **no differentiate-back
verification**, because the map is birational and the radical rewrite is exact
(§1). The comment in the source adds that on symbolic parameters such a check would
stall. If the sub-integral returns with an `Integrate[...]` inside, the stage
declines. Recursion is capped by `LRR_MAX_DEPTH = 8`.

---

## 4. Worked examples, graded

### 4.1 A polynomial factor

```mathematica
In[15]:= Integrate[x Sqrt[(x - 1)/(x + 1)], x, Method -> "LinearRatioRadicals"]
Out[15]= (-Sqrt[(-1 + x)/(1 + x)] + 3 ((-1 + x)/(1 + x))^(3/2))/(-1 + (-1 + x)/(1 + x))^2 + ArcTanh[Sqrt[(-1 + x)/(1 + x)]]
```

The factor \(x\) becomes \((u^2 + 1)/(1 - u^2)\), so the rationalised integrand has
a triple pole at \(u = \pm 1\). Hermite reduction produces the rational part, and
the log part is one `ArcTanh`.

### 4.2 A cube root with an algebraic log part

```mathematica
In[16]:= Integrate[1/((x - 2) ((x - 1)/(x + 1))^(1/3)), x, Method -> "LinearRatioRadicals"]
Out[16]= -Sqrt[3] ArcTan[1/Sqrt[3] + (2 ((-1 + x)/(1 + x))^(1/3))/Sqrt[3]] + 3^(5/6) ArcTan[1/Sqrt[3] + (2 ((-1 + x)/(1 + x))^(1/3))/3^(1/6)] - Log[-1 + ((-1 + x)/(1 + x))^(1/3)] + 3^(1/3) Log[-1/3^(1/3) + ((-1 + x)/(1 + x))^(1/3)] + 1/2 Log[1 + ((-1 + x)/(1 + x))^(1/3) + ((-1 + x)/(1 + x))^(2/3)] - 1/2 3^(1/3) Log[3^(1/3) + 3^(2/3) ((-1 + x)/(1 + x))^(1/3) + 3 ((-1 + x)/(1 + x))^(2/3)]
```

The pole at \(x = 2\) maps to \(u^3 = 1/3\). The rational integrator therefore
works over \(\mathbb{Q}(3^{1/3})\), and Rioboo's conversion turns each
complex-conjugate pair of logarithms into a real `ArcTan`.

### 4.3 Two roots of one ratio

```mathematica
In[17]:= F2 = Integrate[((x + 1)/(x - 1))^(1/2) + ((x + 1)/(x - 1))^(1/3), x, Method -> "LinearRatioRadicals"]
Out[17]= (2 ((1 + x)/(-1 + x))^(1/3))/(-1 + ((1 + x)/(-1 + x))^(1/6) - ((1 + x)/(-1 + x))^(1/3) + Sqrt[(1 + x)/(-1 + x)] - ((1 + x)/(-1 + x))^(2/3) + ((1 + x)/(-1 + x))^(5/6)) + (2 ArcTan[-1/Sqrt[3] + (2 ((1 + x)/(-1 + x))^(1/6))/Sqrt[3]])/Sqrt[3] - (2 ArcTan[1/Sqrt[3] + (2 ((1 + x)/(-1 + x))^(1/6))/Sqrt[3]])/Sqrt[3] - 5/3 Log[-1 + ((1 + x)/(-1 + x))^(1/6)] + 1/3 Log[1 + ((1 + x)/(-1 + x))^(1/6)] + 4/3 Log[1 - ((1 + x)/(-1 + x))^(1/6) + ((1 + x)/(-1 + x))^(1/3)] - 2/3 Log[1 + ((1 + x)/(-1 + x))^(1/6) + ((1 + x)/(-1 + x))^(1/3)]

In[18]:= PossibleZeroQ[D[F2, x] - ((x + 1)/(x - 1))^(1/2) - ((x + 1)/(x - 1))^(1/3)]
Out[18]= True
```

A square root and a cube root of the same ratio give \(n = 6\). The rationalised
denominator \(u^6 - 1\) factors into the four cyclotomic pieces that appear as the
four logarithms.

### 4.4 Symbolic coefficients

```mathematica
In[19]:= F3 = Integrate[Sqrt[(a x + b)/(c x + d)], x, Method -> "LinearRatioRadicals"]
Out[19]= -(b c Sqrt[(b + a x)/(d + c x)] - a d Sqrt[(b + a x)/(d + c x)])/(c (a - (c (b + a x))/(d + c x))) + (b ArcTanh[(Sqrt[c] Sqrt[(b + a x)/(d + c x)])/Sqrt[a]])/(Sqrt[a] Sqrt[c]) - (Sqrt[a] d ArcTanh[(Sqrt[c] Sqrt[(b + a x)/(d + c x)])/Sqrt[a]])/c^(3/2)

In[20]:= Simplify[D[F3, x] - Sqrt[(a x + b)/(c x + d)]]
Out[20]= 0
```

The determinant test passes because \(ad - bc\) is not identically zero
(`is_numeric_zero` on its canonical form). The answer is generic: it is meaningless
at \(c = 0\), which is a different stage's input anyway, and at \(ad = bc\).

### 4.5 Approximate coefficients

```mathematica
In[21]:= Integrate[1/Sqrt[(2.0 x + 1)/(x - 1)], x, Method -> "LinearRatioRadicals"]
Out[21]= (1.5 Sqrt[(1.0 + 2.0 x)/(-1.0 + x)])/(-2.0 + (1.0 + 2.0 x)/(-1.0 + x)) - 1.06066 ArcTanh[1.41421/Sqrt[(1.0 + 2.0 x)/(-1.0 + x)]]
```

`Integrate`'s inexact front end rationalises the coefficients before any method
runs, and numericalises the result afterwards. The stage itself only ever sees
exact input.

### 4.6 "Not elementary": outside the class

No integrand of the class is non-elementary (§1). The certificate belongs to the
nearest one outside it, the radical of `In[10]` times a logarithm. That lies in a
mixed algebraic–transcendental tower, which is
[Bronstein's](bronstein.md) domain:

```mathematica
In[22]:= Integrate`Bronstein[Sqrt[(x - 1)/(x + 1)] Log[x], x]
Out[22]= {"not elementary", "no algebraic part: the coefficient Risch DE D b + s b = c has no solution over the base"}

In[23]:= Integrate[Sqrt[(x - 1)/(x + 1)] Log[x], x]
Out[23]= Integrate[Sqrt[(-1 + x)/(1 + x)] Log[x], x]
```

In the Automatic cascade, `In[23]` stays unevaluated and `Integrate::nonelem` is
printed.

---

## 5. Interaction with neighbouring methods

**The package symbol and the cascade agree.**

```mathematica
In[24]:= Integrate`LinearRatioRadicals[Sqrt[(1 - x)/(1 + x)], x]
Out[24]= (2 Sqrt[(1 - x)/(1 + x)])/(1 + (1 - x)/(1 + x)) - 2 ArcTan[Sqrt[(1 - x)/(1 + x)]]

In[25]:= Integrate[Sqrt[(1 - x)/(1 + x)], x]
Out[25]= (2 Sqrt[(1 - x)/(1 + x)])/(1 + (1 - x)/(1 + x)) - 2 ArcTan[Sqrt[(1 - x)/(1 + x)]]
```

**QuadraticRadicals and the spelling of a square root.** For \(n = 2\),
\(\sqrt{(ax+b)/(cx+d)} = \sqrt{(ax+b)(cx+d)}/(cx+d)\) wherever \(cx + d > 0\). So the
same function can also be integrated as a quadratic radical. The cascade routes by
spelling:

```mathematica
In[26]:= Integrate[Sqrt[1 - x^2]/(1 + x), x]
Out[26]= Sqrt[1 - x^2] + ArcSin[x]
```

`In[26]` closes at stage 04 and `In[25]` at stage 05. The answers are different
functions on \(x < -1\), where the two integrands also differ. Neither stage
rewrites one spelling into the other, and that is deliberate.

**LinearRadicals is the case \(c = 0\).** The ratio stage refuses a constant
denominator (`In[6]`), and stage 03 runs first, so every plain linear radical is
claimed there (`In[7]`). The three scans are disjoint by construction:

| Stage | Base accepted | Refuses |
|---|---|---|
| 03 [`LinearRadicals`](linear-radicals.md) | polynomial, degree 1 | any non-polynomial base |
| 04 [`QuadraticRadicals`](quadratic-radicals.md) | polynomial, degree 2, square roots | a ratio (not a polynomial) |
| 05 `LinearRatioRadicals` | linear over linear, \(ad \ne bc\) | constant denominator |

**Trager.** Trager decides the same integrands with the general algorithm over
\(\mathbb{C}(x, r^{1/n})\), and the comparison shows why this stage runs first:

```mathematica
In[27]:= G = Integrate[((x - 1)/(x + 1))^(1/3)/x, x, Method -> "Trager"]; {LeafCount[Integrate[((x - 1)/(x + 1))^(1/3)/x, x]], LeafCount[G]}
Out[27]= {121, 1247}
```

Both are correct, but Trager's answer is ten times larger and takes about 0.5 s
against 3 ms. Trager earns its place on what the scan rejects. `In[9]`, with two
cube roots, goes to stage 08b, which handles the two radicals together:

```mathematica
In[28]:= H = Integrate[(x + 1)^(1/3) (x - 1)^(-1/3), x]; {LeafCount[H], PossibleZeroQ[D[H, x] - (x + 1)^(1/3) (x - 1)^(-1/3)]}
Out[28]= {806, True}
```

---

## 6. Scope and how it fits the cascade

**Pinning.** `Integrate[f, x, Method -> "LinearRatioRadicals"]`
(`METHOD_LINEAR_RATIO_RADICALS` in `src/calculus/integrate.c`) runs `lrr_core`
alone. `` Integrate`LinearRatioRadicals[f, x] `` is the same algorithm as a
`Protected` package symbol.

**Cascade stage.** The profile label is **05 LinearRatioRadicals**
(`IP_LINRATIORAD`), the last of the three rationalising stages. It comes after
03 LinearRadicals and 04 QuadraticRadicals and before 06 ChebychevAlgebraic and
08b Trager.

**Budgets and gates.** The stage has no budget or global of its own, and no
resumption mechanism. Its scan and `lrr_mobius_coeffs` are the gate. In the
Automatic cascade it runs under the outermost `TimeConstraint` (default 3 s); a
pinned call is unbounded.

**What it declines.**

- Two or more structurally different radical bases (`In[9]`).
- A base that is not linear over linear after `Cancel[Together[...]]` (`In[5]`), or
  that has a constant denominator (`In[6]`).
- A degenerate map (`In[8]`, or \(ad - bc = 0\)).
- A non-rational remainder after the radical rewrite (`In[10]`), or a sub-integral
  that does not close.

**Known limits.**

- The answer is left in terms of \(r^{1/n}\) with \(u^n\) written as \(r\), so it has
  nested ratios (`Out[15]`, `Out[17]`). The cascade's `intsimp_finalize` pass
  recombines only some of them.
- Symbolic answers are generic in the coefficients.
- Recognition is syntactic: a ratio radical split into a product of two radicals
  (`In[9]`) is not recognised. That is the right call for the branch, but it costs
  the cheap answer.

!!! note "A drifted example in the spec"
    `docs/spec/builtins/calculus.md` shows `Integrate[1/Sqrt[(x + 1)/(x - 1)], x]`
    ending in `- 2 ArcTanh[Sqrt[(1 + x)/(-1 + x)]]`. The current build gives
    `- 2 ArcTanh[1/Sqrt[(1 + x)/(-1 + x)]]`, the reciprocal-argument form chosen by
    `intsimp_finalize`. The two differ by a constant and have the same derivative.

---

Next: **[Chebyshev's binomial differentials](chebychev-algebraic.md)** · [All integration methods](index.md)
