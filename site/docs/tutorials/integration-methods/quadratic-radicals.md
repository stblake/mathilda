# Square roots of a quadratic: Euler's substitutions

`Method -> "QuadraticRadicals"` integrates a rational function of \(x\) and of
\(\sqrt{a x^2 + b x + c}\). The curve \(y^2 = a x^2 + b x + c\) is a conic, and a
conic can be parametrised by rational functions. So every such integral is
elementary, and the method is a closed-form generator with a parametrisation behind
it.

```mathematica
In[1]:= Integrate[1/((x + 2) Sqrt[1 - x^2]), x, Method -> "QuadraticRadicals"]
Out[1]= ArcTan[1/(Sqrt[3] Sqrt[1 - x^2]) + (2 x)/(Sqrt[3] Sqrt[1 - x^2])]/Sqrt[3]

In[2]:= Integrate[Sqrt[a x^2 + b x + c], x, Method -> "QuadraticRadicals"]
Out[2]= ((b + 2 a x) Sqrt[c + b x + a x^2])/(4 a) + ((-b^2 + 4 a c) Log[b + 2 a x + 2 Sqrt[a] Sqrt[c + b x + a x^2]])/(8 a^(3/2))
```

`In[1]` is real on \((-1, 1)\) and written with one arctangent, the form a table
would give. `In[2]` is the general formula with three symbolic coefficients,
collected over \(\sqrt{\text{rad}}\) and its logarithm.

Euler gave three substitutions that turn \(\int R(x, \sqrt{a x^2 + b x + c})\,dx\)
into the integral of a rational function. A program that only substitutes runs
into two problems. The answer is written in the new variable, so it comes out as a
logarithm of a rational function of \(\sqrt{\text{rad}} - \sqrt a\,x\) rather than
as `ArcSin` or `ArcTanh`. And two of the three substitutions bring in square roots
that are imaginary for some coefficients. Mathilda's implementation
(`src/calculus/integrate_quadrad.c`) therefore has **three tiers**: a one-line
`ArcSin` recogniser, a closed-form path built from the classical reduction
formulas, and only then one real-valued Euler substitution. It is stage 04 of the
Automatic cascade, between its siblings
[`"LinearRadicals"`](linear-radicals.md) and
[`"LinearRatioRadicals"`](linear-ratio-radicals.md), and well ahead of
[Trager](trager.md).

---

## 1. The mathematical idea

### A conic is a rational curve

Write \(\mathrm{rad} = a x^2 + b x + c\) with \(a \ne 0\) and
\(\Delta = b^2 - 4ac \ne 0\). The integrands in scope form the field
\(K = \mathbb{C}(x, y)\) with \(y^2 = \mathrm{rad}\), a conic of genus 0. Take any
point \(P\) of the conic and any line through it. The line meets the conic in one
further point, whose coordinates are rational functions of the line's slope \(u\).
So \(K = \mathbb{C}(u)\). Euler's three substitutions are three choices of \(P\):

| | Point \(P\) | Substitution | Real when |
|---|---|---|---|
| Euler I | at infinity, direction \(\sqrt a\) | \(y = \sqrt a\,x + u\) | \(a > 0\) |
| Euler II | \((0, \sqrt c)\) | \(y = x u + \sqrt c\) | \(c > 0\) |
| Euler III | \((\alpha, 0)\), \(\alpha\) a root of rad | \(y = (x - \alpha)\,u\) | \(\Delta > 0\) |

Solving each for \(x\) gives the rational parametrisation. For Euler I, squaring
\(y = \sqrt a\,x + u\) cancels \(a x^2\):

\[
x = \frac{u^2 - c}{b - 2\sqrt a\,u}, \qquad
dx = \frac{2\,(-\sqrt a\,u^2 + b u - \sqrt a\,c)}{(b - 2\sqrt a\,u)^2}\,du,
\qquad u = \sqrt{\mathrm{rad}} - \sqrt a\,x .
\]

For Euler III, write \(\mathrm{rad} = a(x-\alpha)(x-\beta)\). Dividing
\(y^2 = (x-\alpha)^2u^2\) by \(x - \alpha\) gives

\[
x = \frac{a\beta - \alpha u^2}{a - u^2}, \qquad
dx = \frac{2 u\, a\,(\beta - \alpha)}{(u^2 - a)^2}\,du,
\qquad u = \frac{\sqrt{\mathrm{rad}}}{x - \alpha}.
\]

### Which substitution is real

A real radicand exists somewhere on \(\mathbb{R}\) only if \(a > 0\) or
\(\Delta > 0\). If \(a < 0\) and \(\Delta < 0\), then \(\mathrm{rad} < 0\) for every
real \(x\). So Euler I and III between them cover every case with a real
integrand, and Euler II is never needed. (When \(a < 0\) a real radicand forces
real roots.) Mathilda does not implement Euler II.

### Elementarity and the closed forms

Since \(K = \mathbb{C}(u)\), the same argument as for
[linear radicals](linear-radicals.md#liouvilles-theorem-specialised) applies.
Liouville's form \(v_0 + \sum c_k \log v_k\) always exists, so **every** integrand
in the class has an elementary antiderivative. The method never certifies
non-elementarity, and its only partial-looking output is a `RootSum` log part from
the rational integrator.

The closed-form tier uses three classical identities instead of a substitution.
Each one differentiates back to its integrand exactly:

\[
I_0 = \int\!\frac{dx}{\sqrt{\mathrm{rad}}}
= \frac{1}{\sqrt a}\log\!\bigl(2ax + b + 2\sqrt a\,\sqrt{\mathrm{rad}}\bigr),
\]

\[
I_n = \int\!\frac{x^n\,dx}{\sqrt{\mathrm{rad}}}
= \frac{x^{n-1}\sqrt{\mathrm{rad}}}{n a}
- \frac{(2n-1)\,b}{2na}\,I_{n-1}
- \frac{(n-1)\,c}{na}\,I_{n-2},
\]

\[
J(p) = \int\!\frac{dx}{(x-p)\sqrt{\mathrm{rad}}}
= -\frac{1}{\sqrt A}\,\operatorname{artanh}\frac{2A + (2ap+b)(x-p)}{2\sqrt A\,\sqrt{\mathrm{rad}}},
\qquad A = \mathrm{rad}(p),
\]

with the `ArcTan` form \(\frac{1}{\sqrt{-A}}\arctan(\cdots)\) when \(A < 0\).

### References

1. L. Euler, *Institutiones calculi integralis*, vol. 1, St Petersburg, 1768,
   sect. I, ch. II: the three substitutions.
2. G. H. Hardy, *The Integration of Functions of a Single Variable*, 2nd ed.,
   Cambridge, 1916, §§ 14–15.
3. I. S. Gradshteyn, I. M. Ryzhik, *Table of Integrals, Series, and Products*,
   §§ 2.25–2.26: the reduction formulas \(I_n\) and \(J(p)\).
4. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005, ch. 2: the rational integrator that closes the Euler-substituted
   integrand.
5. B. M. Trager, *Integration of Algebraic Functions*, PhD thesis, MIT, 1984: the
   general algorithm, which this method anticipates in genus 0.

---

## 2. Recognition: `qr_scan`

`qr_core` requires `x` to be a symbol and the integrand to depend on it. `qr_scan`
then walks the tree and looks at every `Power[base, p/q]` with \(|q| > 1\) and an
\(x\)-dependent base:

1. If the base is a polynomial of degree 2 **after** `Expand`, the exponent must
   have denominator exactly 2, and every such base must be structurally equal to
   the first. Reading the degree after expansion matters. `1 - (c + k x)^2` once
   scored degree 0, and the later stages then spent 110 s failing on it.
2. A radical of any other degree (linear, cubic) is left in place. The rationality
   check in the next step rejects it.

The coefficients are read off the expanded radicand. The degenerate
`Sqrt[a x^2]` (\(b = c = 0\)) is refused outright. Then
`poly_subst_radical_to_gen` maps \(\mathrm{rad}^{p/2} \to y^p\), and the result
must be rational in \(\{x, y\}\). Each condition has a matching decline:

```mathematica
In[3]:= Integrate[(x^2 + 1)^(1/3), x, Method -> "QuadraticRadicals"]
Out[3]= Integrate[(1 + x^2)^(1/3), x, Method -> "QuadraticRadicals"]

In[4]:= Integrate[Sqrt[x^2 + 1] + Sqrt[x^2 + 2], x, Method -> "QuadraticRadicals"]
Out[4]= Integrate[Sqrt[1 + x^2] + Sqrt[2 + x^2], x, Method -> "QuadraticRadicals"]

In[5]:= Integrate[Sqrt[x] Sqrt[x + 1], x, Method -> "QuadraticRadicals"]
Out[5]= Integrate[Sqrt[x] Sqrt[1 + x], x, Method -> "QuadraticRadicals"]

In[6]:= Integrate[Sqrt[x^2 + 1] Log[x], x, Method -> "QuadraticRadicals"]
Out[6]= Integrate[Sqrt[1 + x^2] Log[x], x, Method -> "QuadraticRadicals"]

In[7]:= Integrate[1/Sqrt[4 x^2], x, Method -> "QuadraticRadicals"]
Out[7]= Integrate[1/(2 Sqrt[x^2]), x, Method -> "QuadraticRadicals"]
```

The cases are, in order: a cube root of a quadratic (the curve \(y^3 = x^2 + 1\) is
not a conic), two radicands, two *linear* radicals (see §7), a transcendental
factor, and the degenerate \(\sqrt{x^2}\).

---

## 3. Tier 1: the `ArcSin` recogniser

Before anything general, `qr_core` checks for the shape \(k/\sqrt{c - x^2}\): that
is \(a = -1\), \(b = 0\), and \(f \sqrt{\mathrm{rad}}\) free of \(x\). If it
matches, the answer is \(k \arcsin(x/\sqrt c)\). The general path would drive this
symbolic shape through Euler I and produce a complex logarithm. The recogniser is
deliberately narrow, so that nothing else is diverted.

```mathematica
In[8]:= Integrate[1/Sqrt[c - x^2], x, Method -> "QuadraticRadicals"]
Out[8]= ArcSin[x/Sqrt[c]]

In[9]:= Integrate[1/Sqrt[-x^2 - 1], x, Method -> "QuadraticRadicals"]
Out[9]= -I ArcSinh[x]
```

The recogniser does not test the sign of \(c\), and it does not need to:
\(\arcsin(x/\sqrt c)\) differentiates to \(1/\sqrt{c - x^2}\) for every \(c\). With
\(c = -1\) it evaluates to \(-i\,\mathrm{arsinh}\,x\), which is the correct
antiderivative of \(1/\sqrt{-1-x^2} = -i/\sqrt{1+x^2}\).

---

## 4. Tier 2: closed forms, `qr_direct`

The second tier never substitutes. It splits the integrand algebraically and
assembles the answer from \(I_0\), \(I_n\) and \(J(p)\).

### Splitting off the radical: `qr_split`

With \(y = \sqrt{\mathrm{rad}}\), the integrand is \(N(x,y)/D(x,y)\). `qr_fold_y`
folds even and odd powers of \(y\) (\(y^2 \to \mathrm{rad}\)), giving
\(N = n_0 + n_1 y\) and \(D = d_0 + d_1 y\). Multiplying by the conjugate
\(d_0 - d_1 y\) gives

\[
f = E(x) + \frac{H(x)}{\sqrt{\mathrm{rad}}}, \qquad
E = \frac{n_0 d_0 - \mathrm{rad}\,n_1 d_1}{d_0^2 - \mathrm{rad}\,d_1^2}, \qquad
H = \frac{\mathrm{rad}\,(n_1 d_0 - n_0 d_1)}{d_0^2 - \mathrm{rad}\,d_1^2},
\]

with \(E, H\) rational in \(x\). \(E\) goes to the full `Integrate` as a rational
function. \(H\) is put through `Apart`, and each partial-fraction term is
classified as follows:

- a polynomial term \(q_n x^n\) contributes \(q_n I_n\) (`qr_In`, the recurrence
  above, bottoming out in `qr_I0`);
- a simple pole \(\kappa/(x - p)\) contributes \(\kappa\,J(p)\) (`qr_Jp`);
- anything else (a double pole, an irreducible quadratic denominator) makes the
  tier decline, and the Euler tier takes over.

### The form of \(I_0\)

`qr_I0` picks a form by the sign of \(a\) and of \(4ac - b^2\). The pretty forms are
used only when \(\sqrt{|4ac - b^2|}\) is rational, so that the derivative cancels
without a stray radical that `Simplify` cannot take apart:

| Condition | \(I_0\) |
|---|---|
| \(a > 0\), \(4ac - b^2 > 0\) a perfect square | \(\frac{1}{\sqrt a}\operatorname{arsinh}\frac{2ax+b}{\sqrt{4ac-b^2}}\) |
| \(a < 0\), \(b^2 - 4ac > 0\) a perfect square | \(-\frac{1}{\sqrt{-a}}\arcsin\frac{2ax+b}{\sqrt{b^2-4ac}}\) |
| \(a < 0\), sign of \(\Delta\) unknown | \(-\frac{1}{\sqrt{-a}}\arctan\frac{2ax+b}{2\sqrt{-a}\sqrt{\mathrm{rad}}}\) |
| otherwise | \(\frac{1}{\sqrt a}\log(2ax+b+2\sqrt a\sqrt{\mathrm{rad}})\) |

```mathematica
In[10]:= Integrate[1/Sqrt[x^2 + 1], x, Method -> "QuadraticRadicals"]
Out[10]= ArcSinh[x]

In[11]:= Integrate[1/Sqrt[x^2 + 2], x, Method -> "QuadraticRadicals"]
Out[11]= Log[2 x + 2 Sqrt[2 + x^2]]

In[12]:= Integrate[1/Sqrt[2 + x - x^2], x, Method -> "QuadraticRadicals"]
Out[12]= -ArcSin[1/3 (1 - 2 x)]
```

`In[10]` has \(4ac - b^2 = 4\), a square, so it gets `ArcSinh`. `In[11]` has
\(4ac - b^2 = 8\), not a square, so it gets the `Log` form. That differs from
`ArcSinh[x/Sqrt[2]]` only by the constant \(\log(2\sqrt2)\). `In[12]` has
\(a = -1\) and \(\Delta = 9\), so it gets `ArcSin`.

### The recurrence and the poles

```mathematica
In[13]:= Integrate[x^3/Sqrt[x^2 + 2 x + 5], x, Method -> "QuadraticRadicals"]
Out[13]= 1/3 x^2 Sqrt[5 + 2 x + x^2] - 5/3 (1/2 x Sqrt[5 + 2 x + x^2] - 3/2 (Sqrt[5 + 2 x + x^2] - ArcSinh[1/2 + 1/2 x]) - 5/2 ArcSinh[1/2 + 1/2 x]) - 10/3 (Sqrt[5 + 2 x + x^2] - ArcSinh[1/2 + 1/2 x])

In[14]:= Integrate[1/(x Sqrt[x^2 + x + 1]), x, Method -> "QuadraticRadicals"]
Out[14]= -ArcTanh[1/Sqrt[1 + x + x^2] + x/(2 Sqrt[1 + x + x^2])]

In[15]:= Integrate[1/((x - p) Sqrt[x^2 + 1]), x, Method -> "QuadraticRadicals"]
Out[15]= -ArcTanh[1/(Sqrt[1 + p^2] Sqrt[1 + x^2]) + (p x)/(Sqrt[1 + p^2] Sqrt[1 + x^2])]/Sqrt[1 + p^2]
```

`Out[13]` is the recurrence \(I_3 \to I_2 \to I_1 \to I_0\) written out as it was
built. With numeric coefficients the tier does not collect it (see §9). `In[14]` is
\(J(0)\) with \(A = 1 > 0\). `In[1]` above was \(J(-2)\) on \(1 - x^2\):
\(A = -3 < 0\), so it got the `ArcTan` form. In `In[15]` the sign of
\(A = 1 + p^2\) is symbolic. `qr_sign_probe` substitutes small rationals for the
parameters and takes the sign of `N[...]`. The choice between `ArcTanh` and
`ArcTan` is cosmetic, since both forms differentiate to the same integrand, so a
wrong guess costs nothing. If \(A\) is identically zero (a pole on a branch point),
the tier declines.

### Mixed rational and radical parts

```mathematica
In[16]:= Integrate[1/(x + Sqrt[x^2 - x + 1]), x, Method -> "QuadraticRadicals"]
Out[16]= x - Sqrt[1 - x + x^2] + ArcTanh[1/(2 Sqrt[1 - x + x^2]) + x/(2 Sqrt[1 - x + x^2])] + Log[-1 + x] - 1/2 Log[-1 + 2 x + 2 Sqrt[1 - x + x^2]]

In[17]:= Integrate[(k x + c)/Sqrt[1 - (k x + c)^2], x, Method -> "QuadraticRadicals"]
Out[17]= -Sqrt[1 - (c + k x)^2]/k
```

In `In[16]` the conjugate gives \(E = x/(x-1)\) (hence \(x + \log(x-1)\)) and
\(H/\sqrt{\mathrm{rad}}\) with a pole at \(x = 1\). With a symbolic leading
coefficient (`In[2]`, `In[17]`), `qr_tidy_closed_form` collects the result over
\(\sqrt{\mathrm{rad}}\) and its `Log` terms with `Collect[..., Together]`, so a
cancelled \(I_0\) vanishes. `In[17]` used to fall through to the Euler tier, whose
answer a *second* quadrature in DSolve could not close. The environment variable
`MATHILDA_QR_SYMBOLIC_EULER` restores the old decline for A/B testing.

---

## 5. Tier 3: one real Euler substitution

If `qr_direct` declines, `qr_core` chooses **exactly one** substitution:

- \(a > 0\): Euler I (`qr_euler1`);
- \(a < 0\) and \(\Delta > 0\) (`qr_disc_sign`): Euler III (`qr_euler3`), with
  \(\alpha = (-b - \sqrt\Delta)/(2a)\);
- \(a\) symbolic (`has_variables`): Euler I, best effort;
- otherwise (\(a < 0\), \(\Delta \le 0\) or of unknown sign): **decline**.

The rationalised integrand \(f\,dx\) with \(y \to y(u)\), \(x \to X(u)\) goes
through `Cancel[Together[...]]` and the full `Integrate` in \(u\). Then
\(u \to U(x)\) is substituted back. As with
[`"LinearRadicals"`](linear-radicals.md#4-correct-by-construction), there is no
differentiate-back check, because the substitution is a birational map.

```mathematica
In[18]:= Integrate[1/(1 + Sqrt[x^2 + 1]), x, Method -> "QuadraticRadicals"]
Out[18]= -2/(1 - x + Sqrt[1 + x^2]) - Log[-x + Sqrt[1 + x^2]]

In[19]:= Integrate[1/(1 + Sqrt[1 - x^2]), x, Method -> "QuadraticRadicals"]
Out[19]= -2/(-1 + Sqrt[1 - x^2]/(-1 + x)) - 2 ArcTan[Sqrt[1 - x^2]/(-1 + x)]
```

In both, the conjugate split leaves \(H\) with a double pole at \(x = 0\), so
tier 2 declines. `In[18]` is Euler I, and the answer is visibly a function of
\(u = \sqrt{1+x^2} - x\). `In[19]` is Euler III with \(\alpha = 1\), and
\(u = \sqrt{1-x^2}/(x - 1)\).

A double pole in \(I_n\)-type integrands gives a correct answer that can differ
from the textbook one by a constant:

```mathematica
In[20]:= F1 = Integrate[(x^2 + 1)^(-3/2), x, Method -> "QuadraticRadicals"]
Out[20]= 1/(1 + x^2 - x Sqrt[1 + x^2])

In[21]:= Simplify[F1 - x/Sqrt[x^2 + 1]]
Out[21]= 1
```

### The opaque square root

When \(\sqrt a\) is not rational, either because \(a\) is symbolic or because it is
a non-square number, Euler I does not use `Sqrt[a]` in the substitution. It uses a
fresh symbol `` Integrate`QuadraticRadicals`s$k `` instead, and replaces it at the
end by `Sqrt[a]` (numeric case) or by `PowerExpand[Sqrt[Factor[a]]]` (symbolic
case). The \(u\)-integral is exact for every value of the symbol, so this is
exact. It is also necessary. Left as `Sqrt[a]`, the integrand mixes
`Sqrt[a^2]`, `(a^2)^(3/2)` and `a^3`, which the rational integrator treats as
unrelated. The Hermite gcd then misses a repeated factor, and the log part drops a
term or divides by zero. Before the change, `Sqrt[(a x + c)^2 - 1]` silently lost
its `Log`, and `(5/6 + 7 x/4 + 3 x^2/8)^(-5/2)` came out `Indeterminate`.

```mathematica
In[22]:= Integrate[1/(1 + Sqrt[3 x^2 + 1]), x, Method -> "QuadraticRadicals"]
Out[22]= 2/(-Sqrt[3] + 3 x - Sqrt[3] Sqrt[1 + 3 x^2]) - Log[-Sqrt[3] x + Sqrt[1 + 3 x^2]]/Sqrt[3]

In[23]:= F2 = Integrate[1/(x + Sqrt[a x^2 + 1]), x, Method -> "QuadraticRadicals"]
Out[23]= Log[-Sqrt[a] x + Sqrt[1 + a x^2]]/(-1 - Sqrt[a]) - (2 Log[1 + Sqrt[a] - (-Sqrt[a] x + Sqrt[1 + a x^2])^2 + Sqrt[a] (-Sqrt[a] x + Sqrt[1 + a x^2])^2])/((1 + Sqrt[a]) (-2 + 2 Sqrt[a]))

In[24]:= Simplify[D[F2, x] - 1/(x + Sqrt[a x^2 + 1])]
Out[24]= 0
```

`Out[23]` is generic in \(a\). It is undefined at \(a = 1\), where
\(x + \sqrt{x^2+1}\) has a simpler antiderivative.

### The decline

```mathematica
In[25]:= Integrate[1/(1 + Sqrt[-x^2 - 1]), x, Method -> "QuadraticRadicals"]
Out[25]= Integrate[1/(1 + Sqrt[-1 - x^2]), x, Method -> "QuadraticRadicals"]
```

Here \(a = -1\) and \(\Delta = -4\). The radicand is negative on the whole real
line, tier 2 declines on the double pole, and no real Euler substitution exists.
The integral is still elementary. §7 shows Trager answering it.

---

## 6. Worked examples, graded

```mathematica
In[26]:= Integrate[1/(x Sqrt[x^2 + 1]), x, Method -> "QuadraticRadicals"]
Out[26]= -ArcTanh[1/Sqrt[1 + x^2]]

In[27]:= Integrate[Sqrt[x^2 + 1]/(x^2 + 3), x, Method -> "QuadraticRadicals"]
Out[27]= -Sqrt[2/3] ArcTanh[(2 Sqrt[6])/(5 + (-x + Sqrt[1 + x^2])^2)] - Log[-x + Sqrt[1 + x^2]]

In[28]:= F3 = Integrate[x/Sqrt[-x^2 + 2 x - 5], x, Method -> "QuadraticRadicals"]
Out[28]= -Sqrt[-5 + 2 x - x^2] - I Log[2 - 2 x + (2*I) Sqrt[-5 + 2 x - x^2]]

In[29]:= Simplify[D[F3, x] - x/Sqrt[-x^2 + 2 x - 5]]
Out[29]= 0
```

- **Easy.** `In[26]` is a single \(J(0)\) with \(A = 1\). The formula's argument
  \(2A/(2\sqrt{\mathrm{rad}}) = 1/\sqrt{1+x^2}\) lies in \((0, 1]\), so the
  answer is real for every \(x \ne 0\).
- **Medium.** `In[27]` has \(H = (x^2+1)/(x^2+3)\), an irreducible quadratic
  denominator. Tier 2 declines and Euler I closes it. The answer is in
  \(u = \sqrt{1+x^2} - x\).
- **Complex.** `In[28]` has a radicand that is negative everywhere, but the
  integrand is a polynomial over \(\sqrt{\mathrm{rad}}\), so tier 2 applies. The
  `Log` form of \(I_0\) with \(\sqrt a = i\) gives a complex antiderivative, which
  `In[29]` verifies.

**"Not elementary".** No integrand in the class is non-elementary (§1). The
certificate belongs to the first integrand outside it, a cubic radicand, which
takes the curve to genus 1:

```mathematica
In[30]:= Integrate[1/Sqrt[x^3 + 1], x, Method -> "QuadraticRadicals"]
Out[30]= Integrate[1/Sqrt[1 + x^3], x, Method -> "QuadraticRadicals"]

In[31]:= Integrate`Trager[1/Sqrt[x^3 + 1], x]
Out[31]= {"not elementary", "the Hermite remainder is a nonzero holomorphic differential (no residues)"}
```

---

## 7. Interaction with neighbouring methods

**Trager decides the same class, in general.** Trager's algorithm works over
\(\mathbb{C}(x, y)\) with \(y^n = r(x)\) for any \(r\), and needs no real
substitution. So it closes the integrand tier 3 declined in `In[25]`:

```mathematica
In[32]:= F4 = Integrate[1/(1 + Sqrt[-x^2 - 1]), x]; {LeafCount[F4], PossibleZeroQ[D[F4, x] - 1/(1 + Sqrt[-x^2 - 1])]}
Out[32]= {412, True}
```

The Automatic cascade answers at stage 08b Trager, with a log part over a quartic
`Root`. It is correct, but at 412 leaves it is far from a hand answer. Where both
methods apply, either may give the tidier answer:

```mathematica
In[33]:= Integrate[1/((x^2 + 1) Sqrt[x^2 + 2]), x, Method -> "Trager"]
Out[33]= 1/2 ArcTan[x Sqrt[2 + x^2]]

In[34]:= Integrate[1/(x^2 Sqrt[x^2 + 1]), x]
Out[34]= 1/(x^2 - x Sqrt[1 + x^2])

In[35]:= Integrate[1/(x^2 Sqrt[x^2 + 1]), x, Method -> "Trager"]
Out[35]= -Sqrt[1 + x^2]/x
```

For `In[33]` this method's Euler I answer is a difference of two arctangents of
\(u\) (try it). For `In[34]` it gives \(-1 - \sqrt{1+x^2}/x\), which is correct
and constant-shifted. Trager writes its logands in \(x\) and \(y\) directly and
often lands on the shorter form, but it costs more: 5 to 20 times as much on these
two, and far more on higher roots (see the
[linear-radicals comparison](linear-radicals.md#6-interaction-with-neighbouring-methods)). The cascade
runs this stage first and keeps the first answer.

**The siblings partition the radicals by syntax.** On \((-1, 1)\),
\(\sqrt{1-x^2}/(1+x) = \sqrt{(1-x)/(1+x)}\), but the two spellings go to different
stages:

```mathematica
In[36]:= Integrate[Sqrt[1 - x^2]/(1 + x), x]
Out[36]= Sqrt[1 - x^2] + ArcSin[x]

In[37]:= Integrate[Sqrt[(1 - x)/(1 + x)], x]
Out[37]= (2 Sqrt[(1 - x)/(1 + x)])/(1 + (1 - x)/(1 + x)) - 2 ArcTan[Sqrt[(1 - x)/(1 + x)]]
```

`In[36]` closes here, at stage 04, by tier 2. `In[37]` has a non-polynomial
radicand, so this scan ignores it and stage 05
[`"LinearRatioRadicals"`](linear-ratio-radicals.md) closes it. Neither stage
rewrites one spelling into the other, and they should not. The identity fails for
\(x < -1\), where \(1 + x < 0\).

| Stage | Radicand | Rationalising map |
|---|---|---|
| 03 [`LinearRadicals`](linear-radicals.md) | \(a x + b\), any root | \(u = (ax+b)^{1/n}\) |
| 04 `QuadraticRadicals` | \(a x^2 + b x + c\), square root | closed forms, Euler I / III |
| 05 [`LinearRatioRadicals`](linear-ratio-radicals.md) | \((ax+b)/(cx+d)\), any root | \(u = r^{1/n}\), Möbius inverse |
| 06 `ChebychevAlgebraic` | \(x^p (a x^r + b)^q\) | Chebyshev's three cases |
| 08b [`Trager`](trager.md) | any \(r(x)^{1/n}\) | none: divisors on the curve |

`In[5]`, \(\sqrt x\sqrt{x+1}\), is a conic in disguise (\(y^2 = x^2 + x\) after
combining), but it is spelled with two linear radicals, so it is closed by
`ChebychevAlgebraic` as a binomial differential. Genus-1 radicands
(\(\sqrt{\text{cubic}}\), \(\sqrt{\text{quartic}}\)) go to Trager, and the
pseudo-elliptic ones also to [`GeneralisedGoursat`](generalised-goursat.md)
(stage 17).

---

## 8. Scope and how it fits the cascade

**Pinning.** `Integrate[f, x, Method -> "QuadraticRadicals"]`
(`METHOD_QUADRATIC_RADICALS`) runs `qr_core` alone. The package symbol
`` Integrate`QuadraticRadicals[f, x] `` is the same algorithm, and is `Protected`.
Every example on this page that closes when pinned closes identically at stage 04
in the Automatic cascade.

**Cascade stage.** The profile label is **04 QuadraticRadicals** (`IP_QUADRAD`). It
runs after 03 LinearRadicals and before 05 LinearRatioRadicals,
06 ChebychevAlgebraic and 08b Trager. `MATHILDA_INTEGRATE_PROFILE=1` shows it.

**Budgets and gates.** There is no stage budget and no global switch except
`MATHILDA_QR_SYMBOLIC_EULER` (A/B only). The scan is the gate. In the cascade the
stage lives under the outermost `TimeConstraint` (default 3 s), which bounds its
recursive sub-integrals. There is no resumption mechanism. A pinned call is
unbounded. Recursion is capped by `QR_MAX_DEPTH = 8`.

**What it declines.**

- A non-square root of a quadratic, two different quadratic radicands, a linear or
  higher-degree radical, a transcendental factor.
- \(\sqrt{a x^2}\) with \(b = c = 0\).
- \(a < 0\) with \(\Delta \le 0\) or of unknown sign, when tier 2 cannot decompose
  the integrand (`In[25]`, and \(1/(1 + \sqrt{c - x^2})\) with symbolic \(c\)).
- A sub-integral that does not close.

**Known limits.**

- Tier 2 output with numeric coefficients is not collected (`Out[13]`).
- Euler-tier answers are written in \(u\) and can differ from the textbook form by
  a constant (`Out[20]`).
- Symbolic answers are generic in the parameters (`Out[23]` at \(a = 1\)).
- Euler II is not implemented. This loses nothing on real integrands (§1).

!!! note "Header and code disagree on the order"
    `integrate_quadrad.h` describes only the Euler substitution. The code runs the
    `ArcSin` recogniser and the closed-form tier `qr_direct` first, and reaches an
    Euler substitution only when both decline. The docstring of
    `` Integrate`QuadraticRadicals `` describes the code correctly.

---

Next: **[Radicals of a Möbius ratio](linear-ratio-radicals.md)** · [All integration methods](index.md)
