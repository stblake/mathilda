# Trager's algorithm for algebraic functions

`Method -> "Trager"` is Mathilda's implementation of **Trager's algorithm** for
integrating algebraic functions over a simple radical extension. Given a rational
function of \(x\) and one radical \(r(x)^{1/n}\), it either returns an elementary
antiderivative or **proves that none exists**.

```mathematica
In[1]:= Integrate[1/Sqrt[x^2 + 1], x, Method -> "Trager"]
Out[1]= Log[x + Sqrt[1 + x^2]]

In[2]:= Integrate[(1 + x^4)^(-1/4), x, Method -> "Trager"]
Out[2]= 1/4 ArcTan[-(2 x^3 (1 + x^4)^(1/4))/(1 + 2 x^4 - 2 x^2 Sqrt[1 + x^4]) + (2 x (1 + x^4)^(3/4))/(1 + 2 x^4 - 2 x^2 Sqrt[1 + x^4])] + 1/4 Log[1 + 2 x^4 + 2 x^3 (1 + x^4)^(1/4) + 2 x^2 Sqrt[1 + x^4] + 2 x (1 + x^4)^(3/4)]
```

The first answer is the textbook one. The second is not. The radical
\(y = (1+x^4)^{1/4}\) lives on the curve \(y^4 = x^4 + 1\), which has genus 3. A
curve of positive genus cannot be parametrised by rational functions, so no
substitution reduces the integrand to a rational one. The logarithm exists because
a certain point on the curve's Jacobian has finite order, and the coefficients
\(\tfrac14\) are the trace of that fact.

Before Trager, algebraic integration had two kinds of tool. Classical
substitutions (Euler's for \(\sqrt{ax^2+bx+c}\), Chebyshev's for binomial
differentials) cover genus 0 and a few special shapes. Risch's 1970 outline showed
the problem is decidable but gave no practical way to decide it. Trager's 1984
thesis gave the first complete algorithm. It turns the question "is there a
logarithmic part?" into a computation with divisors and ideals, and settles the
one hard step, whether a divisor has finite order, by reduction modulo primes.
Mathilda implements it in its own language, in `src/internal/trager/`, with one
file per stage of the thesis.

---

## 1. The mathematical idea

### The curve and its function field

Write the radical as \(y = r(x)^{1/n}\). After clearing the denominator of the
radicand, \(\hat y = q\,y\) satisfies \(\hat y^{\,n} = g(x)\) with \(g \in
\mathbb{Q}[x]\). The integrand is an element of the function field

\[
K = \mathbb{Q}(x)[\hat y]/(\hat y^{\,n} - g),
\qquad f = \sum_{i=0}^{n-1} a_i(x)\,\hat y^{\,i},
\]

the field of rational functions on the plane curve \(\hat y^{\,n} = g(x)\). This
curve is the arena. Its points over a value \(x_0\) are the \(n\) choices of the
radical, so \(x\) is an \(n\)-sheeted covering of the line, branched where \(g\)
vanishes and possibly at infinity.

### Liouville's theorem on a curve

Liouville's theorem specialises cleanly. If \(\int f\,dx\) is elementary, then

\[
\int f\,dx = v_0 + \sum_{k} c_k \log v_k,
\qquad v_k \in \bar K,\; c_k \in \bar{\mathbb{Q}}.
\]

No new radicals appear: the algebraic part \(v_0\) lives in the same function
field, and the logarithms are of functions on the same curve, possibly with
algebraic-number coefficients.

### Residues, divisors and principality

Take the differential \(\omega = f\,dx\) after the algebraic part has been removed,
so that it has only simple poles. At each place \(P\) of the curve it has a residue
\(\operatorname{res}_P \omega\). If \(\omega = \sum c_k\, dv_k/v_k\), then

\[
\operatorname{res}_P \omega = \sum_k c_k \operatorname{ord}_P(v_k).
\]

So the residues determine the logarithms' zeros and poles. Pick a \(\mathbb{Q}\)-basis
\(\beta_1,\dots,\beta_s\) of the span of the residues and write each residue as an
integer combination \(\alpha_P = \sum_j b_{Pj}\beta_j\). For each \(j\) the formal
sum of points

\[
\delta_j = \sum_P b_{Pj}\, P
\]

is a **divisor** of degree 0. The logarithm \(\log v\) has divisor
\(\operatorname{div}(v)\), the zeros of \(v\) minus its poles. The integral is
elementary only if each \(\delta_j\) is, up to a multiple, the divisor of a function:

\[
N_j\,\delta_j = \operatorname{div}(u_j) \text{ for some } N_j \ge 1
\quad\Longrightarrow\quad
\omega - \sum_j \frac{\beta_j}{N_j}\,\frac{du_j}{u_j} \text{ has no residues.}
\]

A differential with no residues and only simple poles has no poles at all. It is
*holomorphic*. The integral is elementary exactly when that holomorphic difference
is zero ([T] p.71).

### Torsion, the hard step

A divisor that is the divisor of a function is called **principal**. On the line
(genus 0) every degree-0 divisor is principal: \(P - Q\) is the divisor of
\((x - P)/(x - Q)\). On a curve of genus \(g > 0\) this fails. The degree-0 divisors
modulo the principal ones form a group, the **Jacobian** of the curve. A degree-0
divisor \(\delta\) is a point of that group, and the question "is some \(N\delta\)
principal?" is the question "**does the point \(\delta\) have finite order?**"

That is the whole difference between an elementary integral and an elliptic one.
For \(1/\sqrt{x^3+1}\) the point has infinite order, and the integral is a genuine
elliptic integral. For a *pseudo-elliptic* integrand on the same kind of curve the
point is torsion, and the logand is the function whose divisor is \(N\delta\).

Trager decides finiteness by reduction modulo primes. Over \(\mathbb{F}_p\) the
Jacobian is a finite group, of order at most \((1+\sqrt p)^{2g}\) (Weil). The
order \(o_p\) of the reduced point can therefore be found by search. Reduction is
injective on torsion of order prime to \(p\). So, with two good primes \(p\) and
\(q\):

- if the parts of \(o_p\) and \(o_q\) prime to \(pq\) differ, \(\delta\) has
  infinite order, and the integral is **not elementary**;
- otherwise exactly one order \(N\) is possible, and one principality test over the
  residue field decides.

### References

1. B. M. Trager, *Integration of Algebraic Functions*, Ph.D. thesis, MIT, 1984. The
   page numbers in the code are the printed ones. A copy is at the repository root.
2. M. Bronstein, *Symbolic Integration Tutorial*, ISSAC 1998, §2.1–2.5.
3. M. Kauers, *Integration of algebraic functions: a simple heuristic for finding
   the logarithmic part*, ISSAC 2008.
4. R. H. Risch, *The solution of the problem of integration in finite terms*,
   Bulletin of the AMS **76** (1970), 605–608.
5. J. H. Davenport, *On the Integration of Algebraic Functions*, Lecture Notes in
   Computer Science 102, Springer, 1981.
6. P. L. Chebyshev, *Sur l'intégration des différentielles irrationnelles*,
   J. Math. Pures Appl. **18** (1853), 87–111.

---

## 2. Validation and the canonical form

`Trager`TragerIntegrate[f, x, method]` (in `Pipeline.m`) is the entry point.
`Integrate[..., Method -> "Trager"]` reaches it through the method symbol
`Integrate`Trager` in `src/calculus/integrate.c`, which loads `trager/Trager.m` on
first use.

`detectRadical` (`Validate.m`) finds the single radicand. Powers of one radicand are
merged: \(\sqrt x\) and \(x^{1/3}\) are both powers of \(x^{1/6}\).
`canonicalForm` then writes \(f = \sum a_i\,\hat y^{\,i}\) by reducing modulo
\(\hat y^{\,n} - g\) and inverting the denominator in the power basis
(`powerBasisInverse`). This is an exact identity in the field, and no branch of the
radical is chosen.

The constant field may be \(\mathbb{Q}\), \(\mathbb{Q}(i)\), a number field generated
by radicals of rationals, or a field of parameters \(\mathbb{Q}(a,b,\dots)\):

```mathematica
In[3]:= Integrate[Sqrt[2] x/Sqrt[x^2 + 1], x, Method -> "Trager"]
Out[3]= Sqrt[2] Sqrt[1 + x^2]
```

Before canonicalising, `tragerIntegrateBody` tries two exact rewrites:

- **`xPowerReduce`.** When \(f = x^{k-1} g(x^k)\) syntactically, for \(k\) from 6
  down to 2, it integrates \(g(u)\) and returns \(G(x^k)/k\). This lowers the
  radical's degree. The answer is kept only if `antiderivativeQ` confirms it.
- **`KummerSplit`** (from `mixed/KummerRadicals.m`). When the integrand has two or
  more radicands, it is split into pieces \(g\,M\) with \(M\) a monomial in the
  radicals. Each piece goes through one radical. A piece alone in its Kummer class
  that is proven non-elementary certifies the whole integrand.

```mathematica
In[4]:= Integrate[x^2/Sqrt[x^6 + 1], x, Method -> "Trager"]
Out[4]= 1/3 Log[x^3 + Sqrt[1 + x^6]]
```

Here \(x^2/\sqrt{x^6+1} = x^2\,g(x^3)\) with \(g(u) = 1/\sqrt{u^2+1}\), a genus-0
integral in \(u\).

Anything outside one simple radical over the constant field is rejected with a
reason. The method symbol returns a list, which `Integrate` reports as
`Integrate::incomplete` and leaves unevaluated:

```mathematica
In[5]:= Integrate`Trager[Sqrt[x] Sin[x], x]
Out[5]= {"implementation incomplete", "transcendental function in the integrand (outside Trager's class; Method -> \"Bronstein\" takes Log/Exp towers)"}

In[6]:= Integrate`Trager[1/(Sqrt[x] + Sqrt[x + 1]), x]
Out[6]= {"implementation incomplete", "more than one radicand (a radical compositum)"}
```

The second has two radicands *in a denominator*, which `KummerSplit` does not
accept. Without the rationalisation \(\sqrt{x+1} - \sqrt x\) done first, it
declines.

---

## 3. Components and their curves

The \(\hat y^{\,i}\) components are integrated separately. For a simple radical,
\(f = \sum a_i \hat y^{\,i}\) is elementary if and only if every \(a_i \hat
y^{\,i}\,dx\) is ([T] Appendix A). The term \(a_0\) is a rational function and goes
to the rational integrator (`rationalIntegral`).

For \(i \ge 1\), `componentCurve` (`Reduce.m`) finds the curve the component really
lives on. With \(g = c\prod p_j^{e_j}\), write \(i e_j = n q_j + r_j\). Then
\(Y = \hat y^{\,i}/\prod p_j^{q_j}\) satisfies \(Y^n = c^i \prod p_j^{r_j}\), every
exponent below \(n\). If \(d = \gcd(n, r_1, \dots)\) exceeds 1, the binomial is
reducible, and the component is moved to the curve \(Y^{n/d} = \prod
p_j^{r_j/d}\). The result is a curve \(Y^m = G\) that is absolutely irreducible
(`reducedCurveQ`).

`curveGenus` (`Genus.m`) computes the genus by Riemann–Hurwitz: a root of \(G\) of
multiplicity \(e\) is a branch point with \(\gcd(m,e)\) places above it, and
infinity behaves like a root of multiplicity \(\deg G\). For the curves of
`In[13]` and `In[2]`:

```mathematica
In[7]:= Trager`Private`curveGenus[2, 1 - x^3, x]
Out[7]= 1

In[8]:= Trager`Private`curveGenus[4, x^4 + 1, x]
Out[8]= 3
```

The genus mainly decides which construction the log part tries first (§6). The
algorithm is the same in every genus.

The integral basis needs no general algorithm. For \(Y^m = G\) it is
\(w_i = Y^i/d_i\) with \(d_i = \prod p_j^{\lfloor i e_j/m\rfloor}\) (`Basis.m`). The
basis is diagonal for \(d/dx\), since \(w_i' = s_i w_i\) with \(s_i\) rational, and
it is normal at infinity.

---

## 4. Hermite reduction and the first two certificates

### Shift

`integrateComponent` (`Pipeline.m`) first checks whether the differential has a
pole at infinity (`regularAtInfinityQ`, `Shift.m`). If it does, `shiftCurve` moves
infinity to a finite point by \(x = a + 1/z\). The point \(a\) is the first of
\(0, 1, -1, 2, \dots\) where \(G\) and the denominator do not vanish. The new curve
has the same genus.

### Hermite reduction

`hermiteReduce` (`Hermite.m`) removes the multiple poles. While the common
denominator has a squarefree factor \(V\) of multiplicity \(j \ge 2\), it solves for
\(B_i\) with \(\deg B_i < \deg V\) such that \(f - \bigl(\sum_i B_i w_i / V^{j-1}\bigr)'\)
has \(V\) to a lower power. Because the basis is diagonal, the congruence of [T]
eq. (11) decouples into one congruence per coordinate:

\[
A_i \equiv B_i\, U\,\bigl(V s_i - (j-1)V'\bigr) \pmod V .
\]

Each step lowers the largest multiplicity, so the loop ends. Its iteration count is
bounded by an invariant read from the input, not by a cap. When the remainder is
zero the answer is entirely algebraic:

```mathematica
In[9]:= Integrate[1/(x^2 + 1)^(3/2), x, Method -> "Trager"]
Out[9]= x/Sqrt[1 + x^2]

In[10]:= Integrate[x^2/(1 - x^3)^(3/2), x, Method -> "Trager"]
Out[10]= -(2 Sqrt[1 - x^3])/(3 (-1 + x^3))
```

### Two certificates of non-elementarity

What is left after Hermite reduction is a remainder \(r = (N/E)\,Y\,dx\) with \(E\)
squarefree. Two cheap tests on it are already proofs.

**A pole at infinity survives.** Once the differential is regular at infinity
(after the shift, if one was needed), Hermite reduction on a basis normal at
infinity is complete ([T] Ch 4 §3, Theorem 1). If the integral were elementary,
the remainder would then be regular at infinity too. A remainder with a pole there
is a proof. This is the elliptic integral of the second kind:

```mathematica
In[11]:= Integrate`Trager[x/Sqrt[1 - x^3], x]
Out[11]= {"not elementary", "the Hermite remainder has a pole at infinity"}
```

**No residues, but a nonzero remainder.** A differential with simple poles and no
residues is holomorphic. If it is not zero, no logarithm can produce it. This is
the elliptic integral of the first kind:

```mathematica
In[12]:= Integrate`Trager[1/Sqrt[x^3 + 1], x]
Out[12]= {"not elementary", "the Hermite remainder is a nonzero holomorphic differential (no residues)"}
```

`componentResiduePolynomial` returning `1` is the test for "no residues".

---

## 5. Residues

`Residues.m` computes the residues in closed form. Split \(E = B_p\,C\) with
\(C = \gcd(E, G)\). Over the roots of \(C\) the places are branch places, and there
the residue of a \(Y\)-component is zero ([T] Ch 5 §4). Over a root \(x_0\) of
\(B_p\) there are \(m\) unramified places, on which \(Y\) takes the \(m\) values of
\(G(x_0)^{1/m}\), and

\[
\operatorname{res}_P r = \frac{N(x_0)\,Y(P)}{E'(x_0)} \qquad\text{([T] Theorem 2, p.57).}
\]

All residues are therefore the roots of

\[
R(Z) = S(Z^m), \qquad S(W) = \operatorname{Res}_x\!\bigl(W E'^{\,m} - N^m G,\; B_p\bigr),
\]

which is Trager's double resultant in closed form (`residuePolynomial`). Zero roots
are dropped.

Take \(1/(x\sqrt{1-x^3})\). Its remainder is \(Y/(x(1-x^3))\,dx\) on \(Y^2 = 1-x^3\),
so \(B_p = x\), \(N = 1\) and \(E'(0) = 1\). Then \(S(W) = W - 1\) and \(R(Z) =
Z^2 - 1\). The residues are \(\pm 1\), at the two places \(P_\pm\) over \(x = 0\)
where \(Y = \pm 1\).

```mathematica
In[13]:= F1 = Integrate[1/(x Sqrt[1 - x^3]), x, Method -> "Trager"]
Out[13]= 1/3 Log[(-2 + x^3 + 2 Sqrt[1 - x^3])/x^3]

In[14]:= Simplify[D[F1, x] - 1/(x Sqrt[1 - x^3])]
Out[14]= 0
```

The residues need not be rational. `residueField` builds the field they generate.
It uses `ToNumberField` when that is practical, and otherwise `residueFieldTower`,
which adjoins one root at a time and factors over each layer by Trager's norm
method. `qBasis` then finds a \(\mathbb{Q}\)-basis \(\beta_j\) with integer
coordinates. In this genus-0 example the residues are \(\pm 1/(2\sqrt6)\), at the
places over \(x = \pm\sqrt2\):

```mathematica
In[15]:= Integrate[1/((x^2 - 2) Sqrt[x^2 + 1]), x, Method -> "Trager"]
Out[15]= -Log[(2 + 5 x^2 + 2 Sqrt[6] x Sqrt[1 + x^2])/(-2 + x^2)]/(2 Sqrt[6])
```

---

## 6. Divisors and torsion

### Divisors as ideals

For each residue \(\alpha\), the places where the remainder has residue \(\alpha\)
form a divisor. `Ideal.m` represents it as the fractional ideal
\((N Y - \alpha E',\; B_p)\) of the integral closure, in Hermite normal form over
\(K[x]\). At a place \(P\) over a root of \(B_p\), \(N Y - \alpha E'\) vanishes
exactly when the residue at \(P\) is \(\alpha\). Away from those places \(B_p\) is a
unit. Sums of divisors are products of ideals.

### Checking `In[13]` by hand

For \(1/(x\sqrt{1-x^3})\) the divisor is \(\delta = P_+ - P_-\), and
`In[13]`'s logand is

\[
u = \frac{x^3 - 2 + 2Y}{x^3}, \qquad Y = \sqrt{1-x^3}.
\]

The numerator's norm is \((x^3-2)^2 - 4(1-x^3) = x^6\), so its only zeros are over
\(x = 0\). There \(Y = +1\) makes it vanish and \(Y = -1\) does not, so it has a zero
of order 6 at \(P_+\). The denominator \(x^3\) has order 3 at each of \(P_\pm\). At
infinity \(u \to 1\). Hence

\[
\operatorname{div}(u) = 6P_+ - 3P_+ - 3P_- = 3\,(P_+ - P_-) = 3\delta .
\]

The point \(\delta\) has order 3 in the Jacobian of this genus-1 curve, and the
coefficient \(\tfrac13 = \beta/N\) with \(\beta = 1\), \(N = 3\).

### The order, by reduction modulo two primes

`TorsionModP.m` follows [T] Ch 6 §2–3. `goodPrimes` accepts a prime only if
reduction is good there: \(p\) divides neither \(m\) nor any denominator, the
squarefree part of \(G\) keeps its degree (so the integral basis and the genus are
preserved), \(B_p\) stays squarefree and prime to \(G\), the residue field maps to
\(\mathbb{F}_p\), and the residues stay distinct and nonzero. `torsionOrderSpec`
finds the order of the reduced class modulo each of two primes and compares the
parts prime to both. A disagreement is a certificate:

```mathematica
In[16]:= Integrate`Trager[5/((x - 3) Sqrt[x^3 - 2]), x]
Out[16]= {"not elementary", "residue divisor of infinite order: its orders modulo 11 and 17 disagree"}
```

Over \(\mathbb{F}_p\) the class arithmetic is done in reduced form (`Jacobian.m`).
The frame puts infinity at a single totally ramified place \(P_\infty\), so every
degree-0 class is \([A - (\deg A)P_\infty]\) with \(A\) effective of degree at most
the genus. Riemann–Roch gives \(A\) through a Popov-reduced basis. The reduced
representative is unique, so its Hermite form is a canonical key, and an addition
costs the same whatever the multiple. The order search is linear steps, then
baby-step giant-step. The Weil bound is the theorem's ceiling, not the search
budget.

When the orders agree, there is one possible order \(N\). `torsionScreen` first
reduces \(N\delta\) at three further good primes. A nonzero class there proves that
\(N\delta\) is not principal, which certifies infinite order without
characteristic-0 arithmetic. Otherwise \(N\delta\) is built over the residue field
and its generator found by normalisation at infinity (`Normalize.m`,
`PrincipalGen.m`). The test is exact: \(N\delta\) is principal if and only if some
row of a basis normal at infinity is regular at infinity ([T] Ch 6 §1).

### Trace certificates

The \(\mathbb{Q}\)-basis construction needs the field of *all* residues, whose
degree can be in the dozens. A proof of non-elementarity does not need it.
`traceCertificate` (`Pipeline.m`) takes one residue \(\gamma\) and, for each
\(\mathbb{Q}\)-linear functional \(\lambda(\alpha) = \operatorname{Tr}(\alpha\,g)\)
with \(g \in \mathbb{Q}(\gamma)\), forms the divisor \(\sum_i
\lambda(\alpha_i)\,\Delta(\alpha_i)\). It is defined over \(\mathbb{Q}(\gamma)\). If
the integral were elementary, every such divisor would be torsion. One of infinite
order is a certificate:

```mathematica
In[17]:= Integrate`Trager[1/((x - 2) (x^3 + 1)^(1/3)), x]
Out[17]= {"not elementary", "a trace functional of the residues gives a divisor of infinite order over Q(gamma), deg 3 (residue divisor of infinite order: its orders modulo 5 and 11 disagree)"}
```

This shortcut is skipped over \(\mathbb{Q}(i)\), over radical constants and over
parameters. There the functional is not \(\mathbb{Q}\)-valued, and the code
records that a false certificate was once produced this way. The complete
construction decides those cases.

### Orbits or a Q-basis

`tragerLogPart` chooses between two constructions. In genus 0 every orbit divisor
is principal, so, unless the residue field is a small multiquadratic one, it works
one Galois orbit at a time over \(\mathbb{Q}[Z]/(q)\) (`tragerOrbitLogTerms`), and
the answer is a `RootSum` over each orbit. In positive genus a single orbit's
divisor can have infinite order while a \(\mathbb{Q}\)-linear combination across
orbits is torsion. So the complete \(\mathbb{Q}\)-basis construction over the
splitting field (`tragerLogTerms`) comes first, unless the crude bound on that
field's degree (the product of the factorials of the factor degrees) exceeds 5040.
Each construction is the other's fallback.

---

## 7. The log part, the exact check and the real form

The log terms are subtracted from the remainder and the difference is tested for
zero exactly in \(K(x)(Y)\) (`logSumResidual`, `afZeroQ`). With Trager's
construction a nonzero difference is a holomorphic differential, which proves the
integral is not elementary. The orbit construction certifies only when its zero
test is exact over the constant field (`residualCanonicalQ`). Otherwise it falls
back to the \(\mathbb{Q}\)-basis route.

A pseudo-elliptic integrand shows the whole pipeline. The curve has genus 1, the
residue divisor is torsion, and the logand has degree 8:

```mathematica
In[18]:= F2 = Integrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x, Method -> "Trager"]
Out[18]= 1/8 Log[10001 + 3124 x^2 - 1408 x^3 + 54 x^4 - 128 x^5 + 20 x^6 + x^8 + 781 Sqrt[-71 - 96 x + 10 x^2 + x^4] - 528 x Sqrt[-71 - 96 x + 10 x^2 + x^4] + 27 x^2 Sqrt[-71 - 96 x + 10 x^2 + x^4] - 80 x^3 Sqrt[-71 - 96 x + 10 x^2 + x^4] + 15 x^4 Sqrt[-71 - 96 x + 10 x^2 + x^4] + x^6 Sqrt[-71 - 96 x + 10 x^2 + x^4]]

In[19]:= PossibleZeroQ[D[F2, x] - x/Sqrt[x^4 + 10 x^2 - 96 x - 71]]
Out[19]= True

In[20]:= Trager`Private`curveGenus[2, x^4 + 10 x^2 - 96 x - 71, x]
Out[20]= 1
```

Reassembly (`componentExpression`, `reduceRadicalPowers`) rewrites each component
in the user's radical with the lowest powers. `presentReal` (`LogToArcTan.m`) then
writes conjugate complex logarithms as
\(\tfrac{c_1}{2}\log(A^2+B^2) - c_2\arctan(B/A)\). The real form is presentation
only. It is kept only if it passes `antiderivativeQ` again, and it is skipped for
integrands with complex constants:

```mathematica
In[21]:= Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x, Method -> "Trager"]
Out[21]= -ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]

In[22]:= Integrate[1/(x^3 + 1)^(1/3), x, Method -> "Trager"]
Out[22]= ArcTan[-1/(Sqrt[3] (-1 - 2 x^3 + x^2 (1 + x^3)^(1/3) + x (1 + x^3)^(2/3))) + (Sqrt[3] x^2 (1 + x^3)^(1/3))/(-1 - 2 x^3 + x^2 (1 + x^3)^(1/3) + x (1 + x^3)^(2/3)) - (Sqrt[3] x (1 + x^3)^(2/3))/(-1 - 2 x^3 + x^2 (1 + x^3)^(1/3) + x (1 + x^3)^(2/3))]/(2 Sqrt[3]) + 1/12 Log[-1 + 3 x^2 (1 + x^3)^(1/3) + 3 x^5 (1 + x^3)^(1/3) - 3 x^2 (1 + x^3)^(4/3)] - 1/6 Log[-1 + 3 x^5 (1 + x^3)^(1/3) + 3 x (1 + x^3)^(2/3) - 3 x^2 (1 + x^3)^(4/3)]
```

The final guard is `spotCheck`: `PossibleZeroQ[D[F, x] - f]` with \(x\) ranging
over the complex numbers, with no numeric fallback. The per-component results were
already verified exactly, so this check guards the reassembly. If it fails, the
result is an internal error and a decline, never an answer.

!!! note "No search is capped"
    Shift points, good primes, torsion orders and residue fields are searched or
    built for as long as the problem needs. Each loop provably ends: there are
    finitely many bad points, a positive density of good primes, the Weil bound,
    and a splitting field of finite degree. A hard integral takes longer instead of
    declining. The time limit belongs to the caller (`TimeConstrained`, or the
    cascade budget of §11).

---

## 8. `Method -> "TragerKauers"`

`Method -> "TragerKauers"` runs the same stages up to the residues, then replaces
the divisor computation with Kauers' Gröbner-basis heuristic (`KauersLogTerms.m`).
For each irreducible factor \(q\) of the residue polynomial it forms the ideal

\[
J_q = \bigl\langle Y^m - G,\; B_p,\; N Y - Z E',\; q(Z) \bigr\rangle
\subset \mathbb{Q}[x, Y, Z],
\]

and looks for the least \(k\) such that \(J_q^k\) is principal modulo the curve and
\(q\), using lexicographic Gröbner bases. A generator \(p\) gives the candidate
\(\tfrac1k \sum_{q(\gamma)=0} \gamma \log p(x, Y, \gamma)\), which is verified
exactly by traces over \(\mathbb{Q}[Z]/(q)\).

```mathematica
In[23]:= Integrate[1/(x Sqrt[1 - x^3]), x, Method -> "TragerKauers"]
Out[23]= 1/3 (Log[-1 + Sqrt[1 - x^3]] - Log[1 + Sqrt[1 - x^3]])

In[24]:= Integrate`TragerKauers[(1 + x^4)^(-1/4), x]
Out[24]= {"failed", "Kauers' heuristic: no principal power of the residue ideal"}
```

The heuristic is often as fast, but nothing guarantees that a power of \(J_q\) is
principal or that the poles at infinity cancel. When it does not close, it
declines. Its only non-elementarity certificates come from the shared Hermite and
residue stages. It does not run in the Automatic cascade.

---

## 9. Worked examples, graded

### 9.1 Symbolic parameters

A symbol other than `x` (not a `System`` constant) is a transcendental constant, and
the constant field becomes \(\mathbb{Q}(a, b, \dots)\). An antiderivative is then
valid for every value of the parameters outside a proper Zariski-closed set:

```mathematica
In[25]:= Integrate[1/(x Sqrt[x^3 + a]), x, Method -> "Trager"]
Out[25]= 1/3 (Log[a + x^3 - Sqrt[a] Sqrt[a + x^3]]/Sqrt[a] - Log[a + x^3 + Sqrt[a] Sqrt[a + x^3]]/Sqrt[a])

In[26]:= Integrate[(3 x^2 + a)/(2 Sqrt[x^3 + a x + b]), x, Method -> "Trager"]
Out[26]= Sqrt[b + a x + x^3]
```

A certificate over \(\mathbb{Q}(a)\) holds for every value of \(a\) outside a
*countable* set:

```mathematica
In[27]:= Integrate`Trager[1/Sqrt[x^3 + a], x]
Out[27]= {"not elementary", "the Hermite remainder is a nonzero holomorphic differential (no residues)"}

In[28]:= Integrate`Trager[1/(x Sqrt[x^3 + a x + 1]), x]
Out[28]= {"not elementary", "residue divisor is not a torsion point of the Jacobian"}
```

`In[28]` comes from the torsion test over \(\mathbb{Q}(a)\). A prime cannot reduce
\(a\), so `paramTorsionOrderSpec` first specialises \(a\) to a good rational value
\(a_0\), one that keeps the curve's degree, genus and squarefree profile, the
degrees of the places, and the irreducibility of each residue factor. The order
\(N_0\) of the specialised divisor is then the only possible order, and \(N_0\delta\)
is tested for principality over \(\mathbb{Q}(a)\) itself. Here it is not principal.
At \(a = 0\) the same integrand is \(1/(x\sqrt{x^3+1})\), which is elementary. That
value is in the countable exceptional set.

### 9.2 A compositum, through the Kummer split

Chebyshev's theorem says \(\sqrt x\,(x+1)^{1/3}\) has no elementary integral. The
two radicands go through `KummerSplit`, and the single piece gets a certificate
from Hermite reduction alone:

```mathematica
In[29]:= Integrate`Trager[Sqrt[x] (x + 1)^(1/3), x]
Out[29]= {"not elementary", "Kummer piece: the Hermite remainder is a nonzero holomorphic differential (no residues)"}
```

### 9.3 The three outcomes

The method symbol `Integrate`Trager` returns one of three things:

| Return value | Meaning | What `Integrate[..., Method -> "Trager"]` does |
|---|---|---|
| an antiderivative | verified exactly, then by `PossibleZeroQ` | returns it |
| `{"not elementary", reason}` | a proof | stays unevaluated, `Integrate::nonelem` |
| `{"implementation incomplete", reason}` or `{"failed", reason}` | no verdict | stays unevaluated, `Integrate::incomplete` for the first |

`Integrate::nonelem` goes through the message funnel, so `Check` catches it and
`Quiet` silences it:

```mathematica
In[30]:= Integrate[1/Sqrt[x^3 + 1], x, Method -> "Trager"]
Out[30]= Integrate[1/Sqrt[1 + x^3], x, Method -> "Trager"]

In[31]:= Check[Integrate[1/Sqrt[x^3 + 1], x, Method -> "Trager"], "not elementary"]
Out[31]= "not elementary"
```

---

## 10. Interaction with neighbouring methods

The Trager stage runs only when a structural gate passes. The integrand must have
an \(x\)-dependent radical, nothing but rational operations and rational powers,
and no algebraic constant. `Integrate`CascadeGateQ` exposes the gate:

```mathematica
In[32]:= Integrate`CascadeGateQ["Trager", 1/Sqrt[x^3 + 1], x]
Out[32]= True

In[33]:= Integrate`CascadeGateQ["Trager", Sqrt[2] x/Sqrt[x^2 + 1], x]
Out[33]= False

In[34]:= Integrate`CascadeGateQ["Trager", Sqrt[x] Log[x], x]
Out[34]= False

In[35]:= Integrate`CascadeGateQ["Bronstein", Sqrt[x] Log[x], x]
Out[35]= True
```

`In[33]` is accepted by `Method -> "Trager"` (`In[3]`) but kept out of the cascade
stage. `In[34]` is a radical next to a logarithm. That belongs to
`Method -> "Bronstein"` (stage 08c), which runs right after Trager. Bronstein in
turn sends purely algebraic integrands to Trager.

**Earlier stages answer the familiar shapes first.** The linear, quadratic and
linear-ratio radical stages and `ChebychevAlgebraic` (stages 03–06) give the
classical closed forms. Trager sees an integrand only when they decline:

```mathematica
In[36]:= Integrate[1/Sqrt[x^2 + 1], x]
Out[36]= ArcSinh[x]

In[37]:= Integrate[1/(x Sqrt[1 - x^3]), x]
Out[37]= -2/3 ArcTanh[Sqrt[1 - x^3]]

In[38]:= Integrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x] === F2
Out[38]= True
```

`In[37]` is a binomial differential, so `ChebychevAlgebraic` closes it. `In[38]`
is not, and the Automatic answer is Trager's.

**A certificate skips the elementary-only stages but not the special-function
ones.** After a `{"not elementary", ...}` verdict the cascade skips
`ParallelMixedTower` (16) and `GeneralisedGoursat` (17), which can only answer
elementarily. `ParallelMixedSpecial` (18) still runs, because an elliptic answer
may exist. The `Integrate::nonelem` message is held, and printed only if no later
stage answers. Stage order matters here: `1/Sqrt[x^3 + 1]` is a binomial
differential, so `ChebychevAlgebraic` (stage 06) has already answered it with its
branch-safe hypergeometric form before Trager runs:

```mathematica
In[39]:= Integrate[1/Sqrt[x^3 + 1], x]
Out[39]= x Hypergeometric2F1[1/2, 1/3, 4/3, -x^3]
```

A general cubic such as `1/Sqrt[x^3 + x + 1]` is not a binomial. It reaches
Trager, which certifies it, and no later stage finds a closed form, so the
held `Integrate::nonelem` is printed and the integral stays unevaluated.

**Goursat goes first when Trager runs long.** `GeneralisedGoursat` closes some
pseudo-elliptic integrands in about a second that Trager needs minutes for, which
is why Trager runs under a budget and is resumed after Goursat (§11).
`ParallelMixedTower` also hands its one-radical Kummer pieces to Trager.

---

## 11. Scope and how it fits the cascade

**Pinning.** `Integrate[f, x, Method -> "Trager"]` runs the algorithm alone, with
no time budget, and returns only a verified antiderivative. `Method ->
"TragerKauers"` swaps in Kauers' heuristic for the log part. The method symbols
`Integrate`Trager[f, x]` and `Integrate`TragerKauers[f, x]` return the raw verdict
list instead of leaving `Integrate` unevaluated.

**Cascade stage.** In the Automatic cascade the method is profile stage
**08b Trager**. It comes after the cheap specialised stages (BronsteinRational, the
radical stages 03–05, ChebychevAlgebraic, Fresnel, GammaPower) and before the
general search stages (the early Risch probe, Linearity, Weierstrass,
DerivativeDivides, RischTranscendental). On these shapes the general stages only
grind. The cascade skips the stage under `g_integrate_no_special`, the flag raised
for speculative sub-integrals.

**Budget and resumption.** `$TragerCascadeBudget` is the stage's wall-clock budget
in seconds, and `Integrate`$CascadeParameters` names the stages that admit
symbolic parameters:

```mathematica
In[40]:= {$TragerCascadeBudget, Integrate`$CascadeParameters}
Out[40]= {10, {"Trager"}}

In[41]:= Integrate`CascadeGateQ["Trager", 1/Sqrt[x^3 + a], x]
Out[41]= True

In[42]:= Block[{Integrate`$CascadeParameters = {}}, Integrate`CascadeGateQ["Trager", 1/Sqrt[x^3 + a], x]]
Out[42]= False
```

The budget schedules the method and never abandons it. `run_cascade_decider` wraps
the call in `TimeConstrained` and tells an expiry apart from a decline. After an
expiry the cascade continues through its later elementary stages, GeneralisedGoursat
among them. If none closes the integrand, `try_cascade_resumed` runs Trager again **with no
budget** as stage **17b Trager/Bronstein resumed**, before ParallelMixedSpecial, so
an elementary answer or a certificate still wins over a special-function form. The
resumed run happens only at the outermost `Integrate`, so a nested speculative
integral still declines promptly. `Infinity` removes the budget.

!!! note "Watching the resumption"
    With `MATHILDA_INTEGRATE_PROFILE=1` and `$TragerCascadeBudget = 0.01`,
    `Integrate[1/((x - 2) Sqrt[x^3 + 1]), x]` shows the stage table in order:
    08b Trager runs out of budget, 17 GeneralisedGoursat declines, 17b resumes
    Trager to completion, and 18 ParallelMixedSpecial gives the final
    `EllipticF` + `Log` answer.

**Parameters in the cascade.** The default `{"Trager"}` was set by an A/B run over
1661 parametric cases (`benchmarks/258-parametric-ab`). At the Trager stage it
improved 239 cases, mostly with new certificates, and gave no new wrong answer or
false certificate. Inside the cascade a log part over \(\mathbb{Q}(a)\) that has
orbits of degree above 1, no torsion proof, and a splitting-field bound above 24
declines instead of building the splitting field.

**What it declines.** The method declines, with a reason and no verdict, on:

- transcendental functions of \(x\) (that is Bronstein's or Risch's domain);
- approximate numbers;
- nested radicals;
- several radicands that `KummerSplit` cannot separate, such as a radical sum in a
  denominator;
- symbolic parameters together with \(\mathbb{Q}(i)\) or radical constants, and a
  radical of a parameter;
- an internal invariant failure, including a failed final `PossibleZeroQ`. A bug
  never becomes an answer or a false certificate.

**Known limits.** The answers are correct but can be large: logands of degree 8 or
more and nested `Root` objects over big residue fields are common, and are larger
than a human would write. Over \(\mathbb{Q}(a)\) the generic answer does not report the
exceptional parameter values. A benchmark against FriCAS
(`tests/data/trager_stress_report.md`, 378 algebraic integrands, 60 s limit)
recorded no disagreement, no wrong answer and no timeout for `"Trager"`, and 55
cases FriCAS decides that `"TragerKauers"` misses.

---

Next: **[Bronstein's algorithm: a radical over a Log/Exp tower](bronstein.md)** · [All integration methods](index.md)
