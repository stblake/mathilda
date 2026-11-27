# Bronstein's algorithm: a radical over a Log/Exp tower

`Method -> "Bronstein"` is Mathilda's implementation of **Bronstein's algorithm for
mixed elementary integrands**. Its domain is one radical \(y = P^{1/n}\) sitting
on a tower of logarithms and exponentials. It is a decision procedure on that
class: it returns an elementary antiderivative or **proves that none exists**.

```mathematica
In[1]:= Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), x, Method -> "Bronstein"]
Out[1]= -2/Sqrt[x + Log[x]]

In[2]:= Integrate[(3 (x + E^x)^(1/3) + (2 x^2 + 3 x) E^x + 5 x^2)/(x (x + E^x)^(1/3)), x, Method -> "Bronstein"]
Out[2]= 3 x (E^x + x)^(2/3) + 3 Log[x]
```

These are the worked examples of Bronstein's 1990 paper (p. 134 and p. 158). Neither
of the two classical decision procedures can take them. The
[transcendental Risch algorithm](risch-transcendental.md) handles towers of `Log` and
`Exp` over \(\mathbb{C}(x)\), but has no radicals. Trager's algorithm
([`trager.md`](trager.md)) handles algebraic functions over \(\mathbb{C}(x)\), but
has no logarithms or exponentials. In \(\sqrt{x+\log x}\) the radicand involves the
transcendental monomial \(\theta = \log x\), so the integrand is algebraic over
\(\mathbb{Q}(x)(\theta)\) and transcendental over \(\mathbb{Q}(x)\). Bronstein's
idea is to run Trager's algorithm with \(\mathbb{Q}(x)\) replaced by the
differential field \(k(\theta)\). The theory gets harder at the **special places**
\(\theta = 0, \infty\), and wherever an algebraic constant would have to be found
in a field that is not a number field. Mathilda's code is written in its own
language, in `src/internal/bronstein/` (about 4,900 lines in 21 files). It builds
on the Trager package and on the certified Risch differential-equation solver.

---

## 1. The mathematical idea

### The field: one radical on top of a tower

Let \(k = \mathbb{Q}(x)(t_1, \dots, t_r)\) be a transcendental tower: each \(t_i\)
is a logarithm or an exponential of an element of the field below it. Let
\(\theta\) be one more monomial over \(k\). Bronstein's **Shape A** field is

\[
K = k(\theta)(y), \qquad y^n = P(\theta) \in k[\theta], \quad \deg_\theta P > 0 .
\]

This is an algebraic curve over the differential field \(k(\theta)\). The radical
\(y\) inherits a derivation from \(Dy/y = DP/(nP)\). Mathilda also takes a second
shape, **Shape B**, with the radical at the *bottom*:
\(K = \mathbb{Q}(x)(y)(t_1, \dots, t_s)\) with \(y^n = b(x)\), which is
transcendental Risch over an algebraic base (§10).

### Liouville's theorem on a curve, and components

Liouville's theorem holds over any differential field of characteristic 0. If
\(f \in K\) has an elementary integral, then

\[
\int f = v_0 + \sum_j c_j \log v_j, \qquad v_j \in K(c_1,\dots), \; c_j \text{ constants.}
\]

On a radical curve this splits further. Write \(f = \sum_{i<n} a_i y^i\) with
\(a_i \in k(\theta)\). The automorphism \(y \mapsto \zeta_n y\) commutes with
\(D\), so each **component** \(a_i y^i\) is elementary exactly when \(f\) is
(Trager's thesis, Appendix A). After a normalisation, each nonzero component is
\(c\,Y\) on its own curve \(Y^m = G(\theta)\). Its integral has the shape

\[
\int c\,Y = b\,Y + \sum_j c_j \log u_j, \qquad b \in k(\theta),
\]

so the whole **algebraic part** is a single element \(b\) of \(k(\theta)\). The
component \(i = 0\) has no radical, and it is integrated by the transcendental Risch
algorithm.

### Normal and special places

The places of \(K\) above \(\theta\) fall into two kinds:

- **normal places**: above the roots of normal (squarefree, \(\gcd(p, Dp) = 1\))
  polynomials of \(k[\theta]\). Hermite reduction and the residues work there as
  in Trager's algorithm.
- **special places**: above \(\theta = \infty\) for a logarithm (Bronstein, Def.
  2.10), and above \(\theta = 0\) and \(\theta = \infty\) for an exponential (Def.
  2.21). There the derivation does not lower the order of a pole, so Hermite
  reduction does not apply, and the residue has to be read off a Puiseux expansion.

### Four kinds of certificate

Each "not elementary" Mathilda returns is one of these theorems, applied to a step
that was itself decided exactly:

1. **The resultant criterion** (Prop. 2.9). The residues of \(c\,Y\) at the normal
   places are the roots of \(R(z) \in k[z]\). If \(\int c\,Y\) is elementary, then
   \(R/\mathrm{lc}(R)\) has *constant* coefficients.
2. **An undefined special residue** (Def. 2.10/2.21). The residue at a special place
   must be a constant. When it would have to lie in a proper radical extension of
   \(k\), no logarithm can produce it.
3. **A residue divisor of infinite order.** The log part needs a function \(u\)
   with divisor \(N\delta\), for the divisor \(\delta\) built from the residues. If
   \(\delta\) has infinite order in the divisor class group, there is no such \(u\).
4. **No algebraic part.** After the log part is removed, \(b\) must satisfy the
   Risch differential equation

   \[
   Db + s\,b = c, \qquad s = \frac{DG}{mG},
   \]

   over \(k(\theta)\) (Prop. 2.15 for a logarithm, Prop. 2.18 at the special places
   of an exponential). A certified "no solution" is a proof.

### References

1. M. Bronstein, *Integration of elementary functions*, Journal of Symbolic
   Computation **9** (1990), 117–173. Part 2 is the algorithm this page follows.
2. M. Bronstein, *The Risch differential equation on an algebraic curve*,
   Proc. ISSAC '91, ACM (1991), 241–246. This is the equation Shape B needs.
3. B. M. Trager, *Integration of Algebraic Functions*, Ph.D. thesis, MIT, 1984.
   Appendix A covers components on a radical curve.
4. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed.,
   Springer, 2005. Chapters 5–6 and §5.8 cover limited integration.
5. M. Rosenlicht, *Liouville's theorem on functions with elementary integrals*,
   Pacific J. Math. **24** (1968), 153–161.
6. The project's theory note `docs/notes/bronstein_extensions.tex`, sections
   E1–E9. It covers the extensions this implementation adds: the kappa and sign
   splits, Galois components, support groups, and the Risch algorithm over the curve.

---

## 2. The front end: shapes and hand-offs

The entry point is `Bronstein`BronsteinIntegrate[f, x]`, in `Pipeline.m`. The
builtin `Integrate`Bronstein[f, x]` wraps it, and it lazy-loads
`src/internal/bronstein/Bronstein.m` (which loads `trager/Trager.m` first). It
returns one of four things: an antiderivative, `{"not elementary", reason}`,
`{"implementation incomplete", reason}` or `{"failed", reason}`.
`Bronstein`BronsteinScope` classifies an integrand without integrating it:

```mathematica
In[3]:= Bronstein`BronsteinScope[Sqrt[x + Log[x]], x]
Out[3]= "InScope"

In[4]:= Bronstein`BronsteinScope[Log[x]^2, x]
Out[4]= "NotApplicable"

In[5]:= Bronstein`BronsteinScope[Sqrt[Log[x] + Sqrt[Log[x]]], x]
Out[5]= {"implementation incomplete", "nested radicals"}
```

The tower is built by `brTower` (`Tower.m`). It replaces the `Log`/`Exp` kernels,
innermost first, by symbols `brT1, brT2, …`, and rewrites a reducible exponential
\(e^{u+v} = e^u e^v\). Then it finds the radical and classifies the **shape**:
`"Rational"`, `"Transcendental"`, `"Algebraic"`, `"A"`, or one of three Shape B
variants `"B"`, `"BCurve"`, `"BTower"`. `brIntegrateBody` dispatches on the shape:

| shape | meaning | handled by |
|---|---|---|
| `Transcendental` | no radical | `brIntegrateTranscendental` → `Integrate`RischTranscendental` |
| `Algebraic` | no `Log`/`Exp` kernel | `Trager`TragerIntegrate` |
| `A` | radicand involves the top monomial θ | `brShapeA` (§§3–8) |
| `B`, `BCurve`, `BTower` | radical of x below the kernels | `brShapeB`, `brShapeBMono`, `brShapeBTower` (§10) |

The first two rows are clean hand-offs. Every answer still comes back through the
same verification:

```mathematica
In[6]:= Integrate[Log[x]^2, x, Method -> "Bronstein"]
Out[6]= 2 x - 2 x Log[x] + x Log[x]^2

In[7]:= Integrate`Bronstein[1/Sqrt[1 + x^3], x]
Out[7]= {"not elementary", "Trager: the Hermite remainder is a nonzero holomorphic differential (no residues)"}
```

Two fast paths run before the tower. `brKernelSubstitution` recognises
\(f = h(\theta)\,D\theta\) for a single kernel \(\theta\) with \(h\) algebraic.
It integrates \(h(u)\) in \(u = \theta\) through the cascade and keeps only verified
answers. `brGenus0Flatten` handles a radical *inside* a kernel on a genus-0 curve,
where a Möbius or Euler substitution removes the radical:

```mathematica
In[8]:= Integrate`Bronstein[1/(x Sqrt[Log[x]]), x]
Out[8]= 2 Sqrt[Log[x]]

In[9]:= Integrate[Log[x]/Sqrt[x + 1], x, Method -> "Bronstein"]
Out[9]= -4 Sqrt[1 + x] + 2 Sqrt[1 + x] Log[x] + 2 Log[(2 + x + 2 Sqrt[1 + x])/x]
```

`In[9]` is Shape `"B"`: the radicand \(x+1\) is free of the kernel.

!!! note "Every rewrite is an identity"
    The front end uses only identities that hold on every branch. These are
    `TrigToExp` (`brTrigFrontEnd`), \(e^{u+v} = e^u e^v\), radical contents pulled
    out (`tragerExtractRadicalContent`), and a constant factor by linearity. So a
    certificate for the rewritten integrand is one for the user's integrand.
    \(\log x^2 = 2\log x\) is *not* such an identity, and a reducible logarithm
    gets its own treatment (§9).

---

## 3. Components on their curves

`brShapeA` starts from `brCanonicalForm` (`Curve.m`). With radicand
\(b = p/q\), the symbol \(\hat y = q\,b^{1/n}\) satisfies \(\hat y^n = g =
q^{n-1}p\) exactly. The integrand is reduced modulo \(\hat y^n - g\) to
\(\sum_{i<n} a_i \hat y^i\). For `In[2]` this gives \(n = 3\), \(g = \theta + x\)
with \(\theta = e^x\), and coefficients
\(\{3/x,\; 0,\; (3\theta + 5x + 2\theta x)/(\theta+x)\}\).
Coordinate 0, \(3/x\), goes to `brIntegrateTranscendental` and gives \(3\log x\).
The \(\hat y^2\) component goes to `brComponentCurve`, which normalises it to
\(c\,Y\) on \(Y^m = G\) with every \(\theta\)-multiplicity of \(G\) below \(m\)
(`brReducedCurveQ`). Then `brIntegrateComponent` integrates it.

```mathematica
In[10]:= Integrate[D[(x + E^x)^(1/3) + x (x + E^x)^(2/3), x], x, Method -> "Bronstein"]
Out[10]= (E^x + x)^(1/3) + x (E^x + x)^(2/3)

In[11]:= PossibleZeroQ[D[3 x (E^x + x)^(2/3) + 3 Log[x], x] - (3 (x + E^x)^(1/3) + (2 x^2 + 3 x) E^x + 5 x^2)/(x (x + E^x)^(1/3))]
Out[11]= True
```

`In[10]` has two live components, \(y^1\) and \(y^2\), and each is integrated on
its own. Each component answer is checked **exactly** by `brComponentIdentityQ`.
It extends the tower derivation by \(DY = sY\), and reduces the numerator of
\(D(bY + \sum c_j \log u_j) - cY\) modulo \(Y^m - G\) and the minimal polynomial of
the residue field. It accepts the answer when that remainder is zero. This is an
algebraic identity, so no sampling is involved. When the log part contains
`RootSum` terms, the assembled answer is also checked by `PossibleZeroQ`.

`brIntegrateComponent` runs the stages of §§4–8 in this order:

1. `brHermiteReduce`
2. `brSpecialReduce`
3. `brComponentLogPart`, which includes the resultant criterion, the divisors and torsion
4. `brAlgebraicPart`, applied to what is left

---

## 4. Hermite reduction at the normal places

`brHermiteReduce` (`Hermite.m`) follows the system (S) of [B] pp. 132–134. It works
in the component's single live coordinate. Write \(c = A/D_0\) and let \(V\) be a
normal squarefree factor of \(D_0\) with multiplicity \(j \ge 2\), so
\(D_0 = UV^j\). The step finds \(B\) with \(\deg B < \deg V\) such that
\(cY - D(BY/V^{j-1})\) has \(V\) to a lower power. That reduces to one congruence:

\[
A \equiv B\,U\,\bigl(V s - (j-1)\,DV\bigr) \pmod V .
\]

This congruence is always solvable (Prop. 2.2). At a root of \(V\) not dividing
\(G\), \((j-1)DV\) is a unit, because \(V\) is normal. At a branch point, a factor
\(p^e\) of \(G\), the factor is \((V/p)\,Dp\,(e/m - (j-1)) \ne 0\), because
\(0 < e < m\). The special part of the denominator (a power of \(\theta\) for an
exponential) is left for later stages.

```mathematica
In[12]:= Integrate[D[Sqrt[x + Log[x]]/Log[x]^2, x], x, Method -> "Bronstein"]
Out[12]= Sqrt[x + Log[x]]/Log[x]^2
```

Here the double pole at \(\theta = 0\) (\(\theta = \log x\), a normal place for a
logarithm) is removed by Hermite reduction, and nothing is left over.

---

## 5. The special places of an exponential

For \(\theta = e^{w}\), the places above \(\theta = 0\) and \(\theta = \infty\) are
special. `brSpecialReduce` (`Special.m`) clears the poles there. It solves one
Risch DE in \(k\) for each leading coefficient (Prop. 2.18), and a certified "no
solution" becomes a certificate. The Puiseux expansions on a binomial curve have the
closed form \(Y = \zeta\gamma\,\theta^{g/m}\hat G^{1/m}\), with \(\gamma^m =
\mathrm{lc}(G)\). Their coefficients come from J. C. P. Miller's recurrence
(`Puiseux.m`), so no Newton polygon is needed.

```mathematica
In[13]:= Integrate[E^x/Sqrt[1 + E^x], x, Method -> "Bronstein"]
Out[13]= 2 Sqrt[1 + E^x]

In[14]:= Integrate`Bronstein[(1 + E^x)/Sqrt[x + E^x], x]
Out[14]= 2 Sqrt[E^x + x]

In[15]:= Integrate`Bronstein[Sqrt[x + E^x], x]
Out[15]= {"not elementary", "residue at a special place undefined ([B] Def 2.21): an algebraic part over a radical extension of k"}
```

`In[15]` is the second kind of certificate. Here \(G = \theta + x\), so the
expansion of \(Y\) at the places above \(\theta = 0\) starts with
\(\gamma_0 = \sqrt{G(0)} = \sqrt{x}\). That is not a constant times an element of
\(k\). `brRadicalValueCheck` then reduces the condition of Def. 2.21 to the
integral of an algebraic function over \(\mathbb{Q}(x)\), and Trager's algorithm
decides that integral. It needs an algebraic part that depends on \(x\), so no
constant residue exists at the special place, and the integral is not elementary.

---

## 6. Residues and the resultant criterion

At the normal places, `brResultantR` (`Residues.m`) forms Bronstein's \(R(z)\)
(Prop. 2.6). Write \(c = N/(D_n S)\), where \(D_n\) is the normal part of the
denominator and \(S\) its special part, and let \(B_p = D_n/\gcd(D_n, G)\) be the
branch-free part. Then

\[
R(z) = \operatorname{res}_\theta\!\Bigl(\operatorname{prim}_z\bigl(N^m G - z^m (D D_n)^m\bigr),\; B_p\Bigr).
\]

`brResultantCriterion` makes \(R\) monic. If any coefficient still involves \(x\)
or a tower symbol, the integral is not elementary. Take [B]'s example on p. 139,
\(\sqrt[3]{\theta}/(1+\theta)\) with \(\theta = \log(1+e^x)\). Here
\(G = \theta\), \(m = 3\), \(N = 1\), \(D_n = 1 + \theta\), and
\(D\theta = e^x/(1+e^x)\). Write `t` for \(\theta\) and compute \(R\) directly:

```mathematica
In[16]:= Factor[Resultant[t - z^3 (E^x/(1 + E^x))^3, 1 + t, t]]
Out[16]= -((1 + E^x + E^x z) (-1 - 2 E^x - E^(2 x) + E^x z + E^(2 x) z - E^(2 x) z^2))/(1 + E^x)^3

In[17]:= Integrate`Bronstein[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x]
Out[17]= {"not elementary", "resultant criterion ([B] Prop 2.9): R(z) has non-constant coefficients"}
```

The linear factor gives the residue \(z = -(1+e^x)/e^x\). It depends on \(x\), and
a logarithmic part \(\sum c_j \log u_j\) needs constant \(c_j\). That is the proof.

---

## 7. Residue divisors, torsion and the log part

When \(R/\mathrm{lc}(R)\) is a constant polynomial \(P(z)\), its roots generate a
residue field \(\mathbb{Q}(t)\). `brComponentLogPart` (`LogPart.m`) builds, for a
\(\mathbb{Q}\)-basis \(\beta_j\) of the residues, the divisors
\(\delta_j = \sum_p \langle\beta_j\text{-coordinate of the residue at } p\rangle\, p\).
`Divisors.m` does this with Trager's ideal arithmetic over \(k(t)\). Places above
the special points are first moved to finite ones by \(\theta = a + 1/u\).
Each \(\delta_j\) needs a **torsion order**: the least \(N_j\) for which
\(N_j\delta_j\) is principal, \(= (u_j)\).

Over \(\mathbb{Q}(x)\), Trager bounds that order with the Weil bound at a good
prime. Over a transcendental \(k\) that bound is not available (Bronstein notes this
on p. 130). `Specialize.m` therefore **specialises** \(x\) and the lower monomials
to rationals that keep the curve's shape. It uses a growing-height search, with
`brOption["SpecializationTries"]` = 12 tries per round, an initial height of 97
that doubles each round, and 8 rounds. On the specialised curve it computes Trager's
mod-\(p\) order, then tests principality of \(N\delta\) generically.
`brPrincipalGenerator` produces \(u_j\). The log part is projected to the
component's Galois weight. For a square root, a term is
\(\tfrac{\beta}{2N}\log(u/\sigma u)\).

```mathematica
In[18]:= Integrate[(((3 x + 1) Log[x] - x^3 + x^2) Sqrt[x + Log[x]] - (2 x^2 - x - 1) Log[x] - 2 x^3 + x^2 + x)/(x Log[x]^2 - (x^3 - 2 x^2) Log[x] - x^4 + x^3), x, Method -> "Bronstein"]
Out[18]= 2 Sqrt[x + Log[x]] + Log[x + x^2 + Log[x] + 2 x Sqrt[x + Log[x]]]

In[19]:= Simplify[D[2 Sqrt[x + Log[x]] + Log[x + x^2 + Log[x] + 2 x Sqrt[x + Log[x]]], x] - (((3 x + 1) Log[x] - x^3 + x^2) Sqrt[x + Log[x]] - (2 x^2 - x - 1) Log[x] - 2 x^3 + x^2 + x)/(x Log[x]^2 - (x^3 - 2 x^2) Log[x] - x^4 + x^3)]
Out[19]= 0
```

That is [B]'s p. 147 example. The third kind of certificate is a divisor of
infinite order. The test suite uses a lifted Nagell–Lutz example for it:

```mathematica
In[20]:= Integrate`Bronstein[5/(x (Log[x] - 3) Sqrt[Log[x]^3 - 2]), x]
Out[20]= {"not elementary", "residue divisor of infinite order: its orders modulo 11 and 17 disagree"}
```

A torsion point has the same order at every good prime. The orders mod 11 and mod 17
disagree, so the specialised divisor has infinite order, and so does the generic one.

The final answer is presented by `brPresentable`. This is Trager's real-form
rewrite (logarithms paired into `ArcTanh`/`ArcTan`), and it is taken only when
`antiderivativeQ` confirms it. It is optional, so it is budgeted by
`brPresentationTime[]`: `brOption["PresentationTime"]` = 5 s, and at most a third
of whatever is left of an enclosing `TimeConstrained`.

```mathematica
In[21]:= Integrate[Sqrt[E^x + 1], x, Method -> "Bronstein"]
Out[21]= 2 Sqrt[1 + E^x] - 2 ArcTanh[1/Sqrt[1 + E^x]]
```

---

## 8. The algebraic part: a Risch DE over k(θ)

What remains after the log part is removed is \(c\,Y\) with \(c\) the remainder.
Its integral is \(bY\), with \(D(bY) = (Db + sb)\,Y\). `brAlgebraicPart`
(`AlgebraicPart.m`) solves

\[
Db + s\,b = c, \qquad s = \frac{DG}{mG},
\]

for \(b \in k(\theta)\). The solution is unique, because the homogeneous solution
\(G^{-1/m}\) is not in \(k(\theta)\) on a reduced curve. The solver tries two
routes:

1. `brRischDE` (`RDE.m`), a wrapper of `Risch`RischDECertified` over the *whole*
   tower, which answers a solution, `"NoSolution"` (a proof), or "undecided".
2. If that is undecided and \(\theta\) is a logarithm, Prop. 2.15's top-down
   polynomial solve. Here \(b\) is a polynomial in \(\theta\) of degree at most
   \(\lfloor\max(\deg c + 1,\, 1 - \deg G/m)\rfloor\). Its coefficients are found
   from the highest down, each by a Risch DE in \(k\), with parametric integration
   (`LimitedIntegrate.m`) where a free constant appears.

You can pose the same Risch DE directly. For
\(D\bigl(x\sqrt{x+\log x}\bigr) = Y\,(1 + (x+1)/(2G))\) with \(G = x + \log x\):

```mathematica
In[22]:= Risch`RischDECertified[(1 + 1/x)/(2 (x + Log[x])), 1 + (1 + x)/(2 (x + Log[x])), x, {Log[x]}]
Out[22]= x

In[23]:= Integrate[D[x Sqrt[x + Log[x]], x], x, Method -> "Bronstein"]
Out[23]= x Sqrt[x + Log[x]]
```

For \(\sqrt{\log x}\), with \(G = \theta\), \(m = 2\), \(s = 1/(2x\theta)\) and
\(c = 1\), there are no poles and no residues. The question is whether
\(b' + b/(2x\log x) = 1\) has a solution in \(\mathbb{Q}(x, \log x)\):

```mathematica
In[24]:= Risch`RischDECertified[1/(2 x Log[x]), 1, x, {Log[x]}]
Out[24]= "NoSolution"

In[25]:= Integrate`Bronstein[Sqrt[Log[x]], x]
Out[25]= {"not elementary", "no algebraic part: the Risch DE D b + s b = c has no solution ([B] Prop 2.15/2.18)"}
```

That is the fourth kind of certificate. `RDE.m` takes a "no" only from
`"NoSolution"`: a plain `Risch`RischDE` stays unevaluated both when there is no
solution and when a sub-case is unimplemented, so it cannot support a certificate.

---

## 9. Splits: when one tower is not enough

Several transformations reduce an integrand to the single-radical case. Each is
exact, so a split's answer is verified and its certificate is one for \(f\).

- **Galois components** (`brKummerSplitIntegrate`, note §E8). Independent square
  roots \(y_1, \dots\) generate a group \(\{\pm1\}^r\). The character projections
  of \(f\) each hold one radical, and \(f\) is elementary iff every projection is.
- **A cyclic compositum** (`brCompositumRewrite`, §E6b). \(\sqrt x\) with
  \((x+1)^{1/3}\) is a single radical \(y^6 = x^3(x+1)^2\) in disguise.
- **Support groups** (`brSupportSplitIntegrate`, §E9). The terms are grouped by the
  radicals they share. If exactly one group is certified and the others are
  elementary, \(f\) is not elementary. If two or more groups are not elementary,
  nothing follows, because their non-elementary parts might cancel.
- **Reducible logarithms** (`brIntegrateKappaSplit`, §E6a). \(\log x^2 = 2\log x +
  \kappa\) with \(\kappa\) *locally constant* (\(0\) or \(\pm 2\pi i\)). Writing
  \(f = \sum \kappa^\alpha g_\alpha\), every \(g_\alpha\) is integrated.
- **Signs** (`brIntegrateSignSplit`, §E6d). Square roots that agree up to a locally
  constant \(\varepsilon = \pm1\) (\(\sqrt{x}\sqrt{x\log x}\) against
  \(x\sqrt{\log x}\)) are integrated once for each sign pattern.

```mathematica
In[26]:= Integrate[Sqrt[x] Log[x] + Sqrt[x + 1] Log[x], x, Method -> "Bronstein"]
Out[26]= 1/9 (-4 x^(3/2) - 16 Sqrt[1 + x] - 4 x Sqrt[1 + x]) + 2/3 x^(3/2) Log[x] + 1/3 Sqrt[1 + x] (2 Log[x] + 2 x Log[x]) + 2/3 Log[(2 + x + 2 Sqrt[1 + x])/x]

In[27]:= Integrate`Bronstein[Sqrt[x] Log[x] + E^x/x, x]
Out[27]= {"not elementary", "transcendental part has no elementary integral (Risch)"}

In[28]:= Integrate`Bronstein[E^Sqrt[1 + x^3] + Log[x + Sqrt[2 + x^2]]/x, x]
Out[28]= {"implementation incomplete", "several non-elementary support groups"}

In[29]:= Integrate`Bronstein[Log[x^2] Sqrt[x + Log[x]] + Log[x] Sqrt[x + Log[x]], x]
Out[29]= {"not elementary", "reducible logarithm: a coefficient of the locally constant branch difference is not elementary (no algebraic part: the Risch DE D b + s b = c has no solution ([B] Prop 2.15/2.18))"}

In[30]:= Integrate`Bronstein[Sqrt[-Log[x]] Sqrt[Log[x]]/x, x]
Out[30]= 1/2 Sqrt[-Log[x]] Log[x]^(3/2)
```

!!! note "A certificate on a region"
    A kappa or sign certificate rests on a branch difference that is constant on a
    region. It needs one \(\kappa\) that is numerically nonzero somewhere
    (`brNonzeroSomewhereQ`), and only algebraic constants in the coefficients
    (`brAlgebraicConstantsOnlyQ`, for the Hermite–Lindemann argument). Inside
    another region-local split (`brInRegion`) such a certificate is demoted to
    "implementation incomplete", because the two regions are not intersected.

The trigonometric front end also brings trig integrands into the class. `TrigToExp`
gives a tower over \(\mathbb{Q}(i)\), and `brArcTanForm` turns `Log[1 + I w]` pairs
back into a real `ArcTan` form for the transcendental part:

```mathematica
In[31]:= Integrate`Bronstein[Tan[x] Sqrt[Log[x]], x]
Out[31]= {"not elementary", "no algebraic part: the Risch DE D b + s b = c has no solution ([B] Prop 2.15/2.18)"}
```

---

## 10. The radical at the bottom: Shape B

When the radical is of \(x\) alone and the kernels sit above it, the field is
\(\mathbb{Q}(x)(y)(t_1,\dots)\). Its base is a curve, not \(\mathbb{Q}(x)\). There
are three cases, each with its own module:

- `"B"` (`BaseAlgebraic.m`): kernel arguments free of \(y\). The components are
  split off, and Trager's `TragerIntegrateCurve` integrates over the base.
- `"BCurve"` (`BaseCurve.m`): one kernel whose argument contains \(y\). The Risch DE
  over \(\mathbb{Q}(x)(y)\) is solved by `RDEAlgebraic.m` ([B] Part 3, [B91]).
- `"BTower"` (`BaseTower.m`, Phase 5): several monomials over the curve. Each
  level's Risch DE, limited-integration and logarithmic-derivative problems reduce
  to the level below, ending in Trager and the curve Risch DE.

```mathematica
In[32]:= Integrate`Bronstein[Log[x]/Sqrt[1 + x^3], x]
Out[32]= {"not elementary", "no algebraic part: the coefficient Risch DE D b + s b = c has no solution over the base"}

In[33]:= Integrate`Bronstein[E^(x Sqrt[x^3 + 1])/x, x]
Out[33]= {"not elementary", "no algebraic part: the Risch DE D b + j h' b = c has no solution over the algebraic base ([B] Part 3)"}

In[34]:= Integrate[D[Log[x] Log[x + Sqrt[1 + x^3]] Log[1 + x Sqrt[1 + x^3]], x], x, Method -> "Bronstein"]
Out[34]= Log[x] Log[x + Sqrt[1 + x^3]] Log[1 + x Sqrt[1 + x^3]]

In[35]:= Integrate`Bronstein[Log[x] Log[1 + x] E^(x Sqrt[x^3 + 1]), x]
Out[35]= {"not elementary", "no algebraic part: the limited integration problem has no solution over the tower on the curve (its integrand is not elementary over k2; [SI] Thm 5.8.1)"}
```

`In[34]` has three monomials over an elliptic curve, and two of them have the
radical in their argument.

---

## 11. Graded worked examples

**Easy: the radical is a derivative in disguise.**

```mathematica
In[36]:= Integrate`Bronstein[E^x Sqrt[1 + E^x], x]
Out[36]= 2/3 (1 + E^x)^(3/2)

In[37]:= Integrate[1/(x Sqrt[Log[x]^2 + 1]), x, Method -> "Bronstein"]
Out[37]= ArcSinh[Log[x]]
```

**Medium: a pure log part.** The derivative of \(\log(\sqrt{\log^3 x + x} + x)\)
has no algebraic part, and its residues are constant:

```mathematica
In[38]:= Integrate[D[Log[Sqrt[Log[x]^3 + x] + x], x], x, Method -> "Bronstein"]
Out[38]= 1/2 Log[x + x^2 + Log[x]^3 + 2 x Sqrt[x + Log[x]^3]]
```

**Hard: an exponential under a quartic radicand.** This is case `cM-401-7` of
`benchmarks/264-mixed-integrals/corpus.tsv`:

```mathematica
In[39]:= Integrate[(-2 - 3 x + x^2)/Sqrt[3 E^x + x^2 + 2 x^3 + x^4], x, Method -> "Bronstein"]
Out[39]= Log[E^x] - 2 Log[x + x^2 + Sqrt[3 E^x + x^2 + 2 x^3 + x^4]]

In[40]:= Simplify[D[Log[E^x] - 2 Log[x + x^2 + Sqrt[3 E^x + x^2 + 2 x^3 + x^4]], x] - (-2 - 3 x + x^2)/Sqrt[3 E^x + x^2 + 2 x^3 + x^4]]
Out[40]= 0
```

The term `Log[E^x]` is the log of the tower monomial \(\theta = e^x\), coming
from a residue at a special place. It is kept as \(\log\theta\) and not simplified
to \(x\). The two differ by a locally constant \(2\pi i k\), so both are
antiderivatives.

**Not elementary, and how you are told.** With `Method -> "Bronstein"`, a
certificate leaves `Integrate` unevaluated and issues `Integrate::nonelem`
(*The integrand Sqrt[Log[x]] has no antiderivative elementary in x.*).
`Check` sees that message, and `Quiet` silences it. The *reason* is carried by the
qualified symbol `Integrate`Bronstein`, whose second element names the theorem:

```mathematica
In[41]:= Check[Integrate[Sqrt[Log[x]], x, Method -> "Bronstein"], Last[$MessageList]]
Out[41]= Integrate::nonelem

In[42]:= Integrate`Bronstein[Sqrt[x + Log[x]]/x, x]
Out[42]= {"not elementary", "no algebraic part: the Risch DE D b + s b = c has no solution ([B] Prop 2.15/2.18)"}
```

**Partial outcomes.** Some stops are neither an answer nor a certificate. These
are **Incomplete** (outside one simple radical extension: nested radicals, a
non-cyclic Kummer compositum, `Root`/`RootSum`) and **Unimplemented** (inside the
class, on a branch not written yet). Both return `{"implementation incomplete",
reason}` and issue `Integrate::incomplete`. A **Decline** (a non-elementary head,
an approximate number, a resource bound) is `{"failed", reason}` and is silent:

```mathematica
In[43]:= Check[Integrate[Sqrt[Log[x] + Sqrt[Log[x]]], x, Method -> "Bronstein"], Last[$MessageList]]
Out[43]= Integrate::incomplete

In[44]:= Integrate`Bronstein[Erf[x] Sqrt[Log[x]], x]
Out[44]= {"failed", "non-elementary function in the integrand"}
```

---

## 12. Interaction with neighbouring methods

**Inside the method**, the hand-offs are by field:

- no radical goes to RischTranscendental, through `brIntegrateTranscendental`. That
  tries the real `ArcTan` form first and falls back to `ParallelMixedTower` there,
  for at most `brOption["ArcTanFormTime"]` = 20 s;
- no kernel goes to `Trager`TragerIntegrate`;
- a single-kernel substitution goes to the cascade in \(u = \theta\);
- Shape B's base integrals go to Trager's `TragerIntegrateCurve`.

Each sibling's certificate becomes Bronstein's (`Trager: …`, `(Risch)`).

**In the cascade**, Trager (08b) and Bronstein (08c) split the radical integrands
between them with structural gates. `Integrate`CascadeGateQ` exposes them:

```mathematica
In[45]:= Integrate`CascadeGateQ["Bronstein", Sqrt[x + Log[x]], x]
Out[45]= True

In[46]:= Integrate`CascadeGateQ["Bronstein", Sin[x] Sqrt[Log[x]], x]
Out[46]= False

In[47]:= Integrate`CascadeGateQ["Trager", 1/Sqrt[1 + x^3], x]
Out[47]= True
```

The Bronstein gate (`cascade_gate_bronstein`, built on `cg_mixed_only`) admits only
`Plus`, `Times`, rational or integer `Power`, `Log`, powers of `E`, numbers, \(x\)
and `Constant` symbols. It also needs Shape A (a radical whose base contains a
`Log`/`Exp` of \(x\)) or Shape B (a radical of \(x\) together with a kernel). So a
trig integrand reaches the trig front end only with an explicit `Method ->
"Bronstein"`. The Trager gate needs a radical of \(x\) and nothing transcendental.

A **certificate does not end the cascade**. It sets `cascade_nonelem`, which skips
the remaining *elementary-only* stages, ParallelMixedTower (16) and
GeneralisedGoursat (17). The special-function stages still run, so an `Erfi` answer
is still found:

```mathematica
In[48]:= Integrate[Sqrt[Log[x]], x]
Out[48]= -1/2 Sqrt[Pi] Erfi[Sqrt[Log[x]]] + x Sqrt[Log[x]]

In[49]:= Integrate[Sqrt[x + Log[x]], x]
Out[49]= Integrate[Sqrt[x + Log[x]], x]
```

The certificate does have one more effect. When Linearity's term-by-term answer
introduces a special function (`Erf`, `Ei`, …) and \(f\) has a radical,
`lin_whole_decision` runs Bronstein on the *whole* integrand, with the cascade
budget, and keeps an elementary answer if it finds one. Splitting into terms can
break a cancellation between non-elementary terms.

!!! note "Why Bronstein runs so early"
    08b/08c run after the cheap radical specialists (03–08), and *before* Linearity,
    DerivativeDivides and RischTranscendental. On these shapes the general search
    stages only grind. The 2026-11-12 stress run found them hitting 60 s on
    integrands that Bronstein closes in under a second (comment at the
    `IP_TRAGER`/`IP_BRONSTEIN` call site in `src/calculus/integrate.c`).

---

## 13. Scope and how it fits the cascade

**Pinning.** `Integrate[f, x, Method -> "Bronstein"]` calls `try_bronstein`
(`src/calculus/integrate.c`). It runs the method **unbudgeted** and returns only an
antiderivative. A list result (certificate, incomplete, failed) leaves `Integrate`
unevaluated, with its message. `Integrate`Bronstein[f, x]` returns the list itself.
Both run under the async-defer and message-suppression regions, and the builtin
declines when another heavy method's region is already active.

**Cascade stage and budget.** In the Automatic cascade the stage is **`08c
Bronstein`** (`try_bronstein_cascade`). It is gated as in §12 and run under
`TimeConstrained` with **`$BronsteinCascadeBudget`**. That defaults to 10 s
(`BRONSTEIN_CASCADE_BUDGET_DEFAULT`). A positive number sets the budget, and
`Infinity` removes it. An expiry is a **deferral, not a decline**: the cascade sets
`bronstein_expired` and moves on. If no later elementary stage closes the integrand,
the method is **resumed with no budget at stage `17b Trager/Bronstein resumed`**
(`try_cascade_resumed`). That is after GeneralisedGoursat (17) and before
ParallelMixedSpecial (18), so an elementary answer still beats a special-function
one. Resumption happens only at the outermost `Integrate`, and not after a
certificate. The stage is skipped inside LogByParts' speculative sub-integrals
(`g_integrate_no_special`).

```mathematica
In[50]:= $BronsteinCascadeBudget
Out[50]= 10

In[51]:= Block[{$BronsteinCascadeBudget = 10.^-6}, Check[Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x], Last[$MessageList]]]
Out[51]= Integrate::nonelem
```

In `In[51]` the 08c attempt expires at once. Stages 09–18 run and decline, and the
resumed 17b run issues the same certificate as `In[17]`. To see this, run the session
with `MATHILDA_INTEGRATE_PROFILE=1`, which prints a per-stage table.

**Symbolic parameters.** `Method -> "Bronstein"` decides over \(\mathbb{Q}(a,
\dots)\). An answer holds outside a proper Zariski-closed set of parameter values,
and a certificate holds outside a countable set. The cascade admits parameters only
for the stages named in `Integrate`$CascadeParameters`. Its default is `{"Trager"}`,
because in the benchmark-258 A/B run Bronstein's parametric answers were often much
larger than a later stage's.

```mathematica
In[52]:= Integrate`$CascadeParameters
Out[52]= {"Trager"}

In[53]:= Integrate[(a + 1/x)/(2 Sqrt[a x + Log[x]]), x, Method -> "Bronstein"]
Out[53]= Sqrt[a x + Log[x]]

In[54]:= Integrate`CascadeGateQ["Bronstein", (a + 1/x)/(2 Sqrt[a x + Log[x]]), x]
Out[54]= False
```

**What it declines, and known limits.**

- Non-elementary heads, approximate numbers and `Abs`/piecewise functions are a silent
  `{"failed", …}`.
- Nested radicals, non-cyclic radical composita that the Galois and support splits do
  not decide, and general algebraic functions (`Root`, `RootSum`) are reported as
  Incomplete.
- Several remaining branches are reported as Unimplemented:
  - symbolic parameters together with \(\mathbb{Q}(i)\) or radical constants;
  - a component whose constant field would be a radical extension of \(k\);
  - in Shape B, a dependent kernel with a nonzero constant offset, constants other
    than rationals, a radical in the middle of the tower, and a logarithmic-derivative
    witness that needs an \(n\)-th root at level ≥ 2.

  `make check-bronstein-completeness` lists these sites against a ratchet.
- Two or more non-elementary support groups are left undecided, because the
  separation lemma is not proved.
- On benchmark 264 (500 class-M integrals), a benchmark against FriCAS
  (`benchmarks/BRONSTEIN_VS_FRICAS.md`) records 100% decided by `Method ->
  "Bronstein"`, against 0% for FriCAS 1.3.6. Across all its corpora, the record has no
  wrong answer and no false "no" from any Mathilda method.

---

Next: **[Goursat's pseudo-elliptic reduction, generalised](generalised-goursat.md)** · [All integration methods](index.md)
