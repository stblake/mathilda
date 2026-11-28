# Goursat's pseudo-elliptic reduction, generalised

`Method -> "GeneralisedGoursat"` integrates a rational function times **one radical
of a genus-1 curve**: \(F(t)/R(t)^p\) with \(p \in \{1/2, 1/3, 2/3, 1/4, 3/4\}\). Such
an integral is "elliptic" in appearance. Most of them are genuinely non-elementary,
but some, the **pseudo-elliptic** integrals, have elementary antiderivatives, and the
method finds them by exploiting the symmetries of the branch points:

```mathematica
In[1]:= Integrate[(t^2 - 1)/((t^2 + 1) Sqrt[t^4 + 1]), t, Method -> "GeneralisedGoursat"]
Out[1]= Sqrt[2] ArcTan[-1/(Sqrt[2] t) - t/Sqrt[2] + Sqrt[1 + t^4]/(Sqrt[2] t)]
```

Euler already knew this integrand. When the integral is not elementary, the method
says so, and it gives an honest *partial* answer: an elementary part plus a remainder
whose integral it has **proved** non-elementary.

```mathematica
In[2]:= Integrate[(t^3 + 1)^(1/3), t, Method -> "GeneralisedGoursat"]
Out[2]= 1/2 t (1 + t^3)^(1/3) + Inactive[Integrate][1/(2 (1 + t^3)^(2/3)), t]
```

The classical tool here is Goursat's 1887 reduction for square roots of cubics and
quartics. It decides pseudo-ellipticity by averaging the integrand over the
involutions that permute the branch points. The method generalises that reduction to
cube and fourth roots and makes it **root-free**: it never computes the roots of
\(R\), only rational covariants of \(R\). It also returns a three-valued verdict
(elementary, certified non-elementary, or undecided), and it never reports a failed
symmetry test as non-elementarity. The code is a function-for-function port, written
in Mathilda's own language (`src/internal/goursat/`), of the Python reference
implementation `goursat.py` that accompanies a 2026 preprint on this generalisation.
Since v0.6767 it is stage 17 of the `Automatic` cascade. It replaced the earlier C
method `GoursatAlgebraic`, which was deleted once the new method closed every integral
the old one closed.

---

## 1. The mathematical idea

### The curve and Liouville's theorem

Put \(y = R(t)^{1/n}\), so that \(y^n = R\), and write the integrand as
\(F(t)\,dt/y^k\) with \(p = k/n\). The differential lives on the curve
\(C : y^n = R(t)\). The method's scope is exactly the cases in which \(C\) has
**genus 1**. By Riemann–Hurwitz these are:

- \(n = 2\), \(\deg R \in \{3, 4\}\): four branch points (for a cubic, \(\infty\) is the fourth);
- \(n = 3\), \(\deg R \in \{2, 3\}\): three branch points of index 3, so \(2g - 2 = -6 + 3\cdot 2 = 0\);
- \(n = 4\), \(R = a(t-e)^4 + b\), a binomial quartic with an order-4 symmetry.

Liouville's theorem, specialised to an algebraic function field
\(K = \overline{\mathbb{Q}}(t, y)\), says that \(\int \omega\) is elementary if and only if

\[
\omega = dg + \sum_i c_i\,\frac{du_i}{u_i}, \qquad g, u_i \in K,\; c_i \text{ constant.}
\]

Split \(\omega\) by the classical kinds. A **first-kind** differential is holomorphic.
On a genus-1 curve these form a one-dimensional space, spanned by the elliptic
integral \(dt/y\). A **second-kind** differential has poles but no residues. A
**third-kind** differential has simple poles with non-zero residues. Hermite
reduction removes every exact part \(dg\), which leaves a unique reduced form:

- reduced form **zero**: \(\omega\) is exact, and the integral is algebraic;
- reduced form non-zero **with no residues** (first or second kind): the log terms of
  Liouville's form would need residue-free \(du/u\), so every \(u_i\) is constant.
  Then \(\omega\) would be exact, which contradicts the reduced form. So the integral is
  **certified non-elementary**;
- reduced form **with residues** (third kind): the integral is elementary exactly when
  the residue divisor \(\sum c_i P_i\) is, up to scaling, principal. On an elliptic
  curve that is a **torsion** condition in the Jacobian. The symmetry method can
  sometimes settle it, but not always.

### Pseudo-elliptic integrals and Goursat's involutions

A quartic \(R\) has four roots. There are three ways to pair them, and each pairing is
realised by a Möbius involution \(S_\theta(t) = (Nt - M)/(Lt - N)\) that swaps the two
roots of each pair. Together with the identity, these involutions form a Klein
four-group \(V_4\). The three \(S_\theta\) are indexed by the roots \(\theta\) of the
*resolvent cubic* of \(R\). For a cubic \(R\) the fourth branch point is \(\infty\), and
the involutions are indexed by the roots of \(R\) itself. Each \(S_\theta\) lifts to
the curve. Split \(F\) into its \(V_4\)-average and anti-invariant parts:

\[
F = F_0 + \sum_\theta F_\theta^-,\qquad
F_0 = \tfrac14\Bigl(F + \sum_\theta F\circ S_\theta\Bigr),\qquad
F_\theta^- = \tfrac12\bigl(F - F\circ S_\theta\bigr) \text{ (peeled off in turn).}
\]

The anti-invariant part \(F_\theta^-\,dt/y\) is invariant under a lift of \(S_\theta\)
that has fixed points, so it descends along \(X = t + S_\theta(t)\) to the quotient
curve \(v^2 = Q(X)\) with \(\deg Q \le 2\). That quotient is a **conic**, of genus 0,
so a rational parametrisation turns the piece into a rational integral, which is
always elementary. The average \(F_0\) is \(V_4\)-invariant. It is therefore a function
of the degree-4 invariant \(X = H/R\) (\(H\) is the Hessian covariant of \(R\)), and it
descends to the quotient of the curve by its 2-torsion. That quotient is again an
elliptic curve, isomorphic to \(C\) by multiplication by 2. **Goursat's criterion**
follows: the integral reduces entirely to conics, and so it is pseudo-elliptic, when
\(F_0 = 0\). The symmetry exposes pseudo-ellipticity because the anti-invariant parts
are pulled back from genus-0 curves and so never carry a period. Every possible
obstruction, the holomorphic part and any residues that are not torsion, is
concentrated in the \(V_4\)-average. Goursat also observed that
\(F_0\), a symmetric function of the \(\theta\), can be decided **without the roots**.

Two refinements follow Goursat's note. When the four branch points are
equianharmonic (\(j = 0\), invariant \(I(R) = 0\)), an order-3 Möbius map fixing a
rational branch point supplies a further reduction. When \(F_0\) has residues (third
kind), \(F_0\,dt/y\) becomes \(-\Phi(X)\,dX/Y\) on the curve
\(Y^2 = a_3X^3 + a_1X + a_0\), a square-root integral of the same shape, so the whole
reduction can be run again. This is the **second level**.

### Cube and fourth roots

For \(y^3 = R\) the symmetry group is generated by the order-3 Möbius map that cycles
the roots of \(R\) and fixes the two roots \(\gamma_1, \gamma_2\) of the Hessian \(H\),
together with the transpositions. All of it is expressed through the Hessian \(H\) and
the Jacobian covariant \(G\) of \(R\) as a binary cubic. The invariant field is
generated by \(x_0 = G/R\). The two components along the Hessian roots integrate through
the uniformisers \(u = y/(t-\gamma)\), and the odd part of the obstruction integrates
through \(w = H/y^2\). What remains is the residual, which the syzygy turns into
\(\Phi(w)\,dw/\sqrt{4w^3 - 27\,\mathrm{disc}(R)}\), a square-root integral on a
\(j = 0\) curve. For \(y^4 = a z^4 + b\) (\(z = t - e\)), the order-4 symmetry
\(z \mapsto iz\) splits \(F = \sum_j \varphi_j(z^4)\,z^j\). Two of the four components
are rational in \(u = y\) or \(u = y/z\). The other two live on lemniscatic curves and
form the residual.

### References

1. É. Goursat, *Note sur quelques intégrales pseudo-elliptiques*, Bulletin de la
   Société Mathématique de France **15** (1887), 106–120: the involution reduction,
   the root-free criterion, and the order-3 substitutions.
2. N. H. Abel, *Über die Integration der Differential-Formel \(\rho\,dx/\sqrt{R}\)…*,
   Crelle's Journal **1** (1826), 185–221: the first study of when such integrals are
   elementary.
3. P. L. Chebyshev's work of the 1860s on elementary integrals of
   \((x + A)\,dx/\sqrt{\text{quartic}}\), the source of the torsion example in §9.
4. G. H. Hardy, *The Integration of Functions of a Single Variable*, Cambridge Tracts
   **2**, 2nd ed., 1916: pseudo-elliptic integrals in the classical setting.
5. J. H. Davenport, *On the Integration of Algebraic Functions*, Lecture Notes in
   Computer Science **102**, Springer, 1981: the torsion question as a decision problem.
6. B. M. Trager, *Integration of Algebraic Functions*, PhD thesis, MIT, 1984: the
   complete algorithm behind `Method -> "Trager"` (§10).
7. M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed., Springer,
   2005, Ch. 2: the rational integrator that every reduction here ends in.
8. *A Generalisation of Goursat's Algorithm for Integration in Finite Terms*,
   preprint, 2026, with its reference implementation `goursat.py`: the cube- and
   fourth-root generalisation, root-free descent, and the three-valued verdict.

---

## 2. The front end: one radical, split into eigencomponents

Every example below runs in one session; start `./Mathilda` and type the `In` lines
in order. The front end, `integrateAlgebraic` in `GeneralisedGoursat.m` (exported as
`GoursatIntegrateAlgebraic`), finds the radicals \(R^{q}\) in \(f\). It insists on a
**single polynomial radicand** and \(n \in \{2,3,4\}\), substitutes
\(R^q \to y^{qn}\), and normalises \(f\) to \(G_0 + \sum_{j=1}^{n-1} G_j\,y^j\) in
\(\mathbb{Q}(t)[y]/(y^n - R)\) (`normalizeAlgebraic`). These are the eigencomponents
under \(y \mapsto \zeta_n y\). \(G_0\) is rational and goes straight to the rational
integrator. Each \(G_j y^j = G_j R / y^{n-j}\) goes to the driver `goursatIntegrate`
with \(p = (n-j)/n\). For \(n = 4\) and \(j = 2\), the component is a square-root
integral. Because the components are Galois conjugates of one another, a single
non-elementary component makes the whole integral non-elementary.

```mathematica
In[3]:= ga = GeneralisedGoursat`GoursatIntegrateAlgebraic[(t^3 + 1)^(1/3) + t^2/(t^3 + 1)^(1/3), t];
In[4]:= ga["Status"]
Out[4]= "non-elementary"
In[5]:= ga["Antiderivative"]
Out[5]= 1/2 t (1 + t^3)^(1/3) + 1/2 (1 + t^3)^(2/3)
In[6]:= ga["Residual"]
Out[6]= 1/(2 (1 + t^3)^(2/3))
```

The \(y^2\) component (\(t^2/y\)) closed to \(\tfrac12 y^2\). The \(y\) component left
the certified residual. An integrand outside the shape is a decline (`$Failed` from the
method symbol): here, a radicand of degree 2 (genus 0) and two different radicals.

```mathematica
In[7]:= Integrate`GeneralisedGoursat[1/Sqrt[t^2 + 1], t]
Out[7]= $Failed
In[8]:= Integrate`GeneralisedGoursat[Sqrt[t^3 + 1] + (t^3 + 1)^(1/3), t]
Out[8]= $Failed
```

## 3. Hermite reduction on the curve

`hermite` (`Hermite.m`, exported as `GoursatHermite[F, R, t, n, k]`) writes

\[
F = A'R + \bigl(1 - \tfrac{k}{n}\bigr) A R' + P + \frac{N}{D_s},
\qquad\text{i.e.}\qquad
\frac{F\,dt}{y^k} = d\bigl(A\,y^{n-k}\bigr) + \Bigl(P + \frac{N}{D_s}\Bigr)\frac{dt}{y^k},
\]

with \(\deg P \le \deg R - 2\), \(D_s\) squarefree and coprime to \(R\), and
\(\deg N < \deg D_s\). The poles of \(A\) are read off the factorisation of
\(\operatorname{den} F\): a pole at a branch point (a factor of \(R\)) is removed
entirely, and any other pole drops one order. After that a **single** linear solve
(`solveIdentity`) finds every coefficient. The result is `{A, P, N, Ds}`:

```mathematica
In[9]:= GeneralisedGoursat`GoursatHermite[1/t^3, t^3 - 1, t, 2, 1]
Out[9]= {1/(2 t^2), 1/4, 0, t}
In[10]:= GeneralisedGoursat`GoursatHermite[3 t^2/2, t^3 - 1, t, 2, 1]
Out[10]= {1, 0, 0, 1}
```

The first line says
\(\int dt/(t^3\sqrt{t^3-1}) = \sqrt{t^3-1}/(2t^2) + \tfrac14\int dt/\sqrt{t^3-1}\).
It reappears in §9 as a partial answer. The second line is exact: \(A = 1\), and
nothing is left over. The driver runs Hermite first. When the reduced form is already
0, it returns at once without any symmetry work.

## 4. Square roots: involutions, the trace, and conics

For \(n = 2\) the driver runs `order3Reduce` (when \(I(R) = 0\)) and then
`sqrtReduce` (`Sqrt.m`). `involutionFamily` builds the involution triple
\((L, N, M)\) as polynomials in a root \(\theta\) of the resolvent cubic, so no root is
computed. When that cubic splits over \(\mathbb{Q}\) or a quadratic field,
`involutions` evaluates the triple at each root:

```mathematica
In[11]:= GeneralisedGoursat`GoursatInvolutions[(t^2 - 1) (t^2 - 4), t]
Out[11]= {{1, 0, -2}, {1, 0, 2}, {0, 1, 0}}
In[12]:= GeneralisedGoursat`GoursatInvolutions[t^4 + 1, t]
Out[12]= {{1, 0, -1}, {0, 1, 0}, {1, 0, 1}}
```

That is \(S = 2/t,\ -2/t,\ -t\) for \((t^2-1)(t^2-4)\), and
\(S = 1/t,\ -t,\ -1/t\) for \(t^4+1\). Goursat's criterion is `goursatF0`. It computes
\(F_0\) as a **trace over the resolvent cubic**:
\(\operatorname{Tr}\bigl(\mathrm{num}(\Theta)\,\mathrm{adj}(\mathrm{den}(\Theta))\bigr)/\det(\mathrm{den}(\Theta))\),
where \(\Theta\) is the companion matrix. This is rational arithmetic only.

```mathematica
In[13]:= GeneralisedGoursat`GoursatF0[(t^2 - 1)/(t^2 + 1), t^4 + 1, t]
Out[13]= 0
In[14]:= GeneralisedGoursat`GoursatF0[t^2, (t^2 - 1) (t^2 - 4), t]
Out[14]= (4 + t^4)/(2 t^2)
```

Euler's integrand of `In[1]` has \(F_0 = 0\), so it is pseudo-elliptic. For
\(t^2/\sqrt{(t^2-1)(t^2-4)}\) the average survives, and §9 shows that this integral is
certified non-elementary. Each anti-invariant piece goes to `goursatPiece` and then
`conicPiece`. Those two functions descend \(F^-\) and the radicand along
\(X = t + S(t)\) (`descend`: polynomial remainders modulo \(N(t) - x\,D(t)\), no
inversion) and parametrise the conic (`conicUniformizer`: through a rational point, or
by an Euler substitution). The rational integrand they produce goes to `ratInt`.

```mathematica
In[15]:= Integrate[(t^2 - 2)/(t Sqrt[(t^2 - 1) (t^2 - 4)]), t, Method -> "GeneralisedGoursat"]
Out[15]= 2 ArcTanh[2/Sqrt[4 - 5 t^2 + t^4] - (3 t)/Sqrt[4 - 5 t^2 + t^4] + t^2/Sqrt[4 - 5 t^2 + t^4]]
```

**The order-3 substitution.** \(R = t^3 - 1\) is equianharmonic, and Goursat's §4
example uses that symmetry. `order3Reduce` takes an order-3 Möbius map fixing a
rational branch point \(r\) and a second point \(r'\). For a cubic \(R\), \(r = \infty\)
and \(r' = -b/(3a)\), here \(0\); for a quartic, \(r'\) comes from the Hessian of
\(R/(t-r)\). The map sets \(z = (t-r)/(t-r')\) and \(X = z^3\), splits
\(F_0 = \varphi_0(X) + \varphi_1(X)z + \varphi_2(X)z^2\), and integrates the
\(\varphi_1\) component on a conic. The involutions handle the rest:

```mathematica
In[16]:= s1 = Integrate[(t - 1)/((t + 2) Sqrt[t^3 - 1]), t, Method -> "GeneralisedGoursat"]
Out[16]= -2/3 ArcTan[1/3 Sqrt[-1 + t^3]] + 2/3 ArcTan[Sqrt[-1 + t^3]/(-1 + t)] + (-1/3*I) Log[-3 + I Sqrt[3] - ((8*I) Sqrt[-1 + t^3])/(1 + I Sqrt[3] + 2 t) + (8 (-1 + t^3))/(1 + I Sqrt[3] + 2 t)^2] + (1/3*I) Log[-3 + I Sqrt[3] + ((8*I) Sqrt[-1 + t^3])/(1 + I Sqrt[3] + 2 t) + (8 (-1 + t^3))/(1 + I Sqrt[3] + 2 t)^2]
In[17]:= PossibleZeroQ[D[s1, t] - (t - 1)/((t + 2) Sqrt[t^3 - 1])]
Out[17]= True
```

**An irreducible resolvent cubic.** When the resolvent cubic is irreducible over
\(\mathbb{Q}\), the criterion is still decided over \(\mathbb{Q}\) by the trace.
`cubicFieldReduce` (`CubicField.m`) then carries out the reduction over
\(\mathbb{Q}(\theta_1)\), \(\theta_1\) = `Root[res, 1]`. It returns
`RootSum[res, piece(#)/2 &]`, or the three conjugate pieces, but only after the
formula has been checked exactly, and only within a 10 s budget (`cubicFieldBudget`).
The reference implementation leaves this case unevaluated. For
\(R = t^4 + t + 1\), the anti-invariant part of \(1/(t-2)\) closes, but \(1/(t-2)\)
itself is undecided, because its average is of the third kind:

```mathematica
In[18]:= fc = Together[1/(t - 2) - GeneralisedGoursat`GoursatF0[1/(t - 2), t^4 + t + 1, t]]
Out[18]= (-99 - 240 t - 120 t^2 + 244 t^3 + 160 t^4)/(4 (-2 + t) (-73 - 100 t + 102 t^2 + 127 t^3))
In[19]:= rc = GeneralisedGoursat`GoursatReduce[fc, t^4 + t + 1, t, 1/2];
In[20]:= rc["Status"]
Out[20]= "elementary"
In[21]:= GeneralisedGoursat`GoursatVerify[rc, fc, t]
Out[21]= True
In[22]:= GeneralisedGoursat`GoursatReduce[1/(t - 2), t^4 + t + 1, t, 1/2]["Status"]
Out[22]= "undecided"
```

## 5. Cube roots: covariants instead of roots

`cbrtReduce` (`Cbrt.m`) needs only the two covariants
\(H = (b^2 - 3ac)t^2 + (bc - 9ad)t + (c^2 - 3bd)\) and \(G = 3H'R - 2HR'\)
(`GoursatCubicCovariants`). The only irrationalities it introduces are the roots of
\(H\), which lie in \(\mathbb{Q}(\sqrt{-3\,\mathrm{disc}\,R})\). A linear \(H\) has
\(\infty\) as its second root. `coords` writes \(F\) in a basis of \(\mathbb{Q}(t)\)
over \(\mathbb{Q}(x_0)\) (for \(k = 1\): \(\{1/H, t/H, H/R\}\)).

```mathematica
In[23]:= GeneralisedGoursat`GoursatCubicCovariants[t^3 + 1, t]
Out[23]= {-9 t, -27 + 27 t^3}
```

Here the Hessian roots are \(0\) and \(\infty\), so the uniformisers are \(y/t\) and
\(y\). The \(\mathrm{Log}[-1 + y/t]\) terms below come from the first one:

```mathematica
In[24]:= Integrate[(t^3 + 1)^(2/3), t, Method -> "GeneralisedGoursat"]
Out[24]= 1/3 t (1 + t^3)^(2/3) - (2 ArcTan[1/Sqrt[3] + (2 (1 + t^3)^(1/3))/(Sqrt[3] t)])/(3 Sqrt[3]) - 2/9 Log[-1 + (1 + t^3)^(1/3)/t] + 1/9 Log[1 + (1 + t^3)^(1/3)/t + (1 + t^3)^(2/3)/t^2]
In[25]:= Integrate[1/(t^3 - 1)^(1/3), t, Method -> "GeneralisedGoursat"]
Out[25]= -ArcTan[1/Sqrt[3] + (2 (-1 + t^3)^(1/3))/(Sqrt[3] t)]/Sqrt[3] - 1/3 Log[-1 + (-1 + t^3)^(1/3)/t] + 1/6 Log[1 + (-1 + t^3)^(1/3)/t + (-1 + t^3)^(2/3)/t^2]
```

## 6. Fourth roots: the binomial quartic

`qrtReduce` (`Qrt.m`) applies only when `quarticBinomial` recognises
\(R = a(t-e)^4 + b\). It splits \(F = \sum_j \varphi_j(z^4) z^j\) and integrates the
\(j = 3\) component through \(u = y\) and the \(j = 0\) component (for \(k = 1\); \(j = 2\)
for \(k = 3\)) through \(u = y/z\):

```mathematica
In[26]:= Integrate[1/(t^4 - 1)^(1/4), t, Method -> "GeneralisedGoursat"]
Out[26]= -1/2 ArcTan[(-1 + t^4)^(1/4)/t] + 1/2 ArcTanh[(-1 + t^4)^(1/4)/t]
```

## 7. The verdict: `classifyReduced` and the second level

After the symmetry step, the driver Hermite-reduces the residual again and calls
`classifyReduced[P, N, R, t, n, k]` (exported as `GoursatClassify`):

- \(P = N = 0\) gives `"zero"`, so the integral is elementary;
- \(N \ne 0\) gives `"third-kind"`, simple poles off the branch locus;
- if \(\infty\) is a branch point (\(dk \not\equiv 0 \bmod n\)), the result is
  `"second-kind"`. Otherwise the code computes the residue of \(P\,R^{-k/n}\,dt\) at
  infinity from a series expansion, and the answer is `"second-kind"` if that residue
  is 0 and `"third-kind"` otherwise.

The full reduction is `GoursatReduce[F, R, t, p]`. Its association carries `"Status"`,
`"Antiderivative"` (in \(t\) and the symbol `y`), `"Residual"`, `"Kind"` and a `"Log"`
of the steps taken:

```mathematica
In[27]:= GeneralisedGoursat`GoursatReduce[t^2 + 1, t^3 + 1, t, 2/3]
Out[27]= <|"Status" -> "non-elementary", "Antiderivative" -> y, "Residual" -> 1, "Kind" -> "second-kind", "n" -> 3, "k" -> 2, "R" -> 1 + t^3, "y" -> y, "Log" -> {<|"hermiteAlgebraicPart" -> 1, "hermiteReduced" -> 1|>}|>
In[28]:= GeneralisedGoursat`GoursatClassify[0, 1, t^3 - 1, t, 2, 1]
Out[28]= "third-kind"
In[29]:= GeneralisedGoursat`GoursatClassify[t, 0, t^4 + 10 t^2 - 96 t - 71, t, 2, 1]
Out[29]= "third-kind"
```

`In[27]` reads as follows: \(\int (t^2+1)\,dt/y^2 = y + \int dt/y^2\), and
\(dt/(t^3+1)^{2/3}\) is holomorphic on the curve, so the remainder is proved
non-elementary. `In[29]` is Chebyshev's integrand. It has residues at the two points
over \(\infty\), so the first level cannot decide it. A `"third-kind"` residual sends
the driver to the **second level**: `sqrtSecondLevel` (multiplication by 2, at most
two levels, `maxDepth[] = 2`) or `cbrtSecondLevel` (the \(j = 0\) square-root
integral). Chebyshev's integral closes there:

```mathematica
In[30]:= gc = GeneralisedGoursat`GoursatReduce[t, t^4 + 10 t^2 - 96 t - 71, t, 1/2];
In[31]:= {gc["Status"], gc["Kind"]}
Out[31]= {"elementary", "zero"}
In[32]:= Last[gc["Log"]]
Out[32]= <|"secondLevel" -> "elementary", "PhiResidual" -> 0|>
```

A third-kind residual that the second level does not resolve is **undecided**, and
the method declines. For example:

```mathematica
In[33]:= GeneralisedGoursat`GoursatReduce[1, t^3 + 3 t + 1, t, 1/3]["Status"]
Out[33]= "undecided"
In[34]:= Integrate`GeneralisedGoursat[(1 - t^3)^(1/3)/(2 + t), t]
Out[34]= $Failed
```

!!! note "Parameters at the second level"
    Over \(\mathbb{Q}(\text{params})\) the second-level integrands grow at every
    descent. `specialisedUndecidedQ` first runs the second level at two rational
    parameter points (10 s each). If both end undecided, the parametric chain is not
    attempted and the reduction ends undecided. This produces a decline, never a
    certificate.

## 8. Verification and deferred integration

Every answer is written in \(t\) and the single radical \(y\). It is then verified
**exactly** by formal differentiation with \(y' = R'/(n\,y^{n-1})\). `Verify.m`
reduces each term to a coefficient vector in \(\mathbb{Q}(t)[y]/(y^n - R)\). It
differentiates a `RootSum` term by Newton power sums, without collapsing it, and a
nested `RootSum` by a companion-matrix trace. There is no numerical fallback. The
verifier rejects a tampered answer:

```mathematica
In[35]:= GeneralisedGoursat`GoursatVerify[gc, t, t]
Out[35]= True
In[36]:= GeneralisedGoursat`GoursatVerify[Append[gc, "Antiderivative" -> 2 gc["Antiderivative"]], t, t]
Out[36]= False
```

The `Integrate` entry `GoursatIntegrate[f, x]` runs the reduction with
`$ggDefer = True`. Each rational integration (`ratInt`, in `RatInt.m`) is recorded and
left as a placeholder `ggDeferred[id][m]`, because the verdict depends only on the
residuals. An undecided reduction therefore integrates nothing.
(`(2 + x)/((1 + x + x^2) (2 + x^3)^(1/3))` went from 24–28 s to 0.5 s.) For a decided
answer, `verifyDeferred` checks it **before** the pieces are integrated, by the chain
rule: a piece's derivative is \(\rho(m)\,m'(t)\). Then `resolveAnswer` computes the
pieces. A piece whose integrand is the Galois conjugate of one already integrated takes
the conjugate antiderivative, after a check. `ratInt` itself tries
`Integrate[ρ, m, Method -> "BronsteinRational"]` (4 s), then its own Hermite plus
`RootSum`-over-the-norm integrator (`ratIntAlg`). It accepts a candidate only after
`ratOK` has verified it.

---

## 9. Worked examples, graded

**Single radical powers.** Hermite alone closes these:

```mathematica
In[37]:= Integrate[t^3/(t^4 - 1)^(1/4), t, Method -> "GeneralisedGoursat"]
Out[37]= 1/3 (-1 + t^4)^(3/4)
```

**A Klein-group integral, checked by `Simplify`:**

```mathematica
In[38]:= s2 = Integrate[(t^2 + 1)/(t Sqrt[t^4 + t^2 + 1]), t, Method -> "GeneralisedGoursat"]
Out[38]= -ArcTanh[-t^2 + Sqrt[1 + t^2 + t^4]] - 1/2 Log[-1 + 2 (-t^2 + Sqrt[1 + t^2 + t^4])]
In[39]:= Simplify[D[s2, t] - (t^2 + 1)/(t Sqrt[t^4 + t^2 + 1])]
Out[39]= 0
```

**Cube roots with a rational cofactor.** This integrand is from a benchmark set by
Welz, and the logarithmic part comes out as a `RootSum`:

```mathematica
In[40]:= s3 = Integrate[(t^3 + 3)^(1/3)/(t^5 (t^6 + 2)), t, Method -> "GeneralisedGoursat"]
Out[40]= -(3 + t^3)^(4/3)/(24 t^4) + RootSum[11/2 - 2 #1^3 + #1^6 &, Log[(3 + t^3)^(1/3)/t - #1] (1/36 #1 - 1/36 #1^4) &]
In[41]:= PossibleZeroQ[D[s3, t] - (t^3 + 3)^(1/3)/(t^5 (t^6 + 2))]
Out[41]= True
In[42]:= s4 = Integrate[1/(t (t^2 - 1)^(1/3)), t, Method -> "GeneralisedGoursat"]
Out[42]= -ArcTan[1/Sqrt[3] + 2/(Sqrt[3] (-1 + t^2)^(2/3)) + (2 t^2)/(3 Sqrt[3] (-1 + t^2)^(2/3))]/(2 Sqrt[3]) - 1/6 Log[-3 + (3 + t^2)/(-1 + t^2)^(2/3)] + 1/12 Log[9 + (3 (3 + t^2))/(-1 + t^2)^(2/3) + (3 + t^2)^2/(-1 + t^2)^(4/3)] + (3*I) Sqrt[3] RootSum[-I Sqrt[3] + 9 #1^3 &, Log[(-1 + t^2)^(1/3)/(-I Sqrt[3] + t) - #1]/(27 #1) &] - (3*I) Sqrt[3] RootSum[I Sqrt[3] + 9 #1^3 &, Log[(-1 + t^2)^(1/3)/(I Sqrt[3] + t) - #1]/(27 #1) &]
In[43]:= PossibleZeroQ[D[s4, t] - 1/(t (t^2 - 1)^(1/3))]
Out[43]= True
```

The last answer is correct but not compact, because the method's uniformisers are not
the ones that a human would choose. §10 shows a much shorter answer from an earlier
stage.

**Chebyshev's torsion example** closes at the second level (§7). The answer is
verified, but it is very large, because of the back-substitution
\(X \to H/R\), \(Y \to T/(Ry)\):

```mathematica
In[44]:= LeafCount[Integrate[t/Sqrt[t^4 + 10 t^2 - 96 t - 71], t, Method -> "GeneralisedGoursat"]]
Out[44]= 56643
```

**Not elementary: a certificate.** When the elementary part is 0, `Integrate` with an
explicit `Method` stays unevaluated. The method symbol returns the certificate
`{"not elementary", partial, residual}`, where `f = D[partial, x] + residual` and the
integral of `residual` is proved non-elementary:

```mathematica
In[45]:= Integrate[1/Sqrt[t^3 - 1], t, Method -> "GeneralisedGoursat"]
Out[45]= Integrate[1/Sqrt[-1 + t^3], t, Method -> "GeneralisedGoursat"]
In[46]:= Integrate`GeneralisedGoursat[1/Sqrt[t^3 - 1], t]
Out[46]= {"not elementary", 0, 1/Sqrt[-1 + t^3]}
In[47]:= Integrate`GeneralisedGoursat[t^2/Sqrt[(t^2 - 1) (t^2 - 4)], t]
Out[47]= {"not elementary", 0, t^2/Sqrt[4 - 5 t^2 + t^4]}
```

**Partial answers.** When the elementary part is non-zero, an explicit `Method`
returns `partial + Inactive[Integrate][residual, x]`. The residual is already
Hermite-reduced, so a second pass over it would find nothing more.

```mathematica
In[48]:= Integrate[(t^2 + 1)/(t^3 + 1)^(2/3), t, Method -> "GeneralisedGoursat"]
Out[48]= (1 + t^3)^(1/3) + Inactive[Integrate][1/(1 + t^3)^(2/3), t]
In[49]:= Integrate[1/(x^3 Sqrt[x^3 - 1]), x, Method -> "GeneralisedGoursat"]
Out[49]= Sqrt[-1 + x^3]/(2 x^2) + Inactive[Integrate][1/(4 Sqrt[-1 + x^3]), x]
```

`Inactive`, not `Integrate`: a pinned method runs alone. An active
`Integrate[residual, x]` would send the remainder to the `Automatic` cascade, and a
special-function term (here a `Hypergeometric2F1` of \(x^3\)) would come back.

---

## 10. Interaction with neighbouring methods

**Trager comes first.** The complete algorithm for algebraic integrands is
[`"Trager"`](trager.md), cascade stage **08b**. It runs much earlier than
stage 17: after the cheap radical stages (`LinearRadicals` … `ChebychevAlgebraic`)
and before the general search stages, under `$TragerCascadeBudget` (10 s). Trager
decides the same integrands by the full algorithm: an integral basis, then a torsion
test on the residue divisor (by reduction modulo primes). So on many inputs the
cascade never reaches GeneralisedGoursat:

```mathematica
In[50]:= Integrate[(t^2 - 1)/((t^2 + 1) Sqrt[t^4 + 1]), t]
Out[50]= -ArcTan[(Sqrt[2] t)/Sqrt[1 + t^4]]/Sqrt[2]
In[51]:= LeafCount[Integrate[t/Sqrt[t^4 + 10 t^2 - 96 t - 71], t]]
Out[51]= 161
```

Trager's answer to Chebyshev's integral has 161 leaves, against 56,643 for the pinned
method (`In[44]`). An integrand that GeneralisedGoursat leaves **undecided** is decided
by Trager. For `(1 - t^3)^(1/3)/(2 + t)` from `In[34]`, Trager returns a certificate
in about 0.3 s ("residue divisor of infinite order: its orders modulo 5 and 11
disagree"). When Trager certifies an integrand non-elementary, the cascade skips the
remaining elementary-only stages, stage 17 among them, and goes on to the
special-function stages. A cheaper stage can also close an integrand before either
method runs. Here `ChebychevAlgebraic` (stage 06) gives the compact form that `In[42]`
lacked:

```mathematica
In[52]:= Integrate[1/(t (t^2 - 1)^(1/3)), t]
Out[52]= 1/2 Sqrt[3] ArcTan[-1/Sqrt[3] + (2 (-1 + t^2)^(1/3))/Sqrt[3]] - 1/2 Log[1 + (-1 + t^2)^(1/3)] + 1/4 Log[1 - (-1 + t^2)^(1/3) + (-1 + t^2)^(2/3)]
```

**GeneralisedGoursat catches Trager's timeouts.** Trager's integral basis is expensive
on cube-root curves with large cofactors. On the Welz integrand of `In[40]`, a pinned
`Method -> "Trager"` took 49 s for a 40,986-leaf answer; GeneralisedGoursat took
0.03 s for 77 leaves. In the cascade, Trager's budget expires, the stages in between
decline, and stage 17 closes the integrand. To see this without waiting the full 10 s,
lower Trager's budget:

```mathematica
In[53]:= $TragerCascadeBudget = 2;
In[54]:= Integrate[(t^3 + 3)^(1/3)/(t^5 (t^6 + 2)), t] === s3
Out[54]= True
In[55]:= $TragerCascadeBudget =.
```

If nothing closes the integrand by then, Trager (and Bronstein) are **resumed with
no budget** at stage **17b**, right after GeneralisedGoursat and before
`ParallelMixedSpecial`. An elementary answer from either method is preferred to a
special-function one. A benchmark of 1,183 integrals (`benchmarks/265-goursat-stress/`,
`report/goursat_vs_trager.pdf`) gives the following counts:

| | verified elementary | certified non-elementary | unverified by the checker | timeout (60 s) | wrong |
|---|---|---|---|---|---|
| GeneralisedGoursat | 819 | 143 | 112 | 23 | 0 |
| Trager | 746 | 207 | 0 | 228 | 0 |

GeneralisedGoursat has the edge on the cube-root families (`cbrt-symmetric`,
`cbrt-mixed`, `pseudoelliptic-cbrt`, `welz`). Trager has the edge on the
`cbrt-second-level` family, where GeneralisedGoursat's 73 answers are ones that
`PossibleZeroQ` could not verify, and on most of the square-root families.

**A certificate is a decline in the cascade.** Stage 17 takes only an elementary
answer. A partial answer would block `ParallelMixedSpecial` (stage 18), which follows
and supplies the special-function form:

```mathematica
In[56]:= Integrate[1/(x^3 Sqrt[x^3 - 1]), x]
Out[56]= -(Sqrt[1 - x^3] Hypergeometric2F1[1/2, -2/3, 1/3, x^3])/(2 x^2 Sqrt[-1 + x^3])
```

The special-function form is a single \({}_2F_1\) of \(x^3\), the closed form of a
Chebyshev binomial \(x^m(a+bx^n)^p\). It differs from the pinned partial answer
in `In[49]` by a constant on each real interval: the \({}_2F_1\) absorbs both the
elementary part and the remaining \(\int dx/(4\sqrt{x^3-1})\). The factor
\(\sqrt{1-x^3}/\sqrt{x^3-1}\) is \(\pm i\), constant on each side of \(x=1\).

!!! note "Why the search stages stay out of its way"
    For an integrand with a radical of a polynomial of degree \(\ge 3\)
    (`has_pseudoelliptic_radical`), `Linearity`'s product split and
    `DerivativeDivides`' search are curtailed, and `ParallelMixedTower` (stage 16)
    is skipped. On this shape they only spend time before declining (45 s for
    `(t^4+2t^3-4)/(t^2 Sqrt[(t^2-1)(t^2-4)])` in PMT), so the integrand reaches
    stage 17 promptly.

---

## 11. Scope and how it fits the cascade

- **Pinning.** `Integrate[f, x, Method -> "GeneralisedGoursat"]` (C:
  `try_generalised_goursat`) runs only this method. It returns an antiderivative,
  `partial + Inactive[Integrate][residual, x]` (for a certificate with a non-zero
  partial part), or stays unevaluated. The method symbol
  ``Integrate`GeneralisedGoursat[f, x]`` returns the package's answer unchanged,
  including `{"not elementary", partial, residual}` and `$Failed`. The package is
  loaded lazily on first use. Its building blocks are exported from the
  `GeneralisedGoursat`` context (`GoursatReduce`, `GoursatIntegrateAlgebraic`, `GoursatHermite`, `GoursatClassify`,
  `GoursatF0`, `GoursatInvolutions`, `GoursatCubicCovariants`,
  `GoursatQuarticCovariants`, `GoursatDescend`, `GoursatCoords`, `GoursatNormalize`,
  `GoursatVerify`, `GoursatRationalIntegrate`).
- **Cascade stage.** The profile label is **17 GeneralisedGoursat** (`try_goursat`).
  It runs after 16 ParallelMixedTower and before 17b Trager/Bronstein resumed and
  18 ParallelMixedSpecial. It is skipped when an earlier stage has certified the
  integrand non-elementary, and inside a speculative `LogByParts` sub-integral. A
  structural gate (`gg_radical_shape`) admits only integrands carrying
  \(R^{k/n}\), \(n \in \{2,3,4\}\), with \(\deg R \ge 3\) for \(n = 2\) and \(\ge 2\)
  otherwise, so the package is not even loaded for other integrands.
- **Budgets.** ``Integrate`$GeneralisedGoursatBudget`` (default **30 s**) bounds the
  method symbol and the pinned method. ``Integrate`$GeneralisedGoursatCascadeBudget``
  (default **10 s**) bounds stage 17. Set either to `Infinity` for no limit; a value
  that is not a positive number means the default. The call is wrapped in
  `TimeConstrained[…, budget, $Failed]` with messages muted. A timed-out stage 17 is
  a plain decline and is **not** resumed (only Trager and Bronstein are, at 17b).
  Inner bounds are 4 s per rational-integration candidate, 10 s for the cubic-field
  reduction, and 10 s per parameter specialisation.
- **What it declines.** It declines radicands of genus 0 or genus \(\ge 2\)
  (`1/Sqrt[t^5 + 1]`), a non-binomial fourth-root quartic, more than one radicand, a
  non-squarefree \(R\), undecided third-kind residuals, any answer that fails exact
  verification, and any answer that still contains an unevaluated integral. In the
  cascade it also declines every certificate.
- **Known limits.** Answers can be far larger than Trager's (`In[44]` against
  `In[51]`) or than a cheaper stage's (`In[42]` against `In[52]`). Third-kind residuals
  that the second level does not resolve are left to Trager. The cubic-field
  reduction can exhaust its budget and decline. On benchmark 265, 112 verified-by-the-
  package answers could not be confirmed by `PossibleZeroQ`, and 23 cases timed out.
  ``GeneralisedGoursat`$GoursatDebug = True`` prints each stage's name and wall time
  to stderr.

---

Next: **[Parallel integration over a mixed tower](parallel-mixed-tower.md)** · [All integration methods](index.md)
