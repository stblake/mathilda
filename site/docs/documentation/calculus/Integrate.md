# Integrate

!!! warning "Status: Partial"
    implemented with documented limitations or caveats; some argument forms fall through to symbolic/unevaluated output.

## Description

**`Integrate[f, x]`**

gives the indefinite integral of f with respect to x.

**`Integrate[f, {x, xmin, xmax}]`**

gives the definite integral by the

**`Integrate[f, {x, xmin, xmax}, {y, ymin, ymax}, ...]`**

gives the iterated

**`Integrate[f, {x, y, ...} \[Element] reg]`**

integrates over a region (ImplicitRegion,

**`Integrate[f, x, Method -> "<name>"]`**

dispatches directly to a single

**`Integrate[f, x, TimeConstraint -> t]`**

gives the cascade a budget of t

<details>
<summary>Notes</summary>

fundamental theorem of calculus (Method -\> "NewtonLeibniz"). multiple integral (innermost/last spec integrated first; inner bounds may depend on outer variables).  See also Integrate\`SingularPoints. Rectangle, Cuboid, Disk, Ball, ...) as the iterated integrals of its Reduce cells. Options: Assumptions (an assumption on the variable of integration is dropped: the variable is bound), GenerateConditions, PrincipalValue, GeneratedParameters, Method, TimeConstraint; contradictory assumptions give Integrate::cas. subroutine, bypassing the default cascade.  Accepted method names:

```text
"Automatic"          — the full dispatch cascade (default)
```

"BronsteinRational"  — Integrate\`BronsteinRational (polynomial / rational) "DerivativeDivides"  — Integrate\`DerivativeDivides (substitution u(x); direct + Eliminate/Solve)

```text
"LinearRadicals"     — Integrate`LinearRadicals (rationalise radicals of a x + b)
```

"QuadraticRadicals"  — Integrate\`QuadraticRadicals (Euler substitution for Sqrt\[a x^2 + b x + c\]) "LinearRatioRadicals" — Integrate\`LinearRatioRadicals (rationalise radicals of (a x + b)/(c x + d)) "ChebychevAlgebraic" — Integrate\`ChebychevAlgebraic (binomial x^p (a x^r + b)^q via Chebychev's theorem) "GeneralisedGoursat" — Integrate\`GeneralisedGoursat (pseudo-elliptic F/R^p, p in {1/2,1/3,2/3,1/4,3/4}: the root-free generalisation of Goursat's reduction, with an honest verdict; src/internal/goursat) "GeneralisedGunther" — Integrate\`GeneralisedGunther (f R^(-m/n), any n: Guenther's substitution u = A/(B y^j) found by residues and a Pade reconstruction; verified; src/internal/gunther) "LaurentPolynomialReduction" — Integrate\`LaurentPolynomialReduction (radical integrands f r^(n/m): the Laurent polynomial substitution u = r/z^(wm), or one polynomial square root, reducing to a rational integral (arXiv:2004.04910); verified exactly; a partial answer is F + Inactive\[Integrate\]\[g, x\]; Method only, not a cascade stage; src/internal/laurent)

```text
"Weierstrass"        — Integrate`Weierstrass (continuous tan(x/2) / tanh(x/2) substitution)
"RischTranscendental"       — Integrate`RischTranscendental (recursive transcendental Risch; correct by construction)
"PolyLogLadder"      — Integrate`PolyLogLadder (R(x) Log[a x + b]^k, R rational, in polylogarithms by
                      partial fractions and the PolyLog ladder; also polynomial x rational trig/exp)
"Holonomic"          — Integrate`Holonomic (x^alpha L(x) x monomials in Bessel/Airy/trig kernels by a
                      rational ansatz in their differential module; upper degree bound heuristic)
```

"BesselHypergeometric" — Integrate\`BesselHypergeometric (x^m Z1(b x^p) \[Z2(b x^p)\], Z a Bessel function, as HypergeometricPFQ/MeijerG; runs after Holonomic under Automatic)

```text
"CRCTable"           — Integrate`CRCTable (lazy-loaded CRC integral table)
"GRTable"            — the Gradshteyn & Ryzhik table (lazy-loaded; also on definite integrals)
```

"ParallelMixedTower" — Integrate\`ParallelMixedTower (parallel Risch-Norman over a simple radical in a mixed transcendental tower; Blake II) "ParallelMixedSpecial" — Integrate\`ParallelMixedSpecial (the same over a mixed tower with special-function kernels: Ei, li, erf, incomplete Gamma, Si, Ci, elliptic F/E/Pi)

```text
"Trager"             — Integrate`Trager (Trager 1984: algebraic functions over Qbar -- one radical, several or nested radicals, Surd, plane curves;
                      decides elementarity, torsion by reduction mod p; also an Automatic cascade stage)
"TragerKauers"       — Integrate`TragerKauers (the same with Kauers' 2008 Groebner heuristic for the log part)
"Groebner"           — Integrate`Groebner (the Groebner decision procedure for the log part on a one-point model: Q-basis
                      residue divisors as ideals, two-prime orders, the weighted-order principality test; no fallback)
"Bronstein"          — Integrate`Bronstein (Bronstein 1990: algebraic functions over a Log/Exp tower; decides elementarity)
"Bertrand"           — Integrate`Bertrand (Bertrand 1994: hyperelliptic y^2 = f(x), Cantor arithmetic; decides
                      elementarity for one square root over Q of genus >= 1; an Automatic stage before Trager)
"Undefined"          — Integrate`Undefined (unknown functions u[x], u'[x]; Roach §1.7)
"NewtonLeibniz"       — real definite integrals via F(b)-F(a) (implicit for the {x,a,b} form)
"LineIntegral"        — complex contour integrals (implicit for the {x,z0,...,zn} form)
"Residue"             — improper/periodic real definite integrals by the residue theorem
("ContourResidue")     (rational/Fourier on (-Inf,Inf), rational-in-Sin/Cos over a period,
                      principal values, even half-lines): Integrate`ContourResidue;
                      tried before NewtonLeibniz under Automatic
"DiffUnderInt"         — parameter-dependent definite integrals by differentiation under the
```

("DifferentiationUnderIntegral") integral sign (Feynman's trick): Integrate\`DiffUnderInt; Laplace/Fourier, sinc, and even-rational half-line families; tried after Residue and NewtonLeibniz in the definite cascade "RamanujanMasterTheorem" — half-line Int\_0^Inf x^(s-1) f(x) dx by the Mellin transform /

```text
("Mellin")              Ramanujan Master Theorem: Integrate`RamanujanMasterTheorem;
                      exp/Gaussian/algebraic/Cos/Sin/ArcTan/Log/BesselJ/pFq/PolyLog
                      kernels (monomial x^k substitution; Erf, incomplete Gamma, BesselJ^2
                      reduced to pFq); also the exp-geometric kernel 1/(E^(c x)+g)
                      (Bose-Einstein / Fermi-Dirac -> Gamma*PolyLog), a Frullani pre-pass
                      (f(a x)-f(b x))/x -> (f(0)-f(Inf)) Log[b/a], and a Log[x]^k weight;
                      strip-gated, yielding a ConditionalExpression when
                      Assumptions do not prove convergence; after NewtonLeibniz under Automatic
```

Definite-only families (each also an Automatic definite stage, except as noted):

```text
"Symmetry"            — Integrate`Symmetry: [-c, c] or one period by parity (odd -> 0, even -> 2 x half),
                      0 claimed only for a convergent integral
"Beta"                — Integrate`Beta: x^(k-1) (1-x)^(l-1) [Log[x]^i Log[1-x]^j] on [0, 1] as Beta
                      and its parameter derivatives
"TrigPower"           — Integrate`TrigPower: Sin^m Cos^n over [0, Pi/2], [0, Pi], [0, 2 Pi]
"SinPowerMonomial"    — Integrate`SinPowerMonomial: Sin[r x]^k / x^m on [0, Infinity) (a pre-pass of
                      RamanujanMasterTheorem under Automatic)
"OscillatoryPower"    — Integrate`OscillatoryPower: Cos/Sin[b x^n] on [0, Infinity), Fresnel type
                      (through the Mellin engine)
"RationalLog"         — Integrate`RationalLog: R(x) Log[x]^n on [0, Infinity), poles on the negative
                      axis, by the Mellin transform (a pre-pass of RamanujanMasterTheorem under Automatic)
```

"IntegralRepresentation" — Integrate\`IntegralRepresentation: half-line integrals that are classical representations (Laplace-Bessel, Weber-Schafheitlin, BesselK, Airy, LerchPhi)

```text
"MeijerConvolution"   — Integrate`MeijerConvolution: C x^alpha K1(x) K2(x) on [0, Infinity) by the
                      G-function convolution theorem (Bessel, exp, trig, Gaussian, (a^2 + x^2)^-r kernels)
"Piecewise"           — Integrate`Piecewise: Abs/Sign/HeavisideTheta/UnitStep/Min/Max/Piecewise
                      integrands, split at the proved breakpoints
"King"                — Integrate`King: the reflection x -> a + b - x, when f(x) + f(a + b - x) is
("Reflection")          constant or simpler than f (1/(1 + Tan[x]^s) over [0, Pi/2])
"Glasser"             — Integrate`Glasser: Glasser's Master Theorem on (-Infinity, Infinity), u = k x - a
```

("GlasserMasterTheorem") + Sum r/(x - b) + Tan/Cot terms with residues opposite to k (x - 1/x, x + Tan\[x\])

```text
"FeynmanParameter"    — Integrate`FeynmanParameter: (Sum c_i x^e_i)/Log[x] on [0, 1] = Sum c_i Log[e_i + 1]
                      (Sum c_i = 0), by differentiating under the integral sign in the exponent
"WallisSeries"        — Integrate`WallisSeries: trig polynomial x E^/Cos/Sin/Cosh/Sinh of
                      a Sin[x] + b Cos[x] over k Pi/2 bounds -> BesselI/J, StruveL/H (term-by-term
                      Wallis integrals summed as 1F2; a and b both non-zero: whole periods)
"SeriesExpansion"     — Integrate`SeriesExpansion: c R(x) Log[x]^k on [0, 1] over a 1 +/- x^d denominator,
("SeriesTermByTerm")    term by term and resummed (Catalan, DirichletBeta, Zeta)
"Roach"               — the Meijer G method (Adamchik-Marichev 1990, Roach 1996-97):
                      each factor written as a G function (PBM 8.4 table: elementary,
                      Bessel and Bessel products, Erf, Ei, Si/Ci, Fresnel, incomplete Gamma,
                      elliptic K/E, pFq, U, MeijerG); definite integrals by the one- and
                      two-G theorems under the PBM 2.24.1 conditions (any real interval,
                      rational power ratios, principal values); a symbolic endpoint or an
                      indefinite integral by int_0^y t^(a-1) G(w t) dt = y^a G'(w y);
                      the G result reduced by FunctionExpand. Every answer is checked
                      numerically (definite) or by differentiation (indefinite); a
                      ConditionalExpression when Assumptions do not prove the conditions.
                      Under Automatic: an early slot for higher transcendental integrands
                      it covers, a last definite fallback, and the last indefinite stage
```

Method -\> {"DerivativeDivides", "Substitution" -\> u} pins the kernel u(x), trialing only that substitution. Method -\> {"Trager", "AlgebraicPart" -\> "BronsteinLazy"} finds an algebraic integral on a general curve by Bronstein's lazy Hermite reduction, without the integral basis ("Trager", the default, builds it). Named methods are strict: failure returns unevaluated, with no fallback. seconds of CPU time (default 3; Infinity for no budget) -- CPU, not elapsed, time, so the answer does not depend on machine load.  It is checked BETWEEN stages, at every recursion depth, and inside the substitution stage's kernel and branch loops and its Eliminate/Solve calls -- so it stops the cascade progressing once spent, but it is not yet a hard bound: a single long-running evaluation inside one stage can overrun it.  It matters only for integrands Integrate cannot close; measured from inside the cascade (MATHILDA\_INTEGRATE\_PROFILE=1), two stages account for 90.8% of that cost -- the linearity split (43.5%) and the substitution search (47.3%) -- while the eight cheap exact stages ahead of them are together under 0.1%.  An explicit Method -\> name is a deliberate request for the full search and carries no budget unless you pass TimeConstraint yourself. The CRCTable rules are loaded from disk on first use only. An applied 1-D InterpolatingFunction integrates to its antiderivative InterpolatingFunction (mirroring D).

</details>

## Examples (91)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (7)

```mathematica
In[1]:= Integrate[3 + 5 x + 2 x^2, x]
Out[1]= 3 x + 5/2 x^2 + 2/3 x^3

In[2]:= Integrate[2 x/(x^2 + 1), x]
Out[2]= Log[1 + x^2]

In[3]:= Integrate[1/(x - a)^2, x]
Out[3]= 1/(a - x)

In[4]:= Integrate[(2x+3)/(x^2+3x+5)^2, x]
Out[4]= -1/(5 + 3 x + x^2)
```

Phase 2 LRT closes this

```mathematica
In[5]:= Integrate[1/((x-1)(x-2)(x-3)), x]
Out[5]= -Log[-2 + x] + 1/2 Log[3 - 4 x + x^2]
```

Phase 4 LogToReal

```mathematica
In[6]:= Integrate[1/(x^2 + 1), x]
Out[6]= ArcTan[x]
```

Two quadratic factors

```mathematica
In[7]:= Integrate[1/(x^4 + x^2 + 1), x]
Out[7]= ArcTan[(-1 + 2 x)/Sqrt[3]]/(2 Sqrt[3]) + ArcTan[(1 + 2 x)/Sqrt[3]]/(2 Sqrt[3]) - 1/4 Log[1 - x + x^2] + 1/4 Log[1 + x + x^2]
```

### Scope (46)

```mathematica
In[8]:= Integrate[1/Sqrt[x^2 + 2 x + 2], x]; Integrate`VerificationStats[]
Out[8]= {"04 QuadraticRadicals" -> {"Pass" -> 1, "PassPowerExpand" -> 0, "Inconclusive" -> 0, "Fail" -> 0, "Skipped" -> 0, "Seconds" -> 0.005345}}

In[9]:= Integrate[x^2, {x, 0, 1}]
Out[9]= 1/3

In[10]:= Integrate[1/(1 + x^2), {x, 0, Infinity}]
Out[10]= 1/2 Pi
```

Improper, convergent

```mathematica
In[11]:= Integrate[1/Sqrt[x], {x, 0, 1}]
Out[11]= 2
```

Continuous branch form

```mathematica
In[12]:= Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]
Out[12]= (2 Pi)/Sqrt[3]
```

Iterated

```mathematica
In[13]:= Integrate[x y, {x, 0, 1}, {y, 0, 1}]
Out[13]= 1/4
```

```mathematica
In[14]:= Integrate`SingularPoints[1/((x - 1)(x - 2)), {x, 0, 3}]
Out[14]= {1, 2}

In[15]:= Integrate[1/x, {x, 1 - I, 2 + 3 I}]
Out[15]= -Log[1 - I] + Log[2 + 3*I]

In[16]:= Integrate[z^2, {z, 0, 1 + I}]
Out[16]= -2/3 + 2/3*I
```

Branch-point endpoint

```mathematica
In[17]:= Integrate[1/Sqrt[z], {z, 0, 1 + I}]
Out[17]= 2 Sqrt[1 + I]
```

```mathematica
In[18]:= Integrate`PathSingularPoints[1/z, {z, -1 - I, 1 + I}]
Out[18]= {0}
```

CCW loop about 0

```mathematica
In[19]:= Chop[N[Integrate[1/z, {z, 1, I, -1, -I, 1}]]]
Out[19]= 0.0 + 6.28319*I
```

```mathematica
In[20]:= Integrate[1/(1 + x^4), {x, -Infinity, Infinity}]
Out[20]= Pi/Sqrt[2]
```

Order-2 pole

```mathematica
In[21]:= Integrate[1/(1 + x^2)^2, {x, -Infinity, Infinity}]
Out[21]= 1/2 Pi
```

```mathematica
In[22]:= Integrate[Cos[x]/(1 + x^2), {x, -Infinity, Infinity}]
Out[22]= Pi/E

In[23]:= Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]
Out[23]= (2 Pi)/Sqrt[3]
```

Principal value

```mathematica
In[24]:= Integrate[Sin[x]/x, {x, -Infinity, Infinity}]
Out[24]= Pi
```

Even half-line

```mathematica
In[25]:= Integrate[1/(1 + x^4), {x, 0, Infinity}]
Out[25]= Pi/(2 Sqrt[2])
```

```mathematica
In[26]:= d = Bertrand`BertrandData[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x];

In[27]:= {d["Divisors"], d["CandidateOrders"], d["Verdict"]}
Out[27]= {{{t3, -1}}, {16}, "Elementary"}

In[28]:= d = Bertrand`BertrandData[1/((x^2 + 1) Sqrt[x^5 - x - 1]), x];

In[29]:= {First[d["OrdersModP"]][3], d["CandidateOrders"], d["Verdict"]}
Out[29]= {5, {Infinity}, "NonElementary"}

In[30]:= Integrate[x f'[x] + f[x], x]
Out[30]= x f[x]

In[31]:= Integrate[f'[x] g[x] + f[x] g'[x], x]
Out[31]= f[x] g[x]

In[32]:= Integrate[f'[x]/f[x], x]
Out[32]= Log[f[x]]

In[33]:= Integrate[(f'[x] g'[x] - f[x] g''[x])/(f[x]^2 + g'[x]^2), x]
Out[33]= -ArcTan[Derivative[1][g][x]/f[x]]
```

Composite argument

```mathematica
In[34]:= Integrate[2 x f'[x^2], x]
Out[34]= f[x^2]
```

```mathematica
In[35]:= Integrate[(f[x] - x f[x] + f[x] Log[x f[x]] + x f'[x])/f[x], x]
Out[35]= -1/2 x^2 + x Log[x f[x]]

In[36]:= Integrate[Log[f[x]] f'[x]/f[x], x]
Out[36]= 1/2 Log[f[x]]^2
```

Direct, correct branch

```mathematica
In[37]:= Integrate[Sin[x] Sqrt[1 - Cos[x]], x]
Out[37]= 2/3 (1 - Cos[x])^(3/2)
```

```mathematica
In[38]:= Integrate[1/(x Log[x]), x]
Out[38]= Log[Log[x]]

In[39]:= Integrate`DerivativeDivides[2 x Exp[x^2], x]
Out[39]= E^x^2

In[40]:= Integrate[Sqrt[Tan[x]], x]                  (* u = Sqrt[Tan[x]] *) - Log[1 + Tan[x] + Sqrt[2] Sqrt[Tan[x]]]/(2 Sqrt[2]) + Log[1 + Tan[x] - Sqrt[2] Sqrt[Tan[x]]]/(2 Sqrt[2])
Out[40]= ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + ArcTan[1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + Log[1 - Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/Sqrt[2] - Log[1 + Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/Sqrt[2]

In[41]:= Integrate[Sqrt[Cot[x]], x]                  (* u = Sqrt[Cot[x]] *) - Log[1 + Cot[x] - Sqrt[2] Sqrt[Cot[x]]]/(2 Sqrt[2]) + Log[1 + Cot[x] + Sqrt[2] Sqrt[Cot[x]]]/(2 Sqrt[2])
Out[41]= -ArcTan[-1 + Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2] - ArcTan[1 + Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2] - Log[1 - Sqrt[2] Sqrt[Cot[x]] + Cot[x]]/Sqrt[2] + Log[1 + Sqrt[2] Sqrt[Cot[x]] + Cot[x]]/Sqrt[2]

In[42]:= Integrate[1/Sqrt[x + 1], x]
Out[42]= 2 Sqrt[1 + x]

In[43]:= Integrate[Sqrt[x]/(1 + Sqrt[x]), x]
Out[43]= -2 Sqrt[x] + x + 2 Log[1 + Sqrt[x]]

In[44]:= Integrate[1/Sqrt[x^2 + 1], x]
Out[44]= ArcSinh[x]

In[45]:= Integrate[1/Sqrt[1 - x^2], x]
Out[45]= ArcSin[x]
```

Symbolic leading coeff

```mathematica
In[46]:= Integrate[1/Sqrt[a x^2 + 1], x]
Out[46]= Log[2 a x + 2 Sqrt[a] Sqrt[1 + a x^2]]/Sqrt[a]
```

```mathematica
In[47]:= Integrate[1/Sqrt[(x + 1)/(x - 1)], x]
Out[47]= (2 Sqrt[(1 + x)/(-1 + x)])/(-1 + (1 + x)/(-1 + x)) - ArcTanh[((-1 + x) Sqrt[(1 + x)/(-1 + x)])/x]
```

Paper eq. (10)

```mathematica
In[48]:= Integrate[3/(5 - 4 Cos[x]), x]
Out[48]= 2 ArcTan[3 Tan[1/2 x]] + 2 Pi Floor[(-Pi + x)/(2 Pi)]
```

Continuous form

```mathematica
In[49]:= Integrate[1/(2 + Cos[x]), x]
Out[49]= (2 ArcTan[Tan[1/2 x]/Sqrt[3]])/Sqrt[3] + (2 Pi Floor[(-Pi + x)/(2 Pi)])/Sqrt[3]
```

Hyperbolic: no Floor

```mathematica
In[50]:= Integrate[1/(2 + Cosh[x]), x]
Out[50]= (2 ArcTanh[Tanh[1/2 x]/Sqrt[3]])/Sqrt[3]
```

```mathematica
In[51]:= Integrate`Elliptic[Sqrt[(z^2 - 1)/(9 - z^2)], {z, 1, 2}]
Out[51]= -1/2 Sqrt[15] + 3 EllipticE[ArcSin[3/4 Sqrt[3/2]], 8/9] - 1/3 EllipticF[ArcSin[3/4 Sqrt[3/2]], 8/9]

In[52]:= Integrate`Elliptic[1/((z - 5) Sqrt[(z^2 + 1) (z^2 - 4)]), {z, -Infinity, -3}] + 4 EllipticPi[21/125, Pi/4, 1/5]/(105 Sqrt[5]) + (Log[4/5] - Log[17 + Sqrt[273]] + Log[47 + 2 Sqrt[546]])/(2 Sqrt[546])
Out[52]= (4 EllipticPi[21/125, 1/4 Pi, 1/5])/(105 Sqrt[5]) + 1/210 (5 Sqrt[42/13] ArcTanh[25/(3 Sqrt[273])] - 10 Sqrt[5] EllipticF[1/4 Pi, 1/5] + (8 EllipticPi[21/125, 1/4 Pi, 1/5])/Sqrt[5] - 5 Sqrt[21/26] Log[225/16 (68/45 + 4/15 Sqrt[91/3])] + 5 Sqrt[21/26] Log[25 (47/25 + 2/25 Sqrt[546])]) + (Log[4/5] - Log[17 + Sqrt[273]] + Log[47 + 2 Sqrt[546]])/(2 Sqrt[546])

In[53]:= Integrate`Elliptic[x^2/Sqrt[(x + 1) (3 - x) (x^2 - 2 x + 2)], {x, -1, 3}]
Out[53]= 2 Sqrt[5] EllipticE[4/5]
```

### Options (7)

Strict, no fallback

```mathematica
In[54]:= Integrate[Sin[x], x, Method -> "RischTranscendental"]
Out[54]= -Cos[x]
```

```mathematica
In[55]:= Integrate[x^3, x, Method -> "BronsteinRational"]
Out[55]= 1/4 x^4

In[56]:= Integrate[Sin[x]/Cos[x]^2, x, Method -> "DerivativeDivides"]
Out[56]= Sec[x]

In[57]:= Integrate[1/(1 + x^(1/3)), x, Method -> "LinearRadicals"]
Out[57]= -3 x^(1/3) + 3/2 x^(2/3) + 3 Log[1 + x^(1/3)]

In[58]:= Integrate[Sqrt[2 x + 3]/x, x, Method -> "LinearRadicals"]
Out[58]= 2 Sqrt[3 + 2 x] - 2 Sqrt[3] ArcTanh[Sqrt[3]/Sqrt[3 + 2 x]]

In[59]:= Integrate[1/Sqrt[x^2 - 1], x, Method -> "QuadraticRadicals"]
Out[59]= Log[2 x + 2 Sqrt[-1 + x^2]]

In[60]:= Integrate[1/Sqrt[(2 x + 1)/(x + 3)], x, Method -> "LinearRatioRadicals"]
Out[60]= -(5 Sqrt[(1 + 2 x)/(3 + x)])/(2 (-2 + (1 + 2 x)/(3 + x))) + (5 ArcTanh[Sqrt[(1 + 2 x)/(3 + x)]/Sqrt[2]])/(2 Sqrt[2])
```

### Worked examples (10)

```mathematica
In[61]:= Sin[a x]/x
Out[61]= Sin[a x]/x

In[62]:= Log[1 + I]
Out[62]= Log[1 + I]

In[63]:= Exp[-x^2]
Out[63]= E^(-x^2)

In[64]:= Exp[-x^3]
Out[64]= E^(-x^3)

In[65]:= Integrate[x f'[x], x]
Out[65]= x f[x] - Integrate[f[x], x]

In[66]:= Integrate[Log[x] Log[1-x]/x, {x,0,1}]
Out[66]= Zeta[3]

In[67]:= Integrate[Log[1-x]/x, {x,0,1}]
Out[67]= -1/6 Pi^2

In[68]:= Integrate[Cos[x]^(-2a-2) Cos[2x]^a, {x, 0, Pi/4}, Assumptions -> a > 0]
Out[68]= (Sqrt[Pi] Gamma[1 + a])/(2 Gamma[3/2 + a])

In[69]:= Integrate[ArcSin[x] x^(2n-1), {x, 0, 1}, Assumptions -> n > 0]
Out[69]= (Pi - (Sqrt[Pi] Gamma[1/2 + n])/Gamma[1 + n])/(4 n)

In[70]:= Cos[p x^3 + q x]
Out[70]= Cos[q x + p x^3]
```

### Applications (21)

Rational: Hermite reduction + Lazard–Rioboo–Trager, real Log/ArcTan form

```mathematica
In[71]:= Integrate[1/(x^3 + 1), x]
Out[71]= ArcTan[(-1 + 2 x)/Sqrt[3]]/Sqrt[3] + 1/3 Log[1 + x] - 1/6 Log[1 - x + x^2]
```

The PolyLogLadder stage: R(x) Log[linear]^k to PolyLog of rising order

```mathematica
In[72]:= Integrate[Log[x]^2/(1 + x), x]
Out[72]= Log[x]^2 Log[1 + x] + 2 (Log[x] PolyLog[2, -x] - PolyLog[3, -x])
```

Polynomial times trig rational: TrigToExp, then the exponential-tower polylog ladder

```mathematica
In[73]:= Integrate[x/Sin[x], x]
Out[73]= I (I x Log[1 + E^(-I x)] - PolyLog[2, -E^(-I x)]) + I (-I x Log[1 - E^(-I x)] + PolyLog[2, E^(-I x)])
```

Symbolic exponent: the GammaPower recogniser gives the incomplete Gamma at once

```mathematica
In[74]:= Integrate[x^n Exp[-x], x]
Out[74]= -Gamma[1 + n, x]
```

One integration by parts closes to CosIntegral

```mathematica
In[75]:= Integrate[Log[x] Sin[x], x]
Out[75]= CosIntegral[x] - Cos[x] Log[x]
```

Non-elementary: the last stage, ParallelMixedSpecial, answers with an elliptic integral

```mathematica
In[76]:= Integrate[(1 + x^2)/Sqrt[1 - x^4], x]
Out[76]= EllipticE[ArcSin[x], -1]
```

Residue theorem, Fourier (Jordan) family: upper half-plane pole at I

```mathematica
In[77]:= Integrate[Cos[x]/(1 + x^2), {x, -Infinity, Infinity}]
Out[77]= Pi/E
```

Residue theorem on the unit circle for a periodic integrand

```mathematica
In[78]:= Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]
Out[78]= (2 Pi)/Sqrt[3]
```

Symbolic exponent: convergence for 0 < s < 1 is proved from the Assumptions

```mathematica
In[79]:= Integrate[x^(s - 1)/(1 + x), {x, 0, Infinity}, Assumptions -> 0 < s < 1]
Out[79]= Pi Csc[Pi s]
```

The Mellin table gives the same value as Beta[s, 1 - s] = Pi Csc[Pi s]

```mathematica
In[80]:= Integrate[x^(s - 1)/(1 + x), {x, 0, Infinity}, Assumptions -> 0 < s < 1, Method -> "Mellin"]
Out[80]= Pi Csc[Pi s]
```

Laplace transform of a Bessel function

```mathematica
In[81]:= Integrate[Exp[-a x] BesselJ[0, b x], {x, 0, Infinity}, Assumptions -> a > 0 && b > 0]
Out[81]= 1/Sqrt[a^2 + b^2]
```

Recognised as the integral representation of BesselK

```mathematica
In[82]:= Integrate[Exp[-z Cosh[t]], {t, 0, Infinity}, Assumptions -> z > 0]
Out[82]= BesselK[0, z]
```

Expand the geometric series, integrate term by term, resum to Catalan's constant

```mathematica
In[83]:= Integrate[Log[x]/(1 + x^2), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[83]= -Catalan
```

Frullani-type logarithm, by differentiating under the integral sign in the exponent

```mathematica
In[84]:= Integrate[(x^a - x^b)/Log[x], {x, 0, 1}, Assumptions -> a > 0 && b > 0]
Out[84]= Log[1 + a] - Log[1 + b]
```

King reflection: f(x) + f(Pi/2 - x) = 1, with no elementary antiderivative needed

```mathematica
In[85]:= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}]
Out[85]= 1/4 Pi
```

Reflection x -> Pi - x removes the factor x

```mathematica
In[86]:= Integrate[x Sin[x]/(1 + Cos[x]^2), {x, 0, Pi}]
Out[86]= 1/4 Pi^2
```

Piecewise: split at the breakpoint x = 1 and integrate each branch

```mathematica
In[87]:= Integrate[Max[x, x^2], {x, 0, 2}]
Out[87]= 17/6
```

Cauchy principal value across the pole at x = 1

```mathematica
In[88]:= Integrate[1/(x^3 - 1), {x, 0, 2}, PrincipalValue -> True]
Out[88]= 1/18 (Sqrt[3] Pi - 6 Sqrt[3] ArcTan[5/Sqrt[3]] - 3 Log[7])
```

Differentiation under the integral sign in a, then integration back

```mathematica
In[89]:= Integrate[Log[1 + a^2 x^2]/(1 + x^2), {x, 0, Infinity}, Assumptions -> a > 0]
Out[89]= Pi Log[1 + a]
```

Two kernels, each a Meijer G of x^2, combined by the convolution theorem

```mathematica
In[90]:= Integrate[BesselJ[0, x] E^(-x^2), {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[90]= (Sqrt[Pi] BesselI[0, 1/8])/(2 E^(1/8))
```

A known gap: the value is Pi/4 but no stage closes it, so the integral is returned unevaluated

```mathematica
In[91]:= Integrate[Exp[-x] Sin[x]/x, {x, 0, Infinity}]
Out[91]= 1/4 Pi
```

## Options & behaviour

### Differentiation under the integral sign (`Integrate\`DiffUnderInt`)

For a parameter-dependent definite integral `I(p) = Integrate[f(x,p), {x,a,b}]`,
this method (Leibniz rule / "Feynman's trick") differentiates the integrand with
respect to a free parameter `p`, evaluates the resulting simpler definite
integral `J(p) = Integrate[D[f,p], {x,a,b}]`, integrates `J(p)` back over the
parameter, and fixes the constant of integration from an **exact** base value
`I(p0)` (a `p` where `f` vanishes identically, or reduces to a directly-
integrable form). The general case is the first-order linear ODE
`I'(p) = lambda(p) I(p) + M(p)` (Boulnois 2023). Verification is symbolic
(`Simplify[D[I,p] - (lambda I + M)] === 0` plus the exact base). Assumptions
(`a > 0`, …) are honoured and used to clean the closed forms.

**Parameters in a limit.** A parameter that also occurs in a limit (`a` in
`{x, 0, a}`) is never a differentiation parameter. Differentiating such an
integral needs the Leibniz boundary terms `f(v,p) v' − f(u,p) u'`. The stages
never add them, and the `D[I,p]` check cannot notice they are missing. Before
this gate, `Integrate[a x, {x, 0, a}, Method -> "DiffUnderInt"]` gave `a^3/6`
(true value `a^3/2`). Differentiating with respect to any *other* parameter is
exact, because the limits do not depend on it: `x Exp[-b x]` on `{x, 0, c}`
still closes in `b`. Moving the limits to `{0, 1}` first would also make the
derivative exact, but it was measured to send the finite-region engine into
integrals it grinds on for over 60 s.

**Convergence region.** A formula is the integral's value only where the
integral converges. Elsewhere it is an analytic continuation, which gives a
finite number for a divergent integral. So every answer is passed through the
shared convergence certificate (`Integrate\`ConvergenceCertificate`), applied to
the original integrand and limits.
- A proved-convergent integral keeps a bare value.
- A conditional one becomes `ConditionalExpression[value, cond]`, combined with
  any condition the stage attached itself. It is left plain when the
  Assumptions imply the condition.
- A proved-divergent one is declined.

Examples:
- `Csc[2x]^2 Log[1 + Tan[x]^a]` on `{0, π/4}` gives
  `ConditionalExpression[(π Csc[π/a] − a)/4, Re[a] > 1]`, which is plain under
  `a > 1`.
- `Exp[−a x] Sin[b x]/x` gives `ConditionalExpression[ArcTan[b/a], Re[a] > |Im[b]|]`.
- The Frullani integral `(Exp[−a x] − Exp[−b x])/x` gives
  `ConditionalExpression[Log[b] − Log[a], Re[a] > 0 && Re[b] > 0]`.

The certificate reads the order of `Log[h]` with `h − 1 ~ C x^q`, `q` symbolic
(`Log[1 + x^a]`), as `q` under `Re[q] > 0`, a sufficient regime condition.

**Numeric spot-check.** The value is compared with a silent `NIntegrate` of the
*original* integral (its limits included). The sample points are drawn from
`Assumptions && region`, so a point outside the convergence region is never
used. The relative tolerance is 1e-5.
- Any point where both values are finite and disagree declines the answer.
- At least one point must agree. An answer with no admissible point, or with
  no point where the quadrature runs clean, is declined.
- A point is skipped when the value is not finite there, or when the quadrature
  warned (`ncvb`, `slwcon`, `eincr`).

The probe is muted and invisible to `Check[]`.

**Base points and probes.** A base point `p₀ ∈ {0, 1, −1}` is tried only when it
lies in the closure of the parameter's assumed range: `I(p) = I(p₀) + ∫I'` holds
only on a segment where the integral converges, so a base outside the domain is
unsound as well as costly (under `x > 0`, `Exp[−x t]/t²` on `{1, ∞}` at
`x = −1` is exponentially divergent). The whole stage is an internal probe region:
the `Integrate::idiv` from a speculative inner integral is neither printed nor
seen by `Check[]`. Its re-entry depth is restored when a `TimeConstrained`
timeout unwinds out of it. An inner integral the engine leaves wholly or partly
unevaluated is a decline of that probe, taken before the result is simplified:
`Simplify` re-evaluates the subexpressions it rewrites, and each re-evaluation of
an inert `Integrate[...]` would run the whole definite cascade again (Roach R08-03,
`Integrate[(a^2 - x^2)^(n - 1/2), {x, 0, a}]`, spent ~300 CPU s that way).

Two stages solve that ODE. **Stage A (`lambda = 0`, pure quadrature)**: when the
inner integral `J` closes to an x-free form, `I = Integral J dp + const`. **Stage
B (`lambda != 0`, integrating factor)**: when `J` does *not* close but equals
`lambda(p) I + M(p)` — i.e. `D[f,p] - lambda(p) f = D[U,x]` by integration by
parts in `x`, for an x-free `lambda` and a `U` in the span of `f`'s transcendental
atoms — the integral is recovered as `I = (1/mu)(Integral mu M dp + C)` with
`mu = Exp[-Integral lambda dp]`. The ansatz `U = Sum c_k B_k` (the `B_k` the
atom-product shapes of `f` and `D[f,p]`) and `lambda` are found by matching
coefficients of the independent atoms via `Solve`, and the IBP identity is then
verified literally. This is what closes the classic Feynman Gaussian
`Integrate[Exp[-a^2 x^2] Cos[b x], {x,0,Infinity}]`: differentiating in `b` gives
`J = -(b/(2a^2)) I`, so `I = (Sqrt[Pi]/(2a)) Exp[-b^2/(4a^2)]`. All parameter
antiderivatives route through the bounded back-integration (never the unbounded
engine on a radical/trig/Gaussian-of-parameter form).

A **self-similar** recognizer handles the Laurent-Gaussian
`Exp[c0 + c2 x^2 + cm2/x^2]` (`c2, cm2 < 0`) that integration by parts in `x`
cannot reach: the reciprocal substitution `x -> Sqrt[cm2/c2]/x` leaves the
exponent invariant, so `J = lambda I` with `lambda` read off directly. This closes
`Integrate[Exp[-a^2 x^2 - b^2/x^2], {x,0,Infinity}]`: differentiating in `b` gives
`lambda = -2a`, so `I = (Sqrt[Pi]/(2a)) Exp[-2 a b]`.

When neither the inner integral nor Stage B closes for a parameter, selection
prefers a parameter with an **exact zero base** (`I(p0) = 0`) over one needing a
sign-sensitive computed base, since the `D[I,p]` check cannot catch a wrong
constant base.

Two further closers run after the quadrature stages. **Repeated differentiation**:
when a single differentiation of `trig^n/x^m` leaves a `1/x^{m-1}` the families
cannot close, the integrand is differentiated `k` times until the inner integral
closes, then back-integrated `k` times with the `k` lower derivatives pinned at an
exact base (`Integrate[Sin[a x]^3/x^3, {x,0,Inf}] = 3 Pi a^2/8`: `k = 2`, `I''(a) =
3 Pi/4`, `I(0) = I'(0) = 0`). **Reverse recognition**: when the integrand is itself
a parameter-derivative of a known integral -- `f = Log[x]^k h` with `d/da h =
Log[x] h` -- the value is `d^k/da^k Integrate[h, {x,a,b}]`
(`Integrate[Exp[-x] x^(a-1) Log[x], {x,0,Inf}] = d/da Gamma[a] = Gamma[a]
PolyGamma[0,a]`); the base integral `Integrate[h]` is taken from the families or,
for a decaying Laplace/Gamma shape `C Exp[alpha x] x^(s-1)`, from the engine (gated
to that shape so it cannot hang).

The output is finalized by two equality-gated transforms: 1-arg `PowerExpand`
(readability) and an assumption-aware `FullSimplify` (taken only when strictly
simpler), which contracts a split Log the per-family Simplify leaves standing
(`(Pi(-2Log[b]+Log[a b+b^2]))/b -> (Pi(Log[a+b]-Log[b]))/b`).

Because the general integrator is slow/hangs on the parameter-dependent inner
integrals Feynman's trick produces, `DiffUnderInt` evaluates the standard
families itself with closed-form formulas: the **Laplace/Fourier half-line**
`∫₀^∞ xⁿ e^{-p x}{1,cos,sin} dx`, the **sinc/Frullani** `∫₀^∞ …/x dx`, the
**even-rational half-line** `∫₀^∞ P(x)/Q(x²) dx`, the **general (non-even)
rational half-line** `∫₀^∞ R(s) ds` (real `ArcTan`/`Log` boundary values — this
is what closes a *decaying* sinc such as `∫₀^∞ e^{-p x} Sin[q x]/x dx = ArcTan[q/p]`
whose Laplace image is non-even), and the **Gaussian moment** family
`∫₀^∞ xⁿ e^{-p x²}{1,cos} dx` in `Sqrt[Pi]`/`e^{-q²/4p}`. The Gaussian
parameter back-integration `∫ c e^{-k p²} dp` is supplied directly as an `Erf`
(the engine does not produce it).

The **parameter back-integration** `∫ J dp` is bounded by construction: `J` is
first `PowerExpand`-ed (so a `Log[1/poly^rational]` image is pulled apart into
plain `Log`s — the reciprocal-radical spelling otherwise drives the indefinite
engine into an uninterruptible algebraic grind), then declined unless it is free
of radical/trig/Gaussian *of the parameter*, leaving only the elementary
`Log`/`ArcTan`/rational forms the families emit. A **product of trig-of-x**
(`Sin[b x] Sin[c x]`, …) is `TrigReduce`-normalised to a sum of single trig terms
before the families run, and parameter selection **prefers an exact zero base**
(an integrand that vanishes at the base point, `I(p₀)=0`) over a sign-sensitive
computed base — together these make `∫₀^∞ e^{-a x} Sin[b x] Sin[c x]/x dx` close
to the clean, all-signs-real `(1/4) Log[(a²+(b+c)²)/(a²+(b−c)²)]` rather than a
`b>c`-only form that goes non-real for `b<c`.

Forms outside these families (finite-period
trig, piecewise/`Min`-`Max` results, the Sin-Gaussian Dawson/Erfi moment) are
declined — the integral is returned unevaluated, fast, never a wrong value. The
two rational half-line families gate on the inner integrand being a **rational
function of `x`**: a differentiated exp-geometric/Mellin form (still carrying
`e^x` or `x^{s-1}`) is not, and feeding it to `Apart[·, x]` otherwise drives a
non-terminating rewrite — so such forms are declined up front and left for the
Ramanujan/Mellin method.

  (Stage B)
  (Stage B, self-similar)
  (reverse recognition)
  (repeated differentiation).

Still **deferred**: finite-period log-trig integrals (`Integrate[Log[a^2 - 2a Cos[x]
+ 1], {x,0,π}]`, `Integrate[Log[1 - a^2 Sin[x]^2], {x,0,π/2}]`). Their differentiated
inner integral (a rational function of Sin/Cos over a period) is reachable via the
residue unit-circle engine, but the Feynman back-integration produces a
complex-branch antiderivative singular at the natural base (`∝ 1/a` or
`1/√(1-a^2)`), and `Limit` cannot resolve the canceling log-singularity there; a
branch-correct back-integration is needed first.

Three **finite-domain** families need neither a pre-existing parameter (the first
two are purely numeric) nor an engine-safe inner integral (all three differentiate
to a finite-interval trig/radical integral the general engine cannot do — it hangs,
or for the radical returns a *wrong* value). Their closers canonicalise with a
change of variables, **introduce** an artificial Feynman parameter (or evaluate
directly), and supply the inner integral in closed form:

| Family | Integrand → value (change of variables) |
|---|---|
| power-log | `Log[1 + c x^p]/(x Sqrt[1 - x^(2p)])` on `{0,1}` → `(π²/8 − ArcCos[c]²/2)/p`  (`u = x^p`) |
| secant-radical | `Sec[2x] Log[1 + c Sqrt[1 - Tan[x]²]]` on `{0,π/4}` → `π²/8 − ArcCos[c]²/2`  (`t = Tan[x]`) |
| tangent-power | `Csc[2x]² Log[1 + Tan[x]^a]` on `{0,π/4}` → `(π Csc[π/a] − a)/4`  (`t = Tan[x]`) |

The `p` (power), `c` (coefficient), and `a` (exponent) are read from the integrand,
so the closed form is genuinely parametric. Families 1 and 2 share the inner
integral `∫₀¹ du/((1+q u)√(1−u²)) = ArcCos[q]/√(1−q²)` (emitted directly — the
engine leaves it unevaluated at a symbolic parameter, and mis-evaluates the
secant-radical variant). Family 3 is a direct Beta/digamma reflection, verified
correct-by-construction against the value-independent `Csc[2x]² = (1+Tan[x]²)²/(4
Tan[x]²)` identity and the exact rational anchor `a₀ = 3`. Examples:

.
(Family 3 requires the explicit `Method -> "DiffUnderInt"`; under the fully
automatic cascade an earlier method attempts the — separately hang-prone —
indefinite integral first.)

### Mellin / Ramanujan Master Theorem (`Integrate\`RamanujanMasterTheorem`)

The series/transform-based mechanism for half-line integrals
`∫₀^∞ x^{s-1} f(x) dx` of a *transcendental* `f` (the class residue and FTC do
not close). By Ramanujan's Master Theorem, if `f(x) = Σ (-1)^k φ(k) x^k / k!`
then the Mellin transform is `Γ(s) φ(-s)` on the fundamental strip. The
integrand is Expanded and, term by term, decomposed into `C · x^ρ · f(λx)`; the
kernel `f` is matched against a table of proven base Mellin transforms and the
power prefactor sets `s = ρ + 1`:

| kernel `f` | `∫₀^∞ x^{s-1} f dx` | strip |
|------------|--------------------|-------|
| `Exp[c x]`, `Re c<0` | `Γ(s) (-c)^{-s}` | `0<Re s` |
| `Exp[c x^2]`, `Re c<0` | `½ (-c)^{-s/2} Γ(s/2)` | `0<Re s` |
| `(p + q x^m)^{-a}`, `p,q>0` | `(1/m) p^{s/m-a} q^{-s/m} B(s/m, a-s/m)` | `0<Re s<m Re a` |
| `Cos[λ x]`, `λ>0` | `π / (2 Sin(πs/2) Γ(1-s)) λ^{-s}` | `0<Re s<1` |
| `Sin[λ x]`, `λ>0` | `π / (2 Cos(πs/2) Γ(1-s)) λ^{-s}` | `-1<Re s<1` |
| `Log[1 + λ x]`, `λ>0` | `π / (s Sin(π s)) λ^{-s}` | `-1<Re s<0` |
| `ArcTan[λ x]`, `λ>0` | `-π / (2 s Cos(πs/2)) λ^{-s}` | `-1<Re s<0` |
| `BesselJ[ν, λ x]`, `λ>0` | `2^{s-1} λ^{-s} Γ((ν+s)/2)/Γ((ν-s)/2+1)` | `-Re ν<Re s<3/2` |
| `pFq[{a}; {b}; -λ x]`, `λ>0` | `(∏Γ(b_j)/∏Γ(a_i)) Γ(s) (∏Γ(a_i-s)/∏Γ(b_j-s)) λ^{-s}` | `0<Re s<min Re a_i` |
| `PolyLog[ν, -λ x]`, `λ>0` | `π (-s)^{-ν} λ^{-s} / Sin(π s)` | `-1<Re s<0` |
| `1/(e^{c x}+γ)`, `c>0`, `γ≥-1` | `c^{-s} Γ(s) (-1/γ) PolyLog(s, -γ)` | `0<Re s` (`1<Re s` if `γ=-1`) |
| `BesselK[ν, λ x]`, `λ>0` | `2^{s-2} λ^{-s} Γ((s+ν)/2) Γ((s-ν)/2)` | `Re s>\|Re ν\|` |
| `AiryAi[λ x]`, `λ>0` | `λ^{-s} Γ(s) / (3^{(s+2)/3} Γ((s+2)/3))` | `0<Re s` |
| `Erfc[λ x]`, `λ>0` | `λ^{-s} Γ((s+1)/2) / (√π s)` | `0<Re s` |
| `SinIntegral[λ x]`, `λ>0` | `-λ^{-s} Γ(s) Sin(πs/2) / s` | `-1<Re s<0` |
| `CosIntegral[λ x]`, `λ>0` | `-λ^{-s} Γ(s) Cos(πs/2) / s` | `0<Re s<1` |
| `ExpIntegralE[n, λ x]` (general `n`), `λ>0` | `λ^{-s} Γ(s) / (s+n-1)` | `Re s>0, Re(s+n)>1` |
| `StruveH[0, λ x]`, `λ>0` | `π 2^{s-1} λ^{-s} / (Cos(πs/2) Γ(1-s/2)²)` | `-1<Re s<1` |
| `Gamma[ν, λ x]` (upper incomplete), `λ>0` | `λ^{-s} Γ(s+ν) / s` | `Re s>0, Re(s+ν)>0` |
| `Csch[λ x]`, `λ>0` | `2 λ^{-s} Γ(s) (1-2^{-s}) ζ(s)` | `1<Re s` |
| `Sech[λ x]`, `λ>0` | `2^{1-s} λ^{-s} Γ(s) LerchPhi(-1, s, 1/2)` | `0<Re s` |
| `Coth[λ x] - 1`, `λ>0` | `2^{1-s} λ^{-s} Γ(s) ζ(s)` | `1<Re s` |
| `Sin[λ x]^k` (`k≥2` int), `λ>0` | linearize (`TrigReduce`) → Σ harmonics via `Sin/Cos` rows | `-k<Re s<` (`0` even `k`, `1` odd) |
| `Cos[λ x]^k` (`k≥2` int), `λ>0` | linearize → Σ harmonics (mean dropped) | `0<Re s<` (`0` even → diverges, `1` odd) |
| `ArcTan[λ x]^2`, `λ>0` | `(π λ^{-s}/(2s)) Csc(πs/2) (ψ((1-s)/2) − ψ(1/2))` | `-2<Re s<0` |

The kernels below the exponential-geometric row are closed through three general
layers rather than one-off entries. `BesselK` and `AiryAi` are **dedicated base
transforms** (each a cancelling combination of individually-divergent series, so
no single `pFq` exists). `SinIntegral` and `StruveH` are **reduced to a single
entire `₁F₂`** (`Si(z)=z·₁F₂(½;3/2,3/2;−z²/4)`,
`H_ν(z)=(z/2)^{ν+1}(2/(√π Γ(ν+3/2)))·₁F₂(1;3/2,ν+3/2;−z²/4)`) and closed by the
`pFq` recognizer. `Erfc` and `CosIntegral` are closed by **Mellin operational
calculus**: `∫₀^∞ x^{s-1} f = −(1/s) ∫₀^∞ x^s f'` by parts whenever `f'` is itself
a recognized kernel (`Erfc'`=Gaussian, `Ci'`=cos/x), with the lower boundary
`Re s>0` added from `f`'s constant-or-logarithmic value at the origin.
`ExpIntegralE[n, λx]` is a **dedicated recognizer for general (symbolic) `n`**
giving `λ^{-s} Γ(s)/(s+n-1)` — the operational-calculus `E_n'=−E_{n-1}` chain
cannot bottom out for symbolic `n`. Its strip is `Re s>0` (the `E_n(0)` constant)
**and** `Re(s+n)>1` (the `z^{n-1}` branch term, binding for small `n`); the latter
is *not* implied by `{Re s>0, Re(s−n)<0}`, so under those assumptions the honest
result is a `ConditionalExpression` carrying `Re(s+n)>1`. The **upper incomplete gamma**
`Γ[ν, λx]` is a dedicated recognizer giving `λ^{-s} Γ(s+ν)/s` (the operational-
calculus identity `Γ'(ν,x)=−x^{ν-1}e^{-x}`, with `x^{ν-1}` folded into the power).
`Csch` and `Sech` are the two-exponential **hyperbolic Dirichlet** siblings of the
exponential-geometric kernel: expanding `e^{-λx}` geometrically lands on an
odd-argument Dirichlet series, `Csch[λx] → 2λ^{-s}Γ(s)(1-2^{-s})ζ(s)` (`Re s>1`)
and `Sech[λx] → 2^{1-s}λ^{-s}Γ(s)·LerchPhi(-1,s,1/2)` (`= 2λ^{-s}Γ(s)β(s)`,
`Re s>0`). The **Bose kernel** `Coth[λx] − 1 = 2/(e^{2λx}−1)` is reduced (before
Expand, so the divergent-on-its-own `Coth` and `−1` are never split) to the
exponential-geometric kernel and closed by it as `2^{1-s}λ^{-s}Γ(s)ζ(s)` (`Re s>1`)
bare `Coth[λx]` (no strip — it diverges at both ends) is left unreduced and declines.

The convergence strip is matched against the user `Assumptions` with `Simplify`
and then `Refine`, which reasons about real parts where `Simplify` does not — so a
`Re[s]>0` (or a sign `a>0`) assumption that pins the whole strip collapses the
`ConditionalExpression` to the bare transform. A strip only partly proven is
carried intact, so the reported convergence region is always complete. An
integrand carrying an *arbitrary function of the integration variable* (`f[x]`
with no definition) still skips this method; an x-free symbolic parameter does
not.

**Scale-parameter regions.** The `λ>0` in the table is the substitution
`t = λx`, which keeps the half line only for a positive scale. Each kernel
family instead carries the region on which its integral exists and the formula
that holds there, so a symbolic scale is never silently restricted to one sign,
and every condition is a Boolean expression at a complex parameter (never
`3 I > 0`):

| family | kernels | region and formula |
|--------|---------|--------------------|
| real line | `Sin`, `Cos`, `Sin^k`, `Cos^k`, `BesselJ[ν,·]`, `J_μ J_ν` | `λ ∈ Reals`: `Sign[λ]^e \|λ\|^{-s} M(s)`, with parity `K(−y) = (−1)^e K(y)` (`e`=1 odd, 0 even, `ν` for `BesselJ` on the principal branch) |
| half plane | `BesselK`, `Gamma[ν,·]`, `ExpIntegralE`, `K_μ K_ν` | `Re λ > 0`: `λ^{-s} M(s)` (analytic continuation in `λ`) |
| half plane with parity | `ArcTan`, `ArcTan²`, `Sech`, `Csch` | `Re λ ≠ 0`: `σ^e (σλ)^{-s} M(s)`, `σ = Sign[Re λ]` |
| cut plane | `Log[1+λx]`, `PolyLog[ν,−λx]`, `pFq` with `p = q+1`, the `Log[1+λx]^n` family | `Re λ > 0 \|\| Im λ ≠ 0` (the ray `λx` misses the kernel's cut) |
| positive axis | `AiryAi`, `pFq` with `p < q` | `Element[λ, Reals] && λ > 0` |

`λ ≠ 0` joins a real-line region unless the formula already gives the value
`0` of the integral at `λ = 0` (an odd kernel at `s = 0`, or `Re s < 0`). So
`∫₀^∞ Sin(ax)/x dx = ConditionalExpression[π/2 Sign[a], a ∈ Reals]` (and
`π/2 Sign[a]` under `GenerateConditions -> False`), `∫₀^∞ J₀(ax) dx = 1/|a|`
for real `a ≠ 0`, and `∫₀^∞ Sin²(ax)/x² dx = π|a|/2`. The distinct-scale
convolutions state their own regions: `e^{-ax}{Sin,Cos}(bx)` and `e^{-ax}J_ν(bx)`
converge for `Re a > |Im b|` and their closed forms hold on all of it (every
real `b`, complex `a` and `b`); `e^{-a²x²}J_ν(bx)` needs only `Re a² > 0`
`J_ν(ax)K_ν(ax)` needs `Re a > |Im a|`. The binomial `(p+qx^m)^{-a}` with an
integer exponent holds for `p/q` off `(−∞, 0]` as
`(1/m) p^{-a} (p/q)^{s/m} B(s/m, a−s/m)` (so `∫₀^∞ dx/(x²+a²) = π/(2√(a²))` for
every `a` off the imaginary axis); a non-integer exponent keeps the base in the
right half-plane, `Re p > 0 && Re q ≥ 0 && q ≠ 0`. Inside the
integration-by-parts layer no reflection is made, and the boundary term is
proved: `f → 0` at ∞ under the assumptions and the derivative's region, else the
layer declines (`Erfc[−x] → 2` and `CosIntegral[ax] → iπ` for `a < 0` diverge).

The last row is the **exponential-geometric** kernel of the statistical-mechanics
integrals: expanding `1/(e^{cx}+γ) = (-1/γ) Σ_{j≥1} (-γ)^j e^{-jcx}` and
integrating term by term lands on `PolyLog`. Its two headline specialisations are
`γ=-1` **Bose–Einstein** `∫₀^∞ x^{s-1}/(e^{cx}-1) = c^{-s} Γ(s) ζ(s)` (Planck /
Debye; the denominator zero at `x=0` tightens the strip to `Re s>1`) and `γ=+1`
**Fermi–Dirac** `∫₀^∞ x^{s-1}/(e^{cx}+1) = c^{-s} Γ(s) η(s)` (emitted as
`-Γ(s) PolyLog(s,-1)`, which stays finite at `s=1` where `(1-2^{1-s})ζ(s)` would
be `0·∞`). The admitted range is the exact **convergence** region `γ≥-1`, not the
series' `|γ|≤1`: for `γ>1` — the high-fugacity / positive-chemical-potential
**degenerate Fermi gas** (electrons in metals, white-dwarf matter) — the
denominator `e^{cx}+γ` has no interior zero, so the integral converges for
`Re s>0` and equals the same `-c^{-s} Γ(s) PolyLog(s,-γ)/γ` by the Fermi–Dirac
analytic continuation `F_{s-1}(η)=-Li_s(-e^{η})` (Dingle/Blakemore), even though
the geometric series diverges there; e.g. `∫₀^∞ 1/(e^x+2) dx = ½ ln 3`,
`∫₀^∞ x/(e^x+2) dx = -½ PolyLog(2,-2)`. Only the divergent Bose region `γ<-1`
(interior pole at `x=ln(-γ)>0`) stays declined. A **symbolic fugacity** is
admitted too — the general Bose integral `∫₀^∞ x^{s-1}/(z^{-1} e^x - 1) dx =
Γ(s) PolyLog(s, z)` closes for `0<z<1` and the degenerate Fermi
`∫₀^∞ x^{s-1}/(e^x + z) dx = -Γ(s) PolyLog(s, -z)/z` closes for `z>0`. The
built-in assumption engine only discharges syntactic matches (it proves neither
`1/z>0` nor `γ'≥-1` from the raw bound), so the `γ'≥-1` gate is decided by a
small **sound interval-bound prover** over the parameter box read off the
`Assumptions`: interval arithmetic yields a guaranteed enclosure, so the gate
never accepts an inadmissible fugacity (an unbounded-below or out-of-range `z`
simply declines).

Four operational layers extend the table:

- **Monomial substitution** `g(x^k)` (`k≠1`) via `y = x^k`:
  `∫ x^{s-1} g(x^k) = (1/|k|) ∫ y^{s/k-1} g(y)`, so `Sin[√x]`, `BesselJ[ν,2√x]`,
  `ArcTan[√x]`, `Cos[x²]` reduce to the linear table at `s/k`. The Jacobian is
  `1/|k|`, **not** `1/k`: for `k<0` the substitution reverses the `(0,∞)` limits,
  contributing the sign that keeps the factor positive — so a reciprocal argument
  like `ArcTan[a/x]` (`k=−1`) gives the correct `+(π/2s) Sec(πs/2) a^s`.
- **Trig powers** `Sin[λx]^k` / `Cos[λx]^k` (`k≥2` integer): `TrigReduce`
  linearizes into a sum of harmonics `c_j {Cos,Sin}(b_j x)` plus a possible mean
  each harmonic goes through the `Sin/Cos` base rows at symbolic `s` and the
  scaleless mean is dropped (its Mellin transform is `0` on the `Re s<0` half
  where the even-power mean lives). The strip is read off the whole function's
  asymptotics — left edge `−k` for `Sin^k` (`∼(λx)^k` at 0), `0` for `Cos^k`
  right edge `0` when a nonzero mean survives (even power), `1` when the mean is 0
  (odd). An empty strip declines (`Cos^{even}`: `0<Re s<0`, genuinely divergent).
- **`ArcTan[λx]^2`**: the Mellin convolution of `ArcTan` with itself, whose Barnes
  residue sum closes to a digamma difference,
  `(π λ^{-s}/(2s)) Csc(πs/2) (ψ((1−s)/2) − ψ(1/2))` on `−2<Re s<0` (Mathematica
  returns this unevaluated).
- **Hypergeometric reduction** (applied before Expand, so a cancellation kernel
  is never split): `Erf[u] → u·₁F₁`, `Γ[a]-Γ[a,x] → x^a/a·₁F₁` (lower incomplete
  gamma), the product `BesselJ[ν,·]² → ₁F₂`, and the complete elliptic integrals
  `EllipticK[z] → (π/2)·₂F₁(½,½;1;z)`, `EllipticE[z] → (π/2)·₂F₁(-½,½;1;z)`. The
  Weber function reduces to a `cos/sin` combination of two `BesselJ`,
  `BesselY[ν,z] → (cos(νπ) J_ν(z) − J_{-ν}(z))/sin(νπ)`, each half closed by the
  `BesselJ` base transform (so `∫₀^∞ x^{s-1} Y_ν(ax)` closes on
  `|Re ν|<Re s<3/2`).
- **Parametric differentiation** for `Log[1+λx]^n (1+λx)^{-w₀}`:
  `M = (-1)^n ∂ⁿ_w[λ^{-s} B(s, w-s)]|_{w=w₀}`, strip `-n<Re s<w₀`. The
  `w`-derivatives are taken at a symbolic `s` and the point is reached by a limit
  when it sits on a pole of `Γ(s)` (`∫₀^∞ Log[1+x]²/x² dx = π²/3`; evaluating
  `Γ(−1)` first had collapsed the derivative to `0`).
- **`Log[x]^k` weight** (a bare `Log[x]`, distinct from the `Log[1+λx]` kernel):
  since `∂_s x^{s-1} = x^{s-1} Log x`, a `Log[x]^k` factor is the `k`-th
  `s`-derivative of the base transform `M_R(s)`. The open strip carries unchanged
  (`Log^k` is dominated by `x^{±ε}`), so e.g. `∫₀^∞ Log[x]/(1+x²) dx = 0` and
  `∫₀^∞ x Log[x] e^{-x} dx = Γ'(2) = 1-γ`.
- The `pFq` transform is the master kernel — `1F1`, `2F1`, `3F2`, … close
  uniformly (`Hypergeometric1F1`/`2F1` are stored as `HypergeometricPFQ`).
- **Mellin convolution** — a product of **two** transcendental kernels
  `M[K₁K₂](s) = (1/2πi)∫ M[K₁](z) M[K₂](s-z) dz` is a Barnes integral of Gamma
  ratios; it closes in two regimes. At **equal internal scale** the Barnes
  integral is a pure Gamma ratio: two `BesselJ` give Weber–Schafheitlin (through
  the `J_μ J_ν → ₂F₃` identity and `pFq`), two `BesselK` give Barnes' first
  lemma, and `J_ν K_ν` (equal order) gives Kummer's theorem —

  | product (scale `a`) | `∫₀^∞ x^{s-1} · dx` | strip |
  |---------------------|---------------------|-------|
  | `J_μ(ax) J_ν(ax)` | `2^{s-1} a^{-s} Γ(1-s) Γ(\tfrac{μ+ν+s}{2}) / (Γ(\tfrac{μ-ν-s}{2}+1)Γ(\tfrac{ν-μ-s}{2}+1)Γ(\tfrac{μ+ν-s}{2}+1))` | `Re(μ+ν+s)>0, Re s<1` |
  | `K_μ(ax) K_ν(ax)` | `2^{s-3} a^{-s} Γ(\tfrac{s+μ+ν}{2})Γ(\tfrac{s+μ-ν}{2})Γ(\tfrac{s-μ+ν}{2})Γ(\tfrac{s-μ-ν}{2}) / Γ(s)` | `Re s>\|Re μ\|+\|Re ν\|` |
  | `J_ν(ax) K_ν(ax)` | `2^{s-2} a^{-s} Γ(\tfrac{s}{2}) Γ(1+\tfrac{ν}{2}+\tfrac{s}{4}) / ((ν+\tfrac{s}{2})Γ(1+\tfrac{ν}{2}-\tfrac{s}{4}))` | `Re s>0, Re(s+2ν)>0` |

  At **distinct scales** the convolution carries the scale ratio and lands on a
  Gauss/Kummer hypergeometric: `e^{-ax} J_ν(bx) → (b/2)^ν Γ(s+ν)/(a^{s+ν}Γ(ν+1))·₂F₁(\tfrac{s+ν}{2},\tfrac{s+ν+1}{2};ν+1;-b²/a²)`
  (`Re a>0`), and the Gaussian case (Weber's second exponential integral)
  `e^{-a²x²} J_ν(bx) → b^ν Γ(\tfrac{s+ν}{2})/(2^{ν+1}(a²)^{(s+ν)/2}Γ(ν+1))·₁F₁(\tfrac{s+ν}{2};ν+1;-b²/(4a²))`,
  both on `Re(s+ν)>0`. The **exponential × trigonometric** family
  `e^{-ax} Sin(bx)` / `e^{-ax} Cos(bx)` (`a,b>0`) closes in elementary form via the
  complex frequency `c = a − i b`, `M[e^{-cx}] = c^{-s}Γ(s)`:
  `e^{-ax} Sin(bx) → Γ(s)(a²+b²)^{-s/2} Sin(s·ArcTan(b/a))` (`Re s>-1`) and
  `e^{-ax} Cos(bx) → Γ(s)(a²+b²)^{-s/2} Cos(s·ArcTan(b/a))` (`Re s>0`) — a genuine
  generalization (`a→0` recovers the `Sin/Cos` rows, `b→0` the `Exp` row).

A **Frullani pre-pass** (run on the whole integrand before Expand, since each
half is individually divergent) recognises `(f(a x)-f(b x))/x` and returns
`(f(0⁺)-f(∞)) Log(b/a)` (`a,b>0`): the scale ratio is read structurally and the
pairing verified by the exact identity `(t₁ /. x→ρx)+t₂ = 0`; the boundary values
are the finite limits of `f`. So `∫₀^∞ (e^{-2x}-e^{-5x})/x dx = Log(5/2)` and
`∫₀^∞ (ArcTan(5x)-ArcTan(2x))/x dx = (π/2) Log(5/2)`.  For a **bounded oscillatory**
`f` whose ordinary limit at ∞ does not exist — `Cos[k x]`, `Sin[k x]` with `k`
proved real and nonzero — the boundary value Frullani uses at ∞ is the **Cesàro
mean, 0**, so `∫₀^∞ (Cos(a x)-Cos(b x))/x dx = Log(b/a)` (`a,b>0`).  This is gated
to a single trig factor of a linear real argument, so `Cos[k x]²` (mean ½) and
`Cosh` (`k` not provably real) are left to the ordinary cascade.

Each application is **gated on its convergence strip** — checked by `Simplify`
(numerically for a numeric `s`, or against the supplied `Assumptions` for a
symbolic `s`), so every result is correct by construction. **When the
assumptions do not prove the strip, the value is returned as a
`ConditionalExpression[value, strip]`** (matching Wolfram) — it collapses to the
bare value once the strip is proved and to `Undefined` if it is refuted. A
provably-violated strip declines. Verification is symbolic; there is **no**
numeric crosscheck (the trig/PolyLog transforms use reflection-formula forms
regular at `s=0`, so e.g. `∫₀^∞ Sin[x]/x dx = π/2` falls out with no limit). A
sum is integrated term by term (each term must converge on its own). Out of
scope — products of three or more transcendental kernels, two-kernel products
outside the Bessel / exp·Bessel / Gaussian·Bessel families above (e.g.
`AiryAi[x]²`, a genuine Meijer-G with 1/3-step Gamma coefficients), finite
intervals, and two-sided reductions — return unevaluated, never a wrong value.

**Mellin value at a removable point.** The Mellin/Ramanujan stage evaluates its
closed form at the evaluation point as a muted probe. When that is a removable
`0 · ComplexInfinity` inside a proved strip, it takes the limit in the spectral
variable instead (`E^−x Sin[x]/x` on `[0, ∞)`: `Gamma[s] Sin[s Pi/4] 2^(−s/2)`
at `s = 0` → `Pi/4`).

 (Ramanujan's canonical example)

 (Debye)
 (Fermi–Dirac)

 (Frullani)

 (Weber–Schafheitlin / Barnes)
`Integrate[x^(s-1) Exp[-a x] BesselJ[ν,b x], {x,0,Infinity}, Assumptions→{s+ν>0,a>0,b>0}]` → a `₂F₁` in `-b²/a²`.

### Answer verification and ``Integrate`VerificationStats`` (unreleased)

Every antiderivative an Automatic indefinite `Integrate` returns for an
algebraic integrand is differentiated back before it is returned; the per-stage
account, the exact statement and its exceptions (the CRC and GR tables and a
timed-out Roach check compare numerically) are in
[`docs/design/integrate_verification.md`](https://github.com/stblake/mathilda/blob/main/docs/design/integrate_verification.md).
The stages that are correct by construction are checked too: 02
BronsteinRational, 03 LinearRadicals, 04 QuadraticRadicals, 05
LinearRatioRadicals, 06 ChebychevAlgebraic (both slots) and the Chebychev 2F1 of
a non-elementary binomial, by the zero test of `D[F, x] - f` (then of its
`PowerExpand`). A decisive failure is a bug: the stage declines and the cascade
continues; an undecided test keeps the answer, as `PossibleZeroQ` would. The
2F1 is tried in its named form first and, when that fails, as the bare 2F1:
`FunctionExpand`'s `EllipticF` form of 2F1(-1/4, 1/4; 5/4; z) is not the 2F1 on
the cut z > 1, and `Integrate[(2 x^4 - 1)^(1/4), x]` was wrong for real x >
2^(-1/4); it is now the bare 2F1. The final normalisation every answer goes through (`intsimp_finalize`) is kept only
when `D[G - F, x]` is shown to be zero, G the normalised and F the stage's
answer (first with each transcendental kernel read as an independent symbol,
which settles an exact identity without differentiating the kernels); otherwise
it is undone.

``Integrate`VerificationStats[]`` (`Protected`) gives the session's counts of
these checks, `{row -> {"Pass" -> n, "PassPowerExpand" -> n, "Inconclusive" ->
n, "Fail" -> n, "Skipped" -> n, "Seconds" -> t}, ...}`, one row per checked
stage and a `"Rewrite"` row for the normalisation. An audit counter: a failure
is never a message (under `MATHILDA_INTEGRATE_PROFILE=1` it is printed to
stderr with the integrand).

### Polynomials times Gaussians, and constants out of the integral (issue #270)

**Constant factors out first.** A definite integral, with one range spec or
several, moves every factor free of all its integration variables out before
any method runs, and with them the variable-free part of each exponential's
exponent: `exp(A + B) = exp(A) exp(B)`, with `A` found at any depth of the
exponent as written (a sum, or a variable-free multiple of a sum), without
expanding it. `-Pi ((x - 6)^2 + (y - 3)^2)` gives `A = -Pi (y - 3)^2` and
`B = -Pi (x - 6)^2`. The integral of the rest is multiplied by the constant; a
`ConditionalExpression` takes the factor inside. `Integrate::idiv` still names
the integrand as given.

**The Gaussian stage** (`src/calculus/integrate_gaussian.c`; indefinite cascade
right after Fresnel, `Integrate\`$LastCascadeStage` `"Gaussian"`; definite
cascade right after the piecewise split, ahead of residue and Newton-Leibniz).
It owns finite sums of `K x^n E^(Q(x))` with `K` free of `x` and `Q` a quadratic
in `x`, with any `x`-free coefficients: `Pi`, `E`, `Sqrt[2]`, symbols and
complex numbers. Before matching:
- the `x`-free factors are set aside
- `Sin`/`Cos`/`Sinh`/`Cosh` of a polynomial become exponentials, so
  `E^(-a x^2) Cos[b x]` is two Gaussians
- an `x`-free base is read as `c^u = E^(u Log[c])`
- the exponents of the exponential factors of each term are added, so a
  product of Gaussians is one square.

Terms with the same expanded exponent are grouped and the square is completed
once per group. With `A = -Coefficient[Q, x, 2]` and vertex
`h = Coefficient[Q, x, 1]/(2 A)`, the constant `k = Q(h)` is found by
substituting `h` into the exponent as written, so `x`-free parts stay one factor
`E^k` (`E^(-Pi (y - 3)^2)`) and never enter the polynomial coefficients. The
moments `I_m = INT t^m E^(-A t^2) dt` satisfy
`I_m = -t^(m-1) E^(-A t^2)/(2 A) + (m - 1)/(2 A) I_(m-2)`, with
`I_0 = Sqrt[Pi]/(2 Sqrt[A]) Erf[Sqrt[A] t]`. The antiderivative is
`E^k (R(t) E^(-A t^2) + B Sqrt[Pi]/(2 Sqrt[A]) Erf[Sqrt[A] t])`, `t = x - h`.
`Erf[s t]/s` is even in `s`, so this holds for every `A != 0`. A real negative
`A` (`E^(+x^2)`) is written with `Erfi`.

Definite integrals evaluate that bracket at the endpoints. At an infinite
endpoint the bracket tends to `R -> 0` and `Erf -> +-1` exactly when
`Re[A] > 0`, which is the convergence condition. That condition is reduced under
the assumptions:
- proved: dropped
- `Re[A] < 0` proved: `Integrate::idiv`, and the integral stays unevaluated
- undecided: carried as `ConditionalExpression[..., Re[a] > 0]`
- `Re[A] == 0` (the Fresnel line): declined to the stages that own it.

Groups that share `E^k` (the two halves of a `Cosh`) are merged, so their `Erf`
terms cancel. When the integrand is real and only `TrigToExp` made the value
complex, `E^(r + I q)` is rewritten as `E^r (Cos[q] + I Sin[q])` (an identity
for every value of the symbols) and the conjugate halves cancel.

Tests: `tests/test_integrate_gaussian.c` covers the issue's input and its exact
form, 25 nearby classes, double integrals, antiderivatives, and the divergent
and conditional cases. Every value is checked against a 30-digit `NIntegrate`,
within a time bound.

### The variable of a definite integral is local (issue #225; v0.7476)

The variable of `Integrate[f, {x, a, b}]` belongs to the integrand (and to the
limits of any spec written after it), not to its own limits. So in
`Integrate[E^(-t), {t, 0, t}]` the `t` of the upper limit is free, and the value
is `1 - E^(-t)`, the same as `Integrate[E^(-u), {u, 0, t}]`. When a limit
mentions the spec's own variable, the definite driver renames that variable to a
fresh `t$nnn` in the integrand and in the limits of the specs inside it, and
integrates that. A value that still names the fresh symbol is discarded, and the
call stays as written. `Assumptions` keep naming the free `t`, and
`Integrate::idiv` names the variable as the user wrote it. In an iterated
integral, `Integrate[x y, {x, 0, x}, {y, 0, x}]` is `x^4/8`: the inner limit's
`x` is the outer variable, and the outer limit's `x` is free. A variable that an
inner spec binds again (`{t, 0, t}, {t, 0, 1}`) is left alone.

### The definite dispatcher: messages, assumptions, regions (review 2026-12-30)

**Messages.** The cascade tries one stage after another, and most of them only
probe. Their warnings (`Power::infy` from a limit at an infinite end,
`Greater::nord` from a residue classification, a sub-range's `Integrate::idiv`)
used to print beside the value a later stage found, so
`Check[Integrate[Sech[x]^2, {x, -Infinity, Infinity}], "FAILED"]` was
`"FAILED"`. Now a definite call holds every message (`mth_msg_hold_begin`,
`src/message.h`) and replays at its end: on an answer, the messages of the
stage that answered, less any `Integrate::idiv` (a value contradicts it); on a
decline, only the cascade's own `Integrate::*` diagnostics, each distinct text
once. A `Quiet` or `Check` inside the call sees its messages as before, and a
held message reaches `$MessageList` and the `General::stop` count only when it
is replayed.

**An assumption on the variable of integration.** The variable is bound, so an
assumption that mentions it is about a different, free symbol: every conjunct
that mentions a variable of integration is dropped before any stage sees the
assumptions, from the option and from the ambient `$Assumptions` (which
`Refine` and `Limit` read inside the stages). A comparison chain is split into
its links first, so `0 < a < x` keeps `0 < a`.
`Integrate[Abs[x], {x, -1, 1}, Assumptions -> x > 0]` is `1` (the reference
gives `0`, which is wrong). No message is given: such an assumption cannot
change the value, like an assumption on a symbol the integral does not contain.

**Contradictory assumptions.** From a contradiction every convergence condition
follows. As in the reference, the integral stays unevaluated with
`Integrate::cas` when `Reduce[assumptions, vars]` is `False` (0.5 s CPU budget
an undecided `Reduce` is no contradiction), or with `Integrate::fas` for the
literal `Assumptions -> False`. Only for the user's call: the stages' own
sub-integrals carry derived assumptions.

**An assumption must not lose an answer.** When a call whose assumptions
mention a symbol of a limit declines without proving divergence, it is run
again without them (option dropped, `$Assumptions` blocked to `True`), and that
answer is taken under the assumptions: a `ConditionalExpression`'s condition is
refined (`True` gives the value, `False` no answer, anything else the narrower
condition). `Integrate[Sqrt[x], {x, 0, b}, Assumptions -> b < 0]` is
`(-2 I/3) (-b)^(3/2)`. An assumption only on the integrand's parameters is not
retried: it is what decides convergence, and the cascade without it only has
more to do.

**A limit that is no number.** An `Indeterminate` limit makes the integral
`Indeterminate`, and a `ComplexInfinity` limit (no direction) leaves it
unevaluated, as in the reference; neither is an `Integrate::idiv`.

**Regions.** `Integrate[f, {x1, ..., xn} \[Element] reg]` takes the membership
condition of `reg` (an `ImplicitRegion`'s condition renamed to the `xi`
`Rectangle`, `Cuboid`, `Disk` and `Ball` with a scalar radius directly
otherwise `RegionMember`), puts it through
`LogicalExpand[Reduce[cond, {x1, ..., xn}, Reals]]`, and sums the iterated
integrals of the cells `lo1 <= x1 <= hi1 && lo2(x1) <= x2 <= hi2(x1) && ...`.
`Integrate[1, {x, y} \[Element] Disk[]]` is `Pi`, the annulus
`1 <= x^2 + y^2 <= 4` gives `3 Pi`. A condition in another shape, or a cell
integral that stays unevaluated, leaves the input as written.

Tests: `test_defint_review_f5` in `tests/test_integrate_dispatch.c`.

### The integrand on its real range (issue #280)

Over a real-axis spec the variable is real. An integrand that applies `Re`,
`Im`, `Conjugate`, `Arg`, `Abs` or `Sign` to an expression in it is therefore
refined, ahead of every stage, under the spec's own range fact (`a < x < b`
when the order is proved, `Min[a, b] <= x <= Max[a, b]` otherwise) and the
assumptions. The fact fails only at the endpoints, a null set, so the integral
is unchanged. `Integrate[E^(2 Re[y]), {y, 0, 5}]` is `(E^10 - 1)/2`, and
`Integrate[Arg[y], {y, -2, -1}]` is `Pi`. A complex line is not refined.

### Definite integration (Newton-Leibniz)

`Integrate[f, {x, xmin, xmax}]` gives the definite integral by the
**fundamental theorem of calculus** (`src/calculus/integrate_newton_leibniz.c`,
exposed explicitly as `Integrate\`NewtonLeibniz[f, {x, xmin, xmax}]` and as
`Method -> "NewtonLeibniz"`).  The mechanism:

1. Antidifferentiate `f` with the ordinary indefinite cascade to get `F`.  If
   no closed antiderivative exists, the definite integral is left unevaluated
   — never assigned a wrong value.  An `F` that is not finite (it is, or holds,
   `Indeterminate` / `ComplexInfinity` — an indefinite stage that divided by
   zero) is likewise "no antiderivative": the stage declines silently and the
   cascade continues; it is never read as divergence (no `Integrate::idiv`).
2. Locate the real poles of the **integrand** `f` strictly inside
   `(xmin, xmax)` via `Integrate\`SingularPoints` (roots of
   `Denominator[Together[f]]`, **plus** the `Cos[u] == 0` / `Sin[u] == 0` zeros
   under any `Tan`/`Cot`/`Sec`/`Csc` head — these are invisible to
   `Denominator[Together[·]]` because the evaluator keeps the atomic trig head and
   re-canonicalizes `Sin/Cos` back to it, so `Tan[x]` has denominator `1` —
   **plus** the poles of every compound argument of a non-rational head, the `0`
   of `E^(1/x)`, which `Together` leaves inside the head: `Integrate[E^(1/x) x,
   {x, -1, 1}]` diverges and emits `Integrate::idiv`). A
   pole family that `Solve` returns periodically (`Pi/2 + C[1] Pi`) is enumerated
   to its concrete interior members. A continuous `f` has an antiderivative that
   is pole-free where `f` is, so only `f`'s own poles bound the segments.
   **Cuts and complex stretches (unreleased, review R3 D04).** The real poles of an
   `ArcTanh`/`ArcCoth` argument are breakpoints too, taken by their one-sided limits
   (`ArcTanh[I t] = I ArcTan[t]` jumps by `I Pi` where `t` passes through infinity), and an
   integrand counts as complex inside the interval when a radicand is negative on any
   subinterval, found from the radicand's real roots rather than from a few samples. So
   `Integrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], {x, 4, 10}]`, imaginary on `[4, 4.152)`
   alone, is `-I/8 ArcTan[71 Sqrt[13/3]] + 1/8 ArcTanh[39563/1316721 Sqrt[3323/3]]`
   (it said `Integrate::idiv`), and `{x, 0, 4}` is
   `-I Pi/4 + I/8 ArcTan[71 Sqrt[13/3]] - I/8 ArcTan[781/10001 Sqrt[71]]` (it declined). A
   constant algebraic factor read at an algebraic breakpoint is reduced (`RootReduce`).
3. Split `[xmin, xmax]` at those poles and form the telescoping sum
   `Σ (F(p_{i+1}⁻) − F(p_i⁺))`, evaluating each boundary through the `Limit`
   engine: a plain limit at infinite endpoints, a one-sided limit
   (`Direction -> "FromBelow"/"FromAbove"`) at interior poles, and direct
   substitution at ordinary finite endpoints.  Improper integrals thereby
   acquire their correct finite value; a genuinely divergent integral emits
   `Integrate::idiv` and is left unevaluated.  An endpoint where substitution
   is singular takes the one-sided limit; the `Limit` engine resolves an
   integer-step head (`Floor`, `Ceiling`, `Round`, `IntegerPart`) wherever it
   sits in the expression — locally constant off its jumps, and on one side of
   a jump — so the continuous Weierstrass form
   `2 ArcTan[Tan[x/2]/Sqrt[3]]/Sqrt[3] + 2 Pi Floor[(x - Pi)/(2 Pi)]/Sqrt[3]`
   is taken at a `Tan[x/2]` pole: `Integrate[1/(2 + Cos[x]), {x, 0, 3 Pi}] =
   Sqrt[3] Pi`, `Integrate[1/(1 + Sin[x]^2), {x, 0, 3 Pi}] = 3 Pi/Sqrt[2]`.
   A symbolic-exponent boundary value `0^e` is settled by `Refine` under the
   assumptions (`Integrate[x^n, {x, 0, 1}, Method -> "NewtonLeibniz",
   Assumptions -> n > -1] = 1/(1 + n)`).
4. **Continuity of an `ArcTan` of a quotient (issue #273).** `ArcTan[u]` in `F`
   with `u` algebraic in `x` can jump only at a zero of the base of a negative
   power in `u`. On a range proved forward under the assumptions, `Reduce` of
   `base == 0 && a < x < b && assumptions` over every variable either proves
   there is no such zero, or the value goes to the numeric cross-check, which a
   symbolic parameter rules out. So `Integrate[Sqrt[1 + a - y^2], {y, -Sqrt[1 + a],
   Sqrt[1 + a]}, Assumptions -> a > 0]` is `(1 + a) Pi/2`, whose `ArcTan[y/Sqrt[1 + a - y^2]]`
   has its poles at the endpoints.

`Integrate[f, {x, a, b}, {y, c, d}, …]` gives the iterated multiple integral,
reduced innermost-first (the last spec is the inner integral), so an inner
bound may depend on an outer variable.  Indefinite and definite specs mix the
same way: `Integrate[x, x, y]` is `x^2 y/2` and `Integrate[x y, {x, 0, 1}, y]`
is `y^2/4`; if an inner integral does not close, the call stays unevaluated.

Each inner integral is taken knowing the ranges of the outer variables: the
spec `{x, a, b}` of an outer variable contributes `a < x < b` (or `b < x < a`,
by the proved order; `Min[a, b] <= x <= Max[a, b]` when the order is not
known), `x > a` / `x < b` for a half-infinite range and `Element[x, Reals]`
for the whole line, conjoined with the `Assumptions` option (or
`$Assumptions`).  A fact is added only for a real-axis spec whose finite
limits are provably real, so a symbolic limit adds nothing unless the
assumptions make it real.  The ranges are strict because the endpoints are a
null set of the outer integral: `Integrate[E^(-x y), {x, 1, 2}, {y, 0,
Infinity}] = Log[2]`, `Integrate[Abs[x + y], {x, 0, 1}, {y, 0, 1}] = 1`,
`Integrate[Abs[r (r Cos[t] - 5)], {t, 0, 2 Pi}, {r, 0, 2}] = 20 Pi` (issue #231).

`Integrate\`SingularPoints[expr, {x, a, b}]` returns the sorted list of the
interior real poles used for the split — exposed for inspection and reuse.

**Half-line King reflection.** The reflection stage (`x g(x)` on `[0, c]` with `g`
invariant under `x → c − x`) requires a finite `c`. On `[0, ∞)` it used to
substitute `x → ∞ − x` and raise `Infinity::indet`, so
`Check[Integrate[x Exp[−p x^2] BesselJ[0, b x], {x,0,∞}, Assumptions -> p>0 &&
b>0], "msg"]` returned `"msg"` although the integral closes to
`E^(−b²/(4p))/(2p)`.

**Cauchy principal value.** `Integrate[f, {x, a, b}, PrincipalValue -> True]`
computes the Cauchy principal value across an interior pole. It is defined only
for **odd-order** poles (the integrand changes sign across the pole, so the
symmetric one-sided divergences cancel); the value is then `Re[F(b) − F(a)]`
with the real-branch antiderivative — the branch-cut crossing at each pole
contributes a purely imaginary `I Pi` (residue) that `Re` removes. An
**even-order** interior pole has no principal value and emits `Integrate::idiv`.
With no interior pole the option is a no-op. Examples: `∫₋₁¹ dx/x = 0`,
`∫₀³ dx/(x−2) = −Log 2`, `∫₀² x/(x²−1) dx = ½ Log 3`.
A **symbolic** interior pole proved interior under the assumptions is placeable
when it is the only one (the breakpoints are then `[a, p, b]`), and for the
principal value it must be provably **simple** (`Limit[(x−p) f, x → p]` a
nonzero finite residue): ,
without `PrincipalValue` the same integral emits `Integrate::idiv`. Several
symbolic poles are placed in the order the assumptions prove, and each must be
simple: `Integrate[1/((x − a)(x − b)), {x, −1, 1}, PrincipalValue -> True,
Assumptions -> −1 < a < b < 1]` is `(Log[(1−b)/(1+b)] − Log[(1−a)/(1+a)])/(b − a)`
(as Logs of linear factors); poles the assumptions cannot order (which may
coincide) leave the integral unevaluated. The real part is written as Logs of
moduli under the assumptions: `Re[Log[u]]` is `Log[±u]` and `Re[ArcTanh[u]]`
is `(Log[|1 + u|] − Log[|1 − u|])/2` once the signs are decided, and a Log of a
factorable argument is split ( for b < 1), so
. The
realness check on a symbolic PV samples a point that satisfies the assumptions
(under `0 < a < b` not `a = b`), and the final `Refine` reads `Re[Log[b]]` as
`Log[b]` for `b > 0`, so .

**Continuous branch-form antiderivatives.** Many continuous periodic integrands
(e.g. `1/(2 + Cos[x])`) antidifferentiate to a Weierstrass branch form that is
*already continuous* — an `ArcTan[Tan[x/2] …]` term whose jump is exactly
cancelled by an accompanying `Floor` step — so `F(b) − F(a)` by direct
substitution is the correct value with no interior split.  To stay correct when
an antiderivative could instead carry a genuine *uncorrected* branch jump, a
result built from a step head (`Floor`, `Sign`, …), an inverse-trig node over
a pole-bearing trig head, a **radical whose radicand vanishes inside the
interval** (the real branch can kink there), or an **incomplete elliptic
integral** in x (its `ArcSin[g(x)]` amplitude is real only where `|g| ≤ 1`, and
the antiderivative is written for one branch of the radical: on
`[5/6, 5/4]` that of `Sqrt[(5/4 - x)(x - 5/8)/(7/4 - x)]` telescoped to the
negative of the integral) is accepted only when a numeric
`NIntegrate` cross-check agrees; otherwise the integral is left unevaluated
rather than risking a wrong value. As a final net, a real-looking integrand
whose folded value has a **provably-nonzero imaginary part** is treated as a
branch-crossing artifact (`Integrate::idiv`), never returned as a complex number
-- unless the integrand itself takes non-real values inside the interval
(sampled at seven interior points): `PolyLog[2, x]` past `x = 1`, `Sqrt[x - 1]`
on `(0, 2)`, `Log[x]` on `(-1, 1)`. Then the value is complex legitimately and is
accepted when it agrees with a complex `NIntegrate`:
`Integrate[x PolyLog[2, x], {x, 0, 2}]` = `-1 + 3/4 I Pi + 2 PolyLog[2, 2]`,
`Integrate[Sqrt[x - 1], {x, 0, 2}]` = `2/3 + 2/3 I`,
`Integrate[Log[x], {x, -1, 1}]` = `-2 + I Pi`.

**Never-vanishing denominator factors.** The pole scan solves each factor of
`Denominator[Together[f]]` separately and skips `E^u` factors, which never
vanish. `Together[E^-t/t^2]` has the denominator `t^2 E^t`, which `Solve` cannot
treat as one unit, so before this the pole set was undecidable and every improper
`e^{−t}/tⁿ` integral declined: , and  (`= E^−x − x Gamma[0,x]` for `x > 0`) in
0.1 s. The latter used to run for more than a minute in DiffUnderInt.

### Branch-cut crossings of the antiderivative (v0.6539)

A smooth integrand can antidifferentiate to `F` containing a two-argument
`ArcTan[u, v]` (it jumps by `2 Pi` where `v` changes sign with `u < 0`), or a
`Log`, `Arg` or fractional power of a non-real argument (it jumps where the
imaginary part changes sign). Each real zero of `v` (of the imaginary part)
inside `(a, b)` is a breakpoint at which `F` is taken by its one-sided limits,
and a finite endpoint of such an `F` is taken by its one-sided limit too. A
crossing that cannot be located forces the numeric cross-check. Likewise a
boundary substitution that sends the argument of a cut head
(`ExpIntegralEi`, `CosIntegral`, `ArcTanh`) to infinity is replaced by the
one-sided limit, since `Ei[Log[0] - 7 I/3]` evaluates to `Ei[-Infinity] = 0`
after the imaginary part has been absorbed.

### Branch points of a real Log argument; periodic branches on a half-line (v0.6542)

- The real zeros of the argument of `Log`, `Arg` or a fractional power in `F`
  (a sign change of a real argument is a branch point: `Log` jumps by `I Pi`) are
  breakpoints too: `Integrate[Log[5/6 + Log[x]], {x, 0, 1}]` carries the
  `I Pi E^(-5/6)` from `(0, E^(-5/6))`.
- The piecewise stage (Abs/Sign/step integrands) records when a breakpoint could
  not be placed (a periodic root family on an infinite range, a Solve that does
  not answer, a root still in `x`) and then declines rather than resolving a
  piece at one test point. A symbolic periodic family on a finite range is placed
  by ratio (`k` strictly between `(a - base)/P` and `(b - base)/P`). On a
  half-line `[a, Infinity)` an integrand `E^(lam x) P(x)` with `P` periodic of
  period `T` (checked by `PossibleZeroQ`) and `Re[lam] < 0` closes as
  `Integrate[f, {x, a, a + T}]/(1 - E^(lam T))`:
  `Integrate[Abs[Sin[a x]] E^(-s x), {x, 0, Infinity}, Assumptions -> a > 0 && s > 0]`
  is `a (1 + E^(-Pi s/a))^2/((1 - E^(-2 Pi s/a)) (a^2 + s^2))`, and
  `LaplaceTransform[Abs[Sin[t]], t, s]` is `(1 + E^(Pi s))/((-1 + E^(Pi s)) (1 + s^2))`.

### Special-function cuts, excluded parameter values, non-real poles (review 2026-12-30)

- **The cuts of the special functions.** Every special function with a branch
  cut is in the stage's cut table (`NL_CUTS`): `ExpIntegralEi`, `CosIntegral`,
  `CoshIntegral`, `LogGamma`, `ExpIntegralE`, `Gamma[a, z]` and
  `Gamma[a, z0, z1]`, `LogIntegral`, `PolyLog`, `Hypergeometric2F1` (and
  regularized), `HypergeometricPFQ` with p = q + 1, `HypergeometricU`, the Bessel
  functions (J and I of non-integer order), incomplete `Beta`, `EllipticK`,
  `EllipticE`, `ProductLog`, and the inverse circular and hyperbolic functions.
  `F` crosses a cut where the imaginary part of its argument changes sign on the
  cut segment, or, for a real argument, where it passes an end of the segment.
  Every crossing inside the range, and every finite endpoint that lies strictly
  inside a cut, is a breakpoint. There `F` is read from each side exactly: the
  principal value, its Schwarz reflection, or the principal value plus or minus
  the jump (or half of it). The jump has a closed form for each head. The
  candidate kept is the one that matches `F` a distance of 10^-120 from the point,
  at 250 digits. A crossing whose side values do not match is not evaluated:
  the stage declines, unless the Limit engine knows that head's sides (`Ei`,
  `Ci`, `Chi`). The entire and meromorphic heads are listed as cut-free. When
  `F` contains a built-in head that is in neither table, its value is accepted
  only after a numeric cross-check, which is complex for a complex integrand.
  With a symbolic bound the stage declines.
  `Integrate[E^(-I x)/(x - I), {x, -Infinity, Infinity}]` is `0`; it was
  `-2 I E Pi`, because `E ExpIntegralEi[-1 - I x]` jumps at `x = 0`.
  `Integrate[Cos[x]/(x - I), {x, -Infinity, Infinity}, Method ->
  "NewtonLeibniz"]` is `I Pi/E`, and `Integrate[Log[2 + Sin[x]], {x, 0, 2 Pi}]`,
  whose `PolyLog[2, .]` crosses its cut, is `2 Pi (Log[2 + Sqrt[3]] - Log[2])`
  (it was unevaluated).
- **Parameter values the antiderivative excludes.** Take each x-free factor `d`
  of a denominator of `F` that the assumptions do not prove nonzero, and the
  generic value `V`. If `V` has a finite value at `d = 0` that differs from the
  integral computed there afresh, the result is
  `Piecewise[{{special value, p == r}, ...}, V]`. A special value that cannot be
  computed leaves `ConditionalExpression[V, d != 0]`. A `V` that is undefined at
  `d = 0` is the generic answer and is kept: `Integrate[Cos[n x], {x, 0, 2 Pi}]`
  is `Sin[2 n Pi]/n`. With `Assumptions -> Element[n, Integers]` it is
  `Piecewise[{{2 Pi, n == 0}}, 0]` (it was `0`), and
  `Integrate[Sin[n x] Sin[m x], {x, 0, Pi}, Assumptions -> Element[n | m,
  Integers] && n > 0 && m > 0]` is `Piecewise[{{Pi/2, m == n}}, 0]`.
- **Non-real parametric poles.** A root of a denominator that the assumptions
  prove non-real (`x -> I a` under `a > 0`, `x -> a + I` for real `a`) is no
  pole. `Solve` over the Reals keeps such roots, and they made smooth integrands
  "divergent" (`Integrate::idiv`): `Integrate[1/((x - a)^2 + 1), {x, 0, 1},
  Assumptions -> Element[a, Reals]]` is `ArcTan[a] - ArcTan[a - 1]`. With a
  parameter, a `Log`, fractional power or two-argument `ArcTan` that is on its
  cut at a breakpoint is read from each side under the assumptions. The side is
  given by the sign of the argument's imaginary part beside the point:
  `Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> a < 0]` is
  `-2 I Pi - Log[a - I] + Log[a + I]`, which equals `2 I ArcTan[1/a]`. A node the
  assumptions cannot place (`Element[a, Reals]` alone) declines, with no message.
- **Divergence at an infinite endpoint.** With an infinite endpoint, the stage
  asks the convergence certificate first, and a proof of divergence emits
  `Integrate::idiv` at once. Every limit at an infinite endpoint also runs
  under a 10 s budget. `Integrate[x^(p - 1) Cos[x], {x, 0, Infinity},
  Assumptions -> p > 1]` reports the divergence in under a second; it ran past
  60 s.
- **A periodic pole family against a symbolic bound.** A root family such as
  `Pi/2 + C[1] Pi` with a symbolic bound is placed member by member, for
  `k = -16..16`, using `Refine`. This needs the assumptions to put both bounds
  inside the window those members span; otherwise the stage declines as before.
  `Integrate[Tan[x], {x, 0, b}, Assumptions -> 0 < b < Pi/2]` is
  `-Log[Cos[b]]`. Under `2 < b < 3` the integral diverges (`Integrate::idiv`).
- **The hull certificate for a symbolic bound (issue #282).** An
  antiderivative that needs a numeric continuity check (a polylogarithm ladder
  in `E^(I x)`, a `RootSum`, a head with unknown cuts, a pole set `Solve`
  cannot place) used to be refused whenever a bound was symbolic. Every
  interval the assumptions admit lies inside one numeric interval, the hull:
  the least and greatest values the bounds can take, by interval arithmetic
  over the numeric bounds the assumptions put on each parameter. When `F` is
  a continuous antiderivative on the whole hull, `F(b) - F(a)` holds for every
  admitted bound. Continuity is checked piece by piece: `F(q) - F(p)` against a
  Gauss–Legendre value of the integral, with bisection, so a jump of `F`
  survives and refuses. The value is also compared with `NIntegrate` at sample
  points of the region. `Integrate[x Tan[x], {x, -1, t}, Assumptions -> 0 < t < 1]`
  is now the dilogarithm form `F(t) - F(-1)`, with
  `F = -I x^2/2 - x Log[1 - I E^(-I x)] - x Log[1 + I E^(-I x)] - I PolyLog[2, -I E^(-I x)] - I PolyLog[2, I E^(-I x)]`.
  A range that reaches a pole (`0 < t < 2`) or a cut of `F`
  (`x/(2 + Cos[x])` on `{0, t}`, `0 < t < 5`), or a range with no numeric
  bound (`t > 0`), stays unevaluated.
- **Endpoints at the symbolic roots of a radicand** (issue #312). Substituting
  `y = (5/3) Sqrt[9 - x^2]` into `Sqrt[225 - 25 x^2 - 9 y^2]` gives
  `Sqrt[225 - 25 x^2 - 25 (9 - x^2)]`. The radicand is zero, but `Plus` does not
  distribute, so it doesn't look like zero. A boundary value with a reciprocal
  of such a base is now not taken as a closed form, and a one-sided limit is
  used instead. `Limit` zeroes a radical or reciprocal base that `Together`
  proves zero after substituting a symbolic point. `Series` zero-tests a
  symbolic leading coefficient before a fractional power or a `Log` (as the
  inverse already did), so it gives the Puiseux expansion there. `Refine`
  splits `Log[c p]` into `Log[p] + Log[c]` for a negative or complex numeric `c` and a compound `p`
  that it proves positive factor by factor. The issue's ellipsoid,
  `Integrate[3 x^2 - y, {x, -3, 3}, {y, -(5/3) Sqrt[9 - x^2], (5/3) Sqrt[9 - x^2]},
  {z, (45 - 2 Sqrt[225 - 25 x^2 - 9 y^2])/15, (45 + 2 Sqrt[225 - 25 x^2 - 9 y^2])/15}]`,
  is `216 Pi` in about 3 s with no message. Before, it printed `Power::infy` and
  ran on. `Integrate[Sqrt[1 - y^2/b^2], {y, -b, b}, Assumptions -> b > 0]` is
  `b Pi/2`, and the ellipsoid with semi-axes `a, b, c` (as a double integral of
  `2 c Sqrt[1 - x^2/a^2 - y^2/b^2]`) is `4/3 a b c Pi`.

**A dependent logarithm is a constant away from its value** (v0.7673). `Log[E^x]` is `x`
only for `|Im x| < Pi`; elsewhere the two differ by a constant. `RischTranscendental` checks
its answer on the integrand itself, and when it fails integrates with `Log[E^x] = x + K` and
puts `K = Log[E^x] - x` back: `E^x^2 Log[E^x]` gives
`E^x^2/2 + 1/2 Sqrt[Pi] Erfi[x] (Log[E^x] - x)`. An answer singular at `K = 0`
(`1/(x Log[E^x])`) is refused, and the integral stays unevaluated.

**No `Integrate::nonelem` for an integrand that is zero on part of its domain** (v0.7673).
`(Log[x^2] - 2 Log[x]) E^x^2` is zero for `x > 0` and not elementary for `x < 0`; no single
verdict fits, so every method that can prove non-elementarity reports `Integrate::incomplete`
instead, and no `ElementaryIntegralQ` predicate returns `False`. The test is numerical: `f` is
zero at a sample point, real or complex, and at two neighbours (`integrate_vanishes_on_region`,
`src/calculus/integrate_sample.c`). It can only withdraw a certificate. The package entries
``Bronstein`BronsteinIntegrate`` and ``Trager`TragerIntegrate`` return the engine's own certificate,
which holds on a region.

**No `Integrate::nonelem` from a definite integral.** `Integrate::nonelem` says
that an *antiderivative* is not elementary, so only the indefinite form issues
it. A definite integral never does, whatever its Newton-Leibniz probe proved and
whichever method is pinned (`"Trager"`, `"Bronstein"`, `"RischTranscendental"`,
...): one that cannot be evaluated is returned unevaluated, silently, and
`Check[]` does not take its failure branch. Until now the outermost definite
frame printed the probe's held message when the whole call declined, so
`Integrate[1/(1 + (x + Tan[x])^2), {x, -Infinity, Infinity}]` reported that the
integrand "has no antiderivative elementary in x" (true, and irrelevant: the
value is `Pi`). `Integrate[x^x, {x, 1, 2}]` stays unevaluated with no message
`Integrate[x^x, x]` still prints `Integrate::nonelem`.

### Glasser's Master Theorem

`Integrate[f, {x, -Infinity, Infinity}]` where `f` depends on `x` only through
one subexpression

    u = k x - a + Sum_j r_j/(x - b_j) + Sum_m c_m Tan[w_m x + d_m] + Sum_n e_n Cot[v_n x + g_n]

is `Integrate[F[y], {y, -Infinity, Infinity}]/Abs[k]`, `f = F[u]`
(`src/calculus/integrate_glasser.c`; `Integrate\`Glasser[f, {x, -Infinity,
Infinity}]`, `Method -> "Glasser"`). The conditions, all of which must be
*proved* (exactly, or under `Assumptions`), else the stage declines silently:

- finitely many terms; `k`, `a`, `r_j`, `b_j`, `c_m`, `w_m`, `d_m`, `e_n`,
  `v_n`, `g_n` real, `k != 0`, and at least one pole term
- every **pole residue** of `u` of the sign opposite to `k`: `k r_j < 0`
  `Tan[w x + d]` has residue `-1/w` at each pole, so `k c_m w_m > 0`
  `Cot[v x + g]` has residue `1/v`, so `k e_n v_n < 0`
- the rational part, after `Apart`, has simple poles only: linear
  denominators, or quadratics with a positive discriminant (two real roots,
  e.g. `x - 2 x/(x^2 - 2)`), and a polynomial part of degree exactly 1
- `F` **absolutely** integrable on the line: the convergence certificate
  (`Integrate\`ConvergenceCertificate`) for its local behaviour, and
  `Limit[(1 + y^2)^(3/4) F[y], y -> +-Infinity] == 0` for its tails, so a
  conditionally convergent `F` (`Sin[y]/y`) is declined
- `Integrate[F[y], {y, -Infinity, Infinity}]` closes to a definite value (no
  `ConditionalExpression`, no unevaluated `Integrate`).

Why these signs. Mittag-Leffler gives `Tan[t] = -Sum_k 1/(t - (k + 1/2) Pi)` and
`Cot[t] = Sum_k 1/(t - k Pi)` with no entire part, so `x + Tan[x]` is
`x - Sum_k 1/(x - (k + 1/2) Pi)`: Glasser's form with infinitely many poles, all
of the right sign. With every residue opposite to `k`, `Im u(z)` has the sign of
`k Im z` off the real axis, so for real `y` all roots of `u(z) = y` are real and
simple, and the residue sum of `1/(u(z) - y)` over circles that avoid the poles
(on which `u(z) = k z + O(1)`) is `Sum_i 1/u'(x_i) = 1/k`. That is the
measure-preserving property behind the change of variables. With a residue of
the other sign (`x - Tan[x]`, `x + Cot[x]`, `x + 1/x`) roots leave the real
axis and the identity fails, so those are declined.

| Input | Result |
|---|---|
| `Integrate[1/(1 + (x + Tan[x])^2), {x, -Infinity, Infinity}]` | `Pi` |
| `Integrate[1/(1 + (x - Cot[x])^2), {x, -Infinity, Infinity}]` | `Pi` |
| `Integrate[Exp[-(x + Tan[x])^2], {x, -Infinity, Infinity}]` | `Sqrt[Pi]` |
| `Integrate[1/(1 + (x - 1/x)^2), {x, -Infinity, Infinity}]` | `Pi` |
| `Integrate[Exp[-(x - 3 - 2/(x - 1))^2], {x, -Infinity, Infinity}]` | `Sqrt[Pi]` |
| `Integrate[1/(1 + (x - 1/(x - 1) - 2/(x + 3))^2)^2, {x, -Infinity, Infinity}]` | `Pi/2` (was 2.6 s by residues, now 8 ms) |
| `Integrate[1/(1 + (2 x + 1 - 1/x)^2), {x, -Infinity, Infinity}]` | `Pi/2` |
| `Integrate[1/(1 + (x - a/x)^2), {x, -Infinity, Infinity}, Assumptions -> a > 0]` | `Pi` |
| `Integrate[1/(1 + (x - Tan[x])^2), {x, -Infinity, Infinity}]` | unevaluated, no message |
| `Integrate[Sin[x - 1/x]/(x - 1/x), {x, -Infinity, Infinity}]` | unevaluated (`F` only conditionally convergent) |

Under Automatic the stage runs after Piecewise and before Residue (which grinds
on the rational members) and Symmetry (whose half-line reduction of a `Tan`
member cannot close). It is structurally gated: an integrand with no `Plus` or
`Times` of `x` holding a pole term (`1/(x - b)`, `Tan`, `Cot`) is rejected
before any algebra. Its probes (`Apart`, `Simplify`, `Limit`, the integral of
`F`) run with messages suppressed and kept out of `Check[]`. Tests:
`tests/test_integrate_glasser.c`, each value cross-checked numerically (the
`Tan`/`Cot` members by a Richardson-extrapolated sum over periods).

### Logarithmic substitution (issue #257)

An improper integral of a function of `Log[x]` times monomials,

    Integrate[x^p G(Log[c x^q]), {x, a, b}],   a = 0 or b = Infinity,

is evaluated by the exact change of variables `x = x0 E^(sigma t)`, anchored at
the finite end so that the new range starts at `t = 0`
(`src/calculus/integrate_logsubst.c`; `Integrate\`LogSubstitution[f, {x, a, b}]`,
optionally `Assumptions -> cond`):

| Interval | Substitution | New range |
|---|---|---|
| `[a, Infinity)`, `a > 0` | `x = a E^t` | `[0, Infinity)` |
| `(0, b]`, `b > 0` | `x = b E^-t` | `[0, Infinity)` |
| `(0, Infinity)` | `x = E^t` | `(-Infinity, Infinity)` |

The integral becomes a Laplace-type integral in `t` (a Gaussian, for the
log-normal family on the whole line), handed back to `Integrate`, so the
Mellin, Gaussian and Newton-Leibniz stages close it with their convergence
conditions. The class: `x^p` is any sum of monomial factors (`p` free of `x`,
symbolic allowed), `G` any expression in logarithms `Log[c x^q]` with `c > 0`
and `q` real numbers. Every step is exact: `Log[x] -> Log[x0] + sigma t` is an
identity of values, `x^p -> x0^p E^(sigma p t)` holds for every complex `p`
because both factors are positive reals, and `(k t)^r -> k^r t^r` (with
`(-1)^r` for `k < 0`) is taken only on `t >= 0`. An integrand with `x` anywhere
else (`1 + x`, `E^x`, `Log[1 + x]`, `Log[-x]`) or a proper interval is declined
at once. A transformed integral proved divergent reports `Integrate::idiv` under
the user's integral. Under `Automatic` the stage runs after Newton-Leibniz, so
an integral that stage closes keeps its form; it nests at most twice (a
`Log[Log[x]]` integrand substitutes twice).

| Input | Result |
|---|---|
| `Integrate[Log[u]^k/u^2, {u, 1, Infinity}]` | `ConditionalExpression[Gamma[1 + k], Re[k] > -1]` |
| `Integrate[Log[x]^k x^a, {x, 0, 1}]` | `ConditionalExpression[(-1)^k (1 + a)^(-1 - k) Gamma[1 + k], Re[k] > -1 && Re[a] > -1]` |
| `Integrate[Log[x]^k/x^2, {x, 2, Infinity}]` | `Gamma[1 + k, Log[2]]` |
| `Integrate[Sin[Log[x]]/x^2, {x, 1, Infinity}]` | `1/2` |
| `Integrate[Log[Log[x]]/x^2, {x, 1, Infinity}]` | `-EulerGamma` |
| `Integrate[x^p Exp[-Log[x]^2], {x, 0, Infinity}]` | `E^(1/4 (1 + p)^2) Sqrt[Pi]` |

**`Gamma[a, 0]` in a definite result.** For a symbolic `a` this is the
incomplete gamma at its branch point: `Gamma[a]` when `Re[a] > 0`, a divergent
integral otherwise. Newton-Leibniz (the antiderivative `-Gamma[a, t]` at
`t = 0`) and the G&R table produced it with no condition, even under
assumptions refuting convergence. The definite dispatcher now rewrites each
occurrence to `Gamma[a]` under `Re[a] > 0`, decided against the assumptions:
proved gives the bare value, refuted gives no value, otherwise a
`ConditionalExpression`.

**Mellin strips on `Re s`.** The half-line Mellin engine states its convergence
strip on the real part of the Mellin variable and the decay condition of an
exponential kernel on `Re` of its rate, as `Integrate[x^(s-1) E^(-a x), {x, 0,
Infinity}]` = `ConditionalExpression[Gamma[s]/a^s, Re[s] > 0 && Re[a] > 0]`.
The previous `s > 0` was False at a complex `s` where the integral exists.

### Complex line / contour integration

When a `{x, a, b}` spec has a **non-real endpoint**, or when a spec lists more
than two points `{x, z0, z1, …, zn}`, `Integrate` evaluates the **contour
integral** of `f` along the straight segments `z0 → z1 → … → zn` in the complex
plane (`src/calculus/integrate_line.c`, exposed explicitly as
`Integrate\`LineIntegral[f, {x, z0, …, zn}]`).  Real-endpoint two-point specs
still go through the real-axis Newton-Leibniz path above.

Each segment `a → b` is parametrised by a **real** parameter,
`γ(t) = a + t (b − a)`, `t ∈ [0, 1]`, which reduces the complex problem to the
real machinery already in place:

1. Antidifferentiate `f` in `x` to get `F` (bail if unknown).
2. **On-path singularities** become real roots `t* ∈ (0, 1)` of
   `Denominator[Together[f(γ(t))]]` — a singularity strictly on the contour
   makes the integral divergent (`Integrate::idiv`, left unevaluated).
   `Integrate\`PathSingularPoints[f, {x, z0, …, zn}]` returns those points.
3. The segment value is the continuous change of `F` along the segment, with
   endpoint values taken as **real one-sided limits in `t`** when substitution
   is singular (so a complex-ray approach is a real one-sided limit the `Limit`
   engine can take).  For rational integrands whose antiderivative is a sum of
   logarithms / inverse-tangents of **affine** arguments, the branch-correct
   value is recovered by combining each into a single principal `Log` of a ratio
   `Log[(u(b))/(u(a))]` — exact because a straight segment subtends an angle
   `< π` at any point off it, so closed-contour residues come out exactly.
4. Every segment value is numerically cross-checked against a complex quadrature
   of `f(γ(t)) γ'(t)`; an uncorrectable branch crossing leaves the integral
   unevaluated rather than returning a wrong branch.

### Contour / residue-theorem definite integration

For the classical families of **improper** and **periodic** real integrals that
complex analysis dispatches by summing residues over the poles enclosed by a
standard contour, `Integrate[f, {x, a, b}]` runs a residue-theorem method
**before** Newton-Leibniz (also reachable as `Method -> "Residue"` or
`Integrate`ContourResidue[f, {x, a, b}]`).  Each answer is
**correct-by-construction**: once a family's structural gates hold, the residue
theorem gives the exact value, so there is *no* numeric quadrature crosscheck.
The only post-hoc gate is a self-consistency check that the residue sum closed to
a scalar (no surviving `x`/`Root`) and — for the real-valued families — that its
imaginary part vanishes (a residual `Im` would betray a mis-classified pole); a
failure returns unevaluated and the Newton-Leibniz path takes over.  Under a
pinned `Method -> "Residue"` nothing takes over: the method runs alone, and a
family that declines leaves the integral unevaluated.  Not every family has a
pole: `Integrate[Exp[-x^2], {x, 0, Infinity}, Method -> "Residue"]` is
`Sqrt[Pi]/2` from the residue method itself, through the even half-line and the
pole-free shifted-rectangle (Gaussian) contour below.  Four recognizers:

- **Rational on `(-∞, ∞)`** — `f = P/Q` with `deg Q ≥ deg P + 2` and **no real
  pole**: value `= 2 π i · Σ Res` over the poles in the upper half-plane.  Under
  `PrincipalValue -> True` a **simple** real pole adds `π i · Res` and
  `deg Q = deg P + 1` is admitted as the symmetric limit at infinity, which
  subtracts `π i · lim x f(x)` (`1/(x^2 - 4)` and `x/(1 + x^2)` give `0`,
  `1/(x - I)` gives `I Pi`); a multiple real pole has no principal value.
- **Fourier / Jordan on `(-∞, ∞)`** — `f = R(x) · K` with
  `K ∈ {Cos[a x], Sin[a x], Exp[I a x]}`, `R` rational with `deg`-drop `≥ 1`,
  `a` a nonzero real: with `J = 2 π i · Σ_UHP Res[R Exp[I a x]]` (for `a > 0`),
  `∫ R Cos = Re[J]` and `∫ R Sin = Im[J]`. The bare complex-exponential kernel is
  recognised in both spellings — `Exp[I a x]` and the evaluator-normalised
  `Power[E, I a x]` — and returns `J` directly (`∫ R Exp[I a x] = J`); for
  negative `a` the lower half-plane is closed. Real-exponent `Exp[a x]` is *not*
  a Fourier kernel (it routes to the rectangular family). `Cos`/`Sin` are closed
  via `Re`/`Im` of the single decaying exponential when `R` is real on the axis
  when it is not (`Cos[x]/(x - I)`, a complex parameter) the kernel is split into
  its two exponentials, each closed in its own half-plane, and an `Exp` integral
  with no pole in its closing half-plane is `0` (`E^(-I x)/(x - I)` gives `0`,
  `Cos[x]/(x - I)` gives `I Pi/E`).
- **Rational-in-`{Sin, Cos}` over a full period** `(0, 2π)` or `(-π, π)` — via
  `z = Exp[I x]` on the unit circle: value `= 2 π i · Σ Res` over the poles
  inside the unit disk.  The parameters may be **symbolic under assumptions**,
  including a *coupled* constraint such as `a > b > 0`: the in-disk pole is
  selected at a representative point of the assumption region (from the
  independent bounds, or `FindInstance` when a parameter is bounded only by
  another), and a higher-order parametric pole's residue is taken by the
  analytic-part derivative `Res = (1/(m-1)!) d^{m-1}[N/(lead ∏_{r≠z₀}(z-r)^{m_r})]|_{z₀}`
  — fast where a Laurent series of a symbolic radical pole is not.  E.g.
  `Integrate[1/(a + b Cos[x])^3, {x,0,2π}, Assumptions -> a > b > 0]
  = π(2a²+b²)/(a²−b²)^(5/2)`, and `1/(a + b Cos[x]) → 2π/√(a²−b²)`.  A combined
  `b Cos[x] + c Sin[x]` is handled too: if the `FindInstance` representative is
  degenerate (e.g. `b = c = 0` for `a > √(b²+c²)`, where the pole quadratic loses
  degree), the family retries at a point with every parameter nonzero — sound
  because the integral is analytic wherever no pole sits on the unit circle (a
  circle pole still returns `Integrate::idiv`).  So
  `Integrate[1/(a + b Cos[x] + c Sin[x])^2, {x,0,2π}, Assumptions -> a > √(b²+c²)]
  = 2π a/(a²−b²−c²)^(3/2)`.
- **Parametrized contour over a full period** — a *transcendental* integrand of
  the form `g(Exp[I t]) · (I c Exp[I t])` (the Jacobian of `z = c Exp[I t]`):
  the same `t → −I Log[u]` substitution leaves `G(u) = integrand/(I u)`, whose
  period integral is the contour integral `∮_{|z|=c} g = 2 π i · Σ_{|u_k|<1}
  Res[G, u_k]`.  This is the non-rational sibling of the unit-circle family,
  covering an **essential singularity** at `0`.  Every singularity inside the
  circle is **classified** before a residue is taken: after `TrigToExp` and
  `Together`, the numerator must be analytic on `ℂ∖{0}` (built from `u`,
  `1/u^k`, polynomials and `Exp`/`Sin`/`Cos`/`Sinh`/`Cosh`/`c^L` of such) and
  the denominator a polynomial in `u` times nonvanishing `E^L` factors.  Then
  the nonzero roots of that polynomial are poles (ordinary residues) and `0`
  is a pole or, when an entire-function argument carries a `1/u^k`, a possible
  essential singularity, whose residue is taken only as an exact Laurent
  coefficient: the closed modified-Bessel form for `P(u) e^{c + a u + b/u}`
  (`P` a Laurent polynomial), or else the `w^1` coefficient of `G(1/w)` —
  which is the sum of the residues at **all** finite singularities — less the
  residues of the other poles.  Anything else (a transcendental denominator,
  `Tan`/`Sec` of a Laurent polynomial, a `Log` or non-integer power of `u`)
  declines.  So `∮_{|z|=1} Exp[1/z] Sin[1/z] = 2 π i`,
  `∮_{|z|=2} z^5 Cos[1/z²] = 0`, `∮_{|z|=1} Exp[2z]/(z⁴(z−½)) =
  2 π i (16 e − 128/3)` (order-4 pole at `0` plus a simple pole at `½`),
  `∮_{|z|=1} Exp[1/z]/(z−½) = 2 π i`, `∫_0^{2π} e^{Cos x} Cos[n x] =
  2 π I_n(1)`; but `Sin[x]⁴/(1 + E^Sin[x])` on `(−π, π)` declines (the zeros of
  `1 + E^{(u−1/u)/(2i)}` accumulate at `u = 0`, which is not an isolated
  singularity; the cascade closes it by King's reflection, `3π/8`).  The
  value is genuinely complex, so only the finite-scalar (not the real) gate
  applies.  A pole on `|u| = 1` makes the period integral divergent.
- **Removable axis singularity (Fourier)** — a **simple** real-axis pole of `R`
  at which the kernel vanishes (so `f = R·K` is analytic there, e.g. `Sin[x]/x`
  at `0`) contributes a **half residue** `π i · Res`, the indented-contour value,
  giving `∫ Sin[x]/x = π`.  A *genuine* axis pole (kernel nonzero there, e.g.
  `Cos[x]/x`) makes the ordinary integral diverge and returns unevaluated —
  plain `Integrate` does not compute a principal value.  With **symbolic
  parameters** the axis half-residue and an enclosed pole may carry opposite
  signs of `I`; the `Re`/`Im` extraction uses `ComplexExpand` (parameters are
  real) so both are conjugated correctly, e.g.
  `∫ Sin[a x]/(x (x²+b²)) = (π/b²)(1 − e^{−a b})` for `a, b > 0`.
- **Multi-frequency Fourier (difference of kernels) on `(-∞, ∞)`** — `f = R(x) ·
  Σ_i C_i K[ω_i x]` with the `K` all one type (`Cos` or `Sin`), the `ω_i` of one
  sign, and `R` rational.  The sum lifts to `Σ_i C_i e^{i ω_i x}` and the single
  half-plane contour closes it; `∫ R·(Σ C_i Cos) = Re[π i Σ Res]`,
  `Σ Sin → Im`.  The point is a **difference whose pieces diverge separately** but
  whose sum is integrable because the numerator cancels the axis singularity: a
  real-axis pole of `R` is admitted only when `Limit[f, x → z₀]` is finite there
  (the cancellation has reduced the order), contributing the indented half
  residue — so `∫₀^∞ (Cos[a x] − Cos[b x])/x² = π(b − a)/2` (the `x = 0` double
  pole of `1/x²` is halved to a simple one by `Cos[a x] − Cos[b x] = O(x²)`),
  while a single `Cos[a x]/x²` (no cancellation, genuine double pole) correctly
  **declines** as divergent.
- **Log-over-quadratic on `(-∞, ∞)`** — `f = C Log[A + x²]/(E x² + D)`, `A > 0`,
  `D/E > 0`: the Feynman-parameter value `C (2π/√(D/E)) Log[√A + √(D/E)]`
  (differentiate in the log parameter `A`, integrate the resulting rational).
  The log argument is monic in `x²` with no linear term.  So
  `∫₋∞^∞ Log[x²+a²]/(x²+b²) = (2π/b) Log(a+b)` and, via the even-fold,
  `∫₀^∞ Log[1+x²]/(1+x²) = π Log 2`.  The companion **`Log[Abs[affine]]` over a
  quadratic** `∫₋∞^∞ C Log[Abs[α x+β]]/(E x²+D) = (C/E)(π/p)(Log|α| +
  ½ Log(r²+p²))`, `p=√(D/E)`, `r=−β/α` (`Log|x−r| = Re Log(x−r)`), is a dedicated
  recognizer that runs *before* the piecewise splitter — which would otherwise
  cut at `x=r` into two half-infinite pieces that do not close — so
  `∫₋∞^∞ Log|x−a|/(x²+b²) = π Log(a²+b²)/(2b)`.

On the **half-line** `(0, ∞)` a closed-form **hyperbolic-kernel table** runs
*first* (before the even-fold), covering
`∫₀^∞ C x^k {1, Sin[p x], Cos[p x]} {Sech, Csch}[q x]^n dx` for `q > 0` (and `p`
real on the trig arms): the five Gradshteyn–Ryzhik members
`Cos[p x]/Cosh[q x] → (π/2q) Sech[pπ/2q]`,
`Sin[p x]/Sinh[q x] → (π/2q) Tanh[pπ/2q]`,
`x Sin[p x]/Cosh[q x]² → (π/2q²) Csch[pπ/2q](pπ/2q Coth[pπ/2q] − 1)`,
`x/Sinh[q x] → π²/4q²`, `x²/Sinh[q x]² → π²/6q³`.  Only these exact tuples match
(other shapes decline and fall through); running first is what prevents the
Sinh/Csch members from otherwise hanging in the antiderivative search or the
symbolic-parameter keyhole path.

A one-line **half-line** add-on then covers even integrands:
`∫₀^∞ f = ½ ∫₋∞^∞ f`.  Three further recognizers handle branch-cut and
symbolic-exponent contours:

- **Keyhole / Mellin on `(0, ∞)`** — a branch power times a rational function,
  `f = x^p R(x)` with `p` non-integer (so `s = p + 1 ∉ ℤ`): value
  `= −π · Σ_k Res[ z^{s-1} R(z), z_k ] · e^{−iπs} / sin(π s)` over the poles
  `z_k` of `R`, with `z^{s-1}` on the branch `arg ∈ (0, 2π)`.  The residue is of
  the **full** integrand `z^{s-1} R(z)` — for a simple pole this equals
  `z_k^{s-1} Res(R, z_k)`, but for an order-≥2 pole it does not (a pure double
  pole has `Res(R)=0`), so poles of any order are handled by shifting `w=z−z_k`
  and expanding the analytic factor `(1+w/z_k)^{s-1}`.  The `e^{−iπs}/sin(π s)`
  prefactor is the exact reduction of the keyhole jump `1/(1 − e^{2πi s})`,
  landing a numeric `s` on an algebraic multiple of `π` (e.g.
  `∫₀^∞ x^{1/3}/(x²+1) = π/√3`, `∫₀^∞ √x/(1+x)² = π/2`).  Requires
  `0 < Re(s) < deg Q − deg P`.  The exponent may also be a **symbolic
  parameter** `a` under an interval assumption — the convergence interval is read
  off `s = a + 1` (e.g. `Integrate[x^a/(x+1)^3, {x,0,∞}, Assumptions -> -1 < a < 2]
  = π a(1−a)/(2 sin π a)`).  The denominator coefficients may be symbolic too,
  including under a *coupled* assumption that leaves them unbounded: the directly
  bounded exponent still fills the convergence gate while the (complex-conjugate)
  poles are classified at a `FindInstance` point, so `Integrate[x^a/(x²+2b x+c),
  {x,0,∞}, Assumptions -> -1 < a < 1 && c > b² && b > 0]` closes.  (A symbolic
  exponent is kept even when that representative point lands on an integer `s` —
  the generic `Csc[π s]` form is the right generic-parameter answer.)  Under
  `PrincipalValue -> True` a **simple pole on the positive axis** is admitted as a
  Cauchy PV half-residue — the indented contour averages the pole's two
  keyhole-branch values `z₀^p` (arg 0) and `z₀^p e^{2πi p}` (arg 2π) — so
  `∫₀^∞ √x/(x²−a²) dx = π/(2√a)` and `∫₀^∞ x^{1/3}/(x²−1) dx = π/(2√3)`; a
  higher-order axis pole (divergent PV) declines.
- **Keyhole with a logarithm on `(0, ∞)`** — `f = x^p (Log x)^m R(x)`, `R`
  rational, `m ≥ 1`.  Two complementary branches, by whether `x^p` jumps across
  the cut:
  - **`p` a non-negative integer** (folded in as `R' = x^p R`, so `a = 0`).  The
    keyhole contour of `(Log z)^{k+1} R(z)` (branch `arg ∈ [0,2π)`) gives, for
    each `k = 0..m`, a lower-triangular relation among `I_j = ∫₀^∞ (Log x)^j R dx`
    and the pole-residue sums `S_{k+1} = Σ_l Res[(Log z)^{k+1} R, z_l]`; solving
    it upward from `I_0` yields the requested `I_m` **entirely from residues**,
    no auxiliary quadrature.  E.g. `∫₀^∞ Log[x]/(1+x⁶) = −√3 π²/18`,
    `∫₀^∞ (Log x)²/(x²+x+1) = 16 π³/(81√3)`, `∫₀^∞ Log[x]/(1+x⁴) = −√2 π²/16`.
  - **`p` non-integer** (so `z^p` itself jumps, `1 − e^{2πi p} ≠ 0`).  The
    keyhole of `z^p (Log z)^m R(z)` gives the lower-triangular system
    `(1 − e^{2πi p}) I_k = 2πi T_k + e^{2πi p} Σ_{j<k} C(k,j) (2πi)^{k−j} I_j`,
    with `T_k = Σ_l Res[z^p (Log z)^k R, z_l]` on the branch; the `k=0` row is
    the plain keyhole/Mellin value.  E.g.
    `∫₀^∞ √x Log[x]/(x²+1)² = π(π−4)/(8√2)`.
  A simple pole uses the direct `z_l^p (Log z_l)^{k} Res(R, z_l)`; an order-≥2
  pole the shifted form.  Because the pole-residue sums carry the keyhole
  logarithm `Log z_l = Log|z_l| + i·arg z_l` evaluated at the (algebraic) poles,
  the closed form collapses only because `Arg` reduces exactly on roots of unity
  (`Arg[(-1)^{1/6}] = π/6`); a numeric `p`/`m` lands on an algebraic multiple of
  `π^{m+1}`.  A **simple pole on the branch cut `(0, ∞)`** (integer-`p` branch)
  enters as a Cauchy principal value: the contour indents around it above and
  below, so it contributes the *average* of its two keyhole-branch residues,
  `½ Res(R, z₀)[(Log z₀)^k + (Log z₀ + 2πi)^k]`.  A branch-point pole at `z₀ = 1`
  carrying the `Log` factor is **removable** (`Log 1 = 0` cancels it) and is
  admitted with no option — `∫₀^∞ Log[x]/(x³−1) = 4π²/27` (the integrand is in
  fact continuous at `x = 1`).  A genuine axis pole (`z₀ ≠ 1`) needs
  `PrincipalValue -> True` and then returns the principal value, e.g.
  `∫₀^∞ Log[x]/(x²−4) dx = π²/8`; a higher-order axis pole (divergent PV) declines.
  Under a symbolic parameter the keyhole close skips `ComplexExpand` (which
  balloons on the symbolic pole through the `(Log z)^m` powers and sends
  `Simplify` into exponential matcher backtracking) and takes the plain
  `Simplify` under the assumptions instead.
- **Pure rational principal value on `(0, ∞)`** — the same `m = 0` keyhole, under
  `PrincipalValue -> True`, closes a rational `R(x)` with a simple positive-axis
  pole: `Integrate[1/(x³−a³), {x,0,∞}, PrincipalValue -> True, Assumptions ->
  a>0] = −π/(3√3 a²)`, `∫₀^∞ x²/(x⁴−a⁴) = π/(4a)`.  It runs before the even-fold,
  so the even members route to the keyhole rather than the rational family's
  divergence preemption.  A scaled positive-axis pole (`z₀ = b ≠ 1`) is handled
  too: the `(1 + e^{2πip})` branch average can leave a spurious imaginary part that
  `Simplify` does not discharge for symbolic `b`, so a real-integrand on-axis PV is
  projected onto its (provably real) real part — `∫₀^∞ x^(a−1)/(x²−b²) PV =
  −(π/(2b^{2−a})) Cot[πa/2]`.
- **Whole-line oscillatory principal value** — `Integrate[R(x){Cos,Sin,Exp[I a x]},
  {x,−∞,∞}, PrincipalValue -> True]` with `R` rational and a **simple genuine**
  pole on the real axis.  Closing in the half-plane Jordan's lemma selects (`a > 0`
  upper, `a < 0` lower), the axis pole contributes the indented half-residue
  `±iπ·Res` oriented by the closure: `∫ Exp[I a x]/(x−b) dx = iπ e^{iab}`,
  `∫ Exp[I a x]/(x²−b²) = −π Sin[ab]/b`, `∫ x Exp[I a x]/(x²−b²) = iπ Cos[ab]`
  `R·Cos`/`R·Sin` take the real/imaginary part (`R` real on the axis), and the
  even members fold to the half-line — `∫₀^∞ Cos[a x]/(x²−b²) PV = −π Sin[ab]/(2b)`,
  `∫₀^∞ x Sin[a x]/(x²−b²) PV = π Cos[ab]/2`.  A removable pole mixed with a genuine
  PV pole declines (the Re/Im split is unreliable there), as does a double axis pole
  (divergent PV).
- **Log-weighted Mellin on `(0, ∞)`** — `Integrate[x^(c−1) Log[x]^k/(1 ∓ x^d), {x,
  0,∞}]`, `k ≥ 1`: the `k`-th derivative in the Mellin exponent of the base value
  (`(π/d)Cot[cπ/d]` for `1 − x^d`, taken as a principal value; `(π/d)Csc[cπ/d]` for
  the convergent `1 + x^d`), evaluated at `s = c` — `∫₀^∞ Log[x] x^(a−1)/(x+1) =
  −π² Csc[πa] Cot[πa]`, `∫₀^∞ Log[x]² x^(a−1)/(x+1) = π³ Csc[πa]³ (1 + Cos[πa]²)`,
  `∫₀^∞ Log[x] x^(a−1)/(x−1) PV = π² Csc[πa]²`.  The strip `0 < c < d` is proved
  against the assumptions.
- **Finite interval `(-1, 1)` with the Chebyshev weight** — `Integrate[R(x) /
  Sqrt[1 - x^2], {x, -1, 1}]`, `R` rational: `x = Cos[t]` maps it to
  `(1/2) ∫₀^{2π} R(Cos t) dt`, evaluated by the unit-circle family.  It runs in
  the residue stage, *before* Newton–Leibniz, so it also pre-empts the FTC
  branch's wrong-sign antiderivative — `∫₋₁¹ dx/((1+x²)√(1−x²)) = π/√2` (FTC
  alone returned `−π/√2`), `∫₋₁¹ dx/√(1−x²) = π`.
- **Mellin–Barnes / Bromwich vertical line** — `Integrate[F(s) x^{-s}, {s, c−i∞,
  c+i∞}]` with `F(s) = const · Γ(A + B s)` (`B > 0`): the inverse-Mellin contour,
  closed to the left, equals `2πi · Σ_k Res` over the Γ-pole ladder `s = −(A+k)/B`
  (`Res[Γ(A+Bs)] = (1/B)(−1)^k/k!`); the residue series closes to the transform's
  closed form — `∫ Γ(s) x^{−s} ds = 2πi e^{−x}` (Case 11, formerly a silent `0`),
  `∫ Γ(2s) x^{−s} ds = iπ e^{−√x}`.  The endpoint `c ± i∞` is recognised as a
  directed infinity (it no longer collapses to a real `∞`); the orientation sets
  the sign, and a non-Mellin–Barnes integrand or a non-closing series declines.
- **Sector on `(0, ∞)`** — `f = C x^m/(c + x^n)` with the exponents `m`, `n`
  possibly **symbolic parameters**: the wedge of angle `2π/n` gives
  `C (π/n) c^{s/n − 1} csc(π s/n)`, `s = m + 1`, under `c > 0`, `n > 0`,
  `0 < s < n` (proved over the assumed region).  This is the one family admitting
  a symbolic `n` (the keyhole cannot enumerate `n` poles), powering
  `Integrate[1/(1 + x^n), {x, 0, ∞}, Assumptions -> n > 1] = (π/n) csc(π/n)` and
  `Integrate[x^{2m}/(1 + x^{2n}), …] = (π/(2n)) csc(π(2m+1)/(2n))` (state the
  convergence as `n ≥ m + 1` — `Refine` does not take the integer step
  `n > m ∧ ℤ ⟹ n ≥ m + 1`).
- **Generalized Beta on `(0, ∞)`** — `C x^a (x + b)^{−c}` with a NON-integer `c`
  (a branch point at `−b` the rational Mellin engine cannot take): `x = b t`
  gives `C b^{a+1−c} B(a+1, c−a−1) = C b^{a+1−c} Γ(a+1) Γ(c−a−1)/Γ(c)`, under
  `b > 0`, `a + 1 > 0`, `c − a − 1 > 0`.  So
  `Integrate[x^a/(x+b)^c, {x, 0, ∞}, Assumptions -> b>0 && c>a+1 && a>-1] =
  b^{a+1−c} Γ(a+1) Γ(c−a−1)/Γ(c)`.
- **Mellin after a power substitution on `(0, ∞)`** — `C x^{μ−1} G(κ x^ν)` with
  `G ∈ {Exp, Sin, Cos}` and `ν` a positive integer.  `u = x^ν` turns it into
  `(C/ν)` times the Mellin transform of `G` at `s = μ/ν` — the
  sector/wedge contour: `Exp[−c u] → Γ(s) c^{−s}` (`Re s > 0`),
  `Sin[k u] → Γ(s) k^{−s} Sin[π s/2]`, `Cos[k u] → Γ(s) k^{−s} Cos[π s/2]`
  (`0 < Re s < 1`).  The Gamma / generalized-Fresnel family:
  `∫₀^∞ x^{s−1} e^{−a x²} = ½ a^{−s/2} Γ(s/2)` (state `s > 0`, not `Re[s] > 0`),
  `∫₀^∞ x^p Sin[x²] = ½ Γ((p+1)/2) Sin[π(p+1)/4]`, `∫₀^∞ Sin[x³] = Γ(4/3)/2`.
- **Rectangular / quasi-periodic on `(-∞, ∞)`** — reduced to the half-line core
  by the exact substitution `w = Exp[x]`
  (`∫_{-∞}^∞ f dx = ∫₀^∞ f(Log w)/w dw`).  Two shapes close: `f = Exp[c x] R(Exp[x])`
  (period `2πi`) becomes the branch-power Mellin integrand `w^{c-1} R(w)`, so
  `Integrate[Exp[a x]/(Exp[x]+1), {x, -∞, ∞}, Assumptions -> 0 < a < 1] = π csc(π a)`
  and `f = x^k/Sinh x` and its hyperbolic relatives — the `Sinh`/`Cosh`/… of
  `Log w` rationalise under `TrigToExp` (`Sinh[Log w] = (w − 1/w)/2`) while a
  polynomial `x^k` factor becomes `(Log w)^k`, handing the **keyhole-log** family
  the integrand `(Log w)^k R(w)` with its removable `w = 1` (i.e. `x = 0`) pole —
  `∫_{-∞}^∞ x/Sinh[x] dx = π²/2`.
- **Gaussian / shifted rectangle on `(-∞, ∞)`** — an *entire* integrand
  `E^(A x² + B x + C)` times a Fourier/exponential kernel, `Re A < 0`.  `e^{A z²}`
  is entire, so the line of integration shifts freely (a rectangle enclosing no
  poles) — the pole-free degenerate case of the rectangular contour.  `TrigToExp`
  turns any `Cos`/`Sin`/`Cosh`/`Sinh` kernel into a sum of `E^(linear)`, so the
  integrand becomes `Σ_i C_i E^(A x² + B_i x + D_i)` and each Gaussian closes by
  completing the square, `∫_{-∞}^∞ e^{A x² + B x + D} dx = √(−π/A)·e^{D − B²/(4A)}`:
  `∫_{-∞}^∞ e^{−x²} Cos[2 a x] dx = √π e^{−a²}`.  The leading coefficient's sign is
  verified over the whole assumption region — by `Refine[A < 0, assumptions]`, so
  a *symbolic* coefficient such as `A = −a` under `a > 0` is admitted (the plain
  interval test saw the compound `−a` as unbounded), while a positive one (a
  divergent integral) declines.  With a symbolic `A` and a trig kernel the result
  carries the parameters: `∫_{-∞}^∞ e^{−a x²} Cos[b x] dx = √(π/a) e^{−b²/(4a)}`
  (`a > 0`), and the even half-line form is half of it.  Not a residue
  computation (no poles), but the standard contour route for the family.
- **Periodic-strip (hyperbolic) rectangle on `(-∞, ∞)`** — `N(x)/Cosh[b x]^n`,
  integer `n ≥ 1`.  The quasi-period `Cosh[b(x + iπ/b)] = −Cosh[b x]` folds the
  infinite ladder of (order-`n`) poles into the single enclosed pole at
  `x = iπ/(2b)`: `∫_{-∞}^∞ e^{α x}/Cosh[b x] dx = (π/b) Sec[α π/(2b)]` for
  `|Re α| < Re b`.  `TrigToExp` turns a `Cosh`/`Sinh`/`Exp` numerator into a sum of
  such terms, so `∫ e^{a x}/Cosh[π x] = Sec[a/2]`,
  `∫ Cosh[a x]/Cosh[b x] = (π/b) Sec[πa/(2b)]`, and
  `∫ e^{i a x}/Cosh[b x] = (π/b) Sech[πa/(2b)]`.  For `n ≥ 2` the per-term value is
  the Gamma reflection of the Mellin-Barnes integral (equivalently the order-`n`
  residue of the fold), `2^{n−1}/(b (n−1)!)·R(w)·∏(w)`, `w = α/(2b)`, with
  `R = π/Cos[πw]`, `∏_{j=0}^{m−1}((j+½)²−w²)` for odd `n = 2m+1` and
  `R = πw/Sin[πw]`, `∏_{j=1}^{m−1}(j²−w²)` for even `n = 2m`; the convergence gate
  widens to `|Re α| < n Re b`.  So the double pole
  `∫_{-∞}^∞ Cos[a x]/Cosh[b x]² dx = π a Csch[πa/(2b)]/b²`, the triple pole
  `Cos[a x]/Cosh[b x]³ → π(a²+b²) Sech[πa/(2b)]/(2b³)`, and the `Sin`/`Sinh`
  numerators give a correct (unsimplified) `Csc`-sum.  Handles the symbolic
  non-integer `b` the `Exp[x]` rectangular reduction cannot rationalise.  A common
  positive scale on `x` in the hyperbolic arguments is normalised first
  (`Sinh[a x] → Sinh[x]`), so `∫₀^∞ x/Sinh[a x] = π²/(4a²)`.

**Assumptions and symbolic parameters.**  An `Integrate[f, {x, a, b},
Assumptions -> …]` option lets the residue families evaluate integrals whose
parameters are symbolic (`a > 0`, `0 < a < 1`, `n > 1`, …).  The recognizers
classify a parameter-dependent pole or kernel frequency by reading its sign at a
single generic point of the region the assumptions pin (a sign-consistent
instantiation), while the residue arithmetic stays fully symbolic — so the
closed form is still **correct by construction, with no numeric crosscheck**.
Convergence/applicability gates (`n > m + 1`, `0 < s < deg`-drop, `c > 0`) are
verified against the assumption-**guaranteed** interval bounds, not the sample
point, so an under-constrained problem (e.g. only `n > 0` for the sector family)
is refused rather than guessed; a parameter the assumptions leave two-sided
unbounded is likewise refused.  A sign gate that an interval cannot settle (a
compound coefficient like `−a`, or the open bound `a > 0` whose recorded lower
end is `0`) is proved instead by `Refine[… , assumptions]` — so the Gaussian's
`Re A < 0` admits `A = −a` under `a > 0`.  Radical pole locations are
`PowerExpand`-cleaned under all-positive parameters (`Sqrt[-4 a²] → 2 I a`) and
the closed form of a two-conjugate-pair rational is further collapsed with a
positivity-aware `PowerExpand`/`Refine` pass (`Sqrt[(a+b)²(a−b)²] → (a+b)(a−b)`),
so `∫₀^∞ 1/((x²+a²)(x²+b²)) = π/(2 a b (a+b))` rather than a nested-surd surface.
Real/imaginary parts of a Fourier contour value are taken with
`ComplexExpand[Re/Im[·]]` (parameters are real), which conjugates both `+I` and a
stored `−I` atom correctly.  *Not yet simplified* (a `Simplify`/`Refine` gap, not
a residue-method one): a keyhole-log answer with a symbolic positive parameter can
retain `Arg[I a]` (e.g. `∫₀^∞ Log[x]/(x²+a²)`, value `π Log[a]/(2a)`) or a
`(1 − E^(2 I π a))` factor.

**A deliberate decline.**  `∫₀^∞ ArcTan[a x]/(x (1 + b² x²)) dx = (π/2) Log[1 + a/b]`
returns unevaluated under `Method -> "Residue"`.  The integrand has a **branch
cut** (`ArcTan`), not isolated poles; its value is reached by parametric
differentiation (Feynman — `∂_a I = ∫₀^∞ dx/((1 + a²x²)(1 + b²x²)) = π/(2(a+b))`,
then integrate in `a`), which is not the residue theorem.  No Feynman engine is
wired onto the residue path, so this is an honest decline rather than a
misclassification.

The residue sums are closed with `RootReduce` (algebraic families) or the
`Conjugate` identities for `Re[J]`/`Im[J]` (the Fourier family); a value that
still contains an unreduced `Root`, or a surviving imaginary part, is treated as
a mis-fire and returned unevaluated.  Negative controls such as
`Integrate[1/(1 + x^3), {x, -Infinity, Infinity}]` and
`Integrate[1/(x^2 - 1), {x, -Infinity, Infinity}, Method -> "Residue"]`
(genuine real-axis poles),
`Integrate[Cos[x]/x, {x, -Infinity, Infinity}, Method -> "Residue"]`
(genuine axis pole, kernel nonzero),
`Integrate[1/Sqrt[1 + x^4], {x, -Infinity, Infinity}]` (branch point, not
rational), and `Integrate[1/(2 + Cos[x]), {x, 0, Pi}]` (not a full period) all
stay unevaluated.  The keyhole/Mellin, keyhole-with-log (integer *and*
non-integer power, including a **principal-value** pole on the positive axis),
Chebyshev-weight, Mellin–Barnes, sector, rectangular/hyperbolic and
Gaussian/shifted-rectangle families described above extend the reach to
branch-cut, log-weighted, principal-value, Gaussian and symbolic-exponent
contours.  A few integrands remain **deliberate, documented declines** (returned
unevaluated, never a forced or wrong value): `∫₀^∞ Log[x]/Cosh[x] dx` — its value
is the Mellin transform of `sech` differentiated at `s = 1`, a Dirichlet-beta
derivative (a `Γ(1/4)`-level constant), not a residue sum, and the `w = Exp[x]`
reduction fails because `Log x` becomes `Log[Log w]`; and the Hankel-type
`∫₁^{-∞} eˣ x^{-s} dx`, whose contour is ambiguous / divergent in the ordinary
sense.

**Output simplification.**  Every family's value is finally passed, once, through
a sound assumption-aware cleanup: `Refine` collapses `Sqrt[a²]→a`, `Abs[a]→a`,
`Arg[pos]→0`, `Arg[neg]→π` **only** where the assumptions prove the sign (never the
unsound `PowerExpand`), a plain `Simplify` combines the terms, and — on a small,
radical- and trig-free elementary rational-log form carrying a cancelling imaginary
unit — a bounded `FullSimplify` finisher lands the real closed form.  The result
replaces the raw form only when strictly smaller, so a legitimately-messy value
(an `Arg[I a]` that `Refine` cannot reduce; a mixed-sign radical whose sign is not
assumed; an already-clean `Sec` form) is never enlarged or corrupted.  This is what
turns the principal-value `∫₀^∞ Log[x]/(x²−a²) dx` (`a > 0`) from a large
`Arg`/`Abs`/`(a⁴)^{1/4}` expression into the clean `π²/(4a)`.

The `Integrate`` package also exposes the lower-level helpers
`Integrate`HermiteReduce`, `Integrate`IntegratePolynomial`,
`Integrate`BronsteinRational` (the explicit form),
`Integrate`IntRationalLogPart` (Phase 2's LRT computation),
`Integrate`RischTranscendental` (recursive transcendental Risch), `Integrate`LinearRadicals`
(linear-radical substitution), `Integrate`QuadraticRadicals`
(quadratic-radical Euler substitution), `Integrate`LinearRatioRadicals`
(linear-fractional / Möbius radical substitution), `Integrate`Weierstrass`
(continuous `Tan[x/2]` / `Tanh[x/2]` substitution), `Integrate`CRCTable`
(table lookup), `Integrate`Undefined` (unknown-function integration,
Roach §1.7), and the unit-test helpers `Integrate`Helpers`Content`,
`...`Primitive`, `...`Monic`, `...`LeadingCoefficient`,
`...`SquareFree`, `...`ExtractConstants`, `...`ApartList`.  All are
`Protected`.

### Parameters of undetermined sign (v0.6539)

In symbolic-parameter mode every half-plane and closure decision is read off one
point of the assumed region. A real parameter whose sign the assumptions leave
open (`Element[xi, Reals]`, `a != 0 && Element[a, Reals]`, an interval
straddling 0) can flip a closure, so the region is cut into the sign orthants of
those parameters (up to three). In each nonempty orthant two generic points are
classified afresh and the value re-derived; the original closed form is kept
when it agrees everywhere, otherwise the answer is the `Piecewise` of the
per-orthant forms, with conditions minimised over the sign cube. A boundary
`p = 0` is integrated as its own integral; one that does not close is cut out by
`ConditionalExpression[..., p != 0]`. An orthant whose emptiness cannot be
decided (FindInstance, then its real relaxation), or in which no family closes,
withdraws the value.

### Critical values of a parameter (unreleased: residue and PMT fixes)

The pole labels the families classify at the representative point stay valid
only while no two poles meet. The roots of the square-free pole polynomial
`Q(x; p)` move continuously and stay distinct on every parameter interval free of
the real zeros of `disc_x(Q) lc_x(Q)` (and of `Q(0; p)` on the half-line, where
a pole can cross the cut's endpoint). Those zeros cut each parameter's assumed
interval into pieces; the value is re-derived at two points of every piece. If
every piece agrees, the closed form stands. With one parameter, a disagreement
gives the `Piecewise` of the per-piece forms, and each critical value is
integrated as its own integral. A piece on which the integral diverges is cut out
by `ConditionalExpression`, as is a critical value whose integral does not close.
With several parameters, a disagreement on the slice through the representative
point withdraws the value. Only rational pole polynomials of degree up to 12 are
cut this way.

### Certified pole classification (defint review, 2026-12-30)

A pole's side of the contour (upper half-plane, inside the unit circle) and the
sign of a kernel frequency used to be read at **one** sample point of the
assumed region.  That is not a proof: the region `Element[q, Reals] && q^2 != 1`
is disconnected, and the pole `z = q` of `1/(1 - 2 q Cos[x] + q^2)` crosses
`|z| = 1` at `q = ±1`, so the value read near `q = 0` came back for `|q| > 1`
too (`2 Pi/(q^2 - 1)`, negative for `|q| < 1`); and the radical label
`Sqrt[-a^2]` of a root of `x^2 + a^2` is `I a` or `-I a` depending on the sign
of `Im a`, so a real sample said nothing about `Re[a] > 0`.

Now every parametric decision a family makes (half-plane, unit circle, on the
contour, frequency sign) is logged as the predicate it asserts, and the value
stands only when the whole log is certified over the region:

- **by the predicate itself**: `Refine` proves it, or `Reduce` finds no point of
  the region where it fails
- **by continuity**, for the crossing decisions of a real pole polynomial with
  real parameters on a connected region (a box, a polyhedron, or an epigraph
  `a > g(b, c)` of a continuous `g`): a pole reaches the real axis only by
  meeting its conjugate, and a pole of a trigonometric integrand reaches
  `|z| = 1` only by meeting its reflection `1/conj(z)`, so when the discriminant
  (times the leading coefficient, on the line) has no zero in the region, no
  decision can change
- **for complex parameters**, written as real and imaginary parts: no pole lies
  on the contour anywhere in the connected region, and each pole label is
  continuous there (a radicand with positive real part; a denominator that
  vanishes only on a set of codimension 2).

A real parameter is one the assumptions make real: `Element[p, Reals]`, or an
order relation in which it occurs outside `Re`/`Im`/`Abs`/`Arg`.  In
symbolic-parameter mode the poles are taken from the factorisation over `Q(I)`
when Solve's labels are radicals, so `x^2 + a^2` has the analytic poles `±I a`.
A log that cannot be certified withdraws the value; the answer is then built
piece by piece, each piece certified on its own, along the critical values of a
single real parameter (critical points that carry the neighbouring closed form
are merged into it, and pieces where the integral diverges are cut out with
`ConditionalExpression`), or else over the sign orthants of the real parameters.
Under a complex instantiation only a certified family may answer.

### Symbolic radical poles and generic instantiation points (v0.6541)

- `Residue[P[z]/Q[z], {z, z0}]` with `P`, `Q` entire in `z` (polynomials and
  `Exp`/`Sin`/`Cos`/`Sinh`/`Cosh` of polynomials, so `R(z) E^(I a z)`) uses
  `P(z0)/Q'(z0)` at a simple zero of `Q`. The series engine could not see a
  pole at a nested-radical `z0` whose denominator does not simplify to 0 there,
  and returned 0, so every Fourier integral over a quartic such as
  `c^2 + (b^2 + x^2)^2` was 0.
- A pole location is `PowerExpand`-cleaned only when the cleaned form is the
  same point at the instantiation and at two scaled copies of it.
- In the coupled (FindInstance) mode, the representative point is moved off
  FindInstance's simple values to a generic nearby point that still satisfies
  the assumptions: at `a = b = 1` the poles of
  `Log[x]/((1 + x^2)(a^2 + b^2 x^2))` coincide. A parameter the assumptions never
  mention leaves the region unconstrained, so the mode declines.

### Integrate`Trager

`Integrate[f, x, Method -> "Trager"]` (and the method symbol `Integrate\`Trager[f, x]`)
integrates `f`, an algebraic function of `x` over Qbar. The full statement of the
scope, and what lies outside it, is under "Scope: Trager's algorithm over Qbar(x)"
below; in short:
- one radical `r(x)^(1/n)`, `r` in Q(x), is the core case (the radical engine,
  Trager's simple radical extensions)
- several radicals (a Kummer split by radical class, else one compositum curve),
  nested radicals (Unnest, then a general plane curve) and arbitrary plane curves
  `F(x, y) = 0` (`Trager\`TragerIntegrateCurve`) go to the general engine
- the constants may be I, radicals of rationals, nested and complex radicals, Root
  and AlgebraicNumber objects (see the constants section below for what is still
  open there)
- symbolic parameters (`Sqrt[x^3 + a]`) are decided over Q(a, ...), with the
  "implementation incomplete" sites listed under "Outside the claim"
- the real root `Surd[u, n]` is accepted (unreleased: fix C12, see below).

Several powers of one
radicand are merged: `Sqrt[x]` and `x^(1/3)` are powers of `x^(1/6)`. An
integrand with no radical (a rational function, over Q or over a number field
`Q(Sqrt[2], ...)`) is integrated as a rational function and verified (v0.6094)
it used to decline. When `f = x^(k-1) g(x^k)` syntactically (k = 2..6), `g` is
integrated in `u` and `G(x^k)/k` returned (v0.6095) -- an exact identity, valid for
all complex x, that lowers the radical's degree or merges what looked like several
radicals into one (ParallelMixedTower applies the same pre-pass). The same holds after a
shift (unreleased: fix C03): when a radicand `R` of degree `n` becomes a polynomial in
`x^k` under `x -> x - c`, `c = R_(n-1)/(n R_n)`, the integrand is reduced in
`u = (x + c)^k` and the radicands of the answer are expanded back
(`((x + 1)^2 + 1)^(1/13)/(x + 1)` is `(u + 1)^(1/13)/(2 u)`, a rational curve, where
`Y^13 = (x + 1)^2 + 1` has genus 6). Every answer must satisfy
`PossibleZeroQ[D[F, x] - f, Assumptions -> Element[x, Complexes]]` (v0.6093).

**The algebraic part: the lazy Hermite reduction (v0.7309).** On the general-curve
engine the algebraic part normally comes from Hermite reduction on the integral basis
(van Hoeij's over Q and number fields, Round 2 over Q(params)). With
`Method -> {"Trager", "AlgebraicPart" -> "BronsteinLazy"}` (or
`Trager\`TragerIntegrateCurve[f, {F, y}, x, "Trager", "AlgebraicPart" -> "BronsteinLazy"]`)
it comes from Bronstein's lazy Hermite reduction (INRIA RR-3562, 1998
`src/internal/trager/LazyHermite.m`), which works on a *suitable* basis instead:
- the basis consists of integral elements whose derivation denominator is squarefree
- it starts from the power basis and is made suitable by adjoining F_i* w_i' (RR-3562 §3)
- it is extended by one integral element only where a Hermite step's linear system is
  singular. The element comes from a kernel vector modulo a factor G of the pole (RR-3562
  Lemma 6), by linear algebra over F[z]/(G), never in a residue field.

When the remainder is zero the integral is algebraic and the integral basis is never
built. A nonzero remainder proves nothing (Chen, Du and Kauers 2021, Example 3), so the
integral-basis route then runs as usual, at the cost of the lazy attempt. Over Q and
number fields the integral basis is cheap and stays the default. Over number fields the
setting has no effect: the route needs Q or Q(params) and keeps the integral basis
there. End to end on benchmark 276 (both settings verified on all 44 curves), the
lazy route pays on curves with symbolic parameters and singular points of high
degree:
- a tacnode at the roots of `x^k - a` takes 2.9 / 7.2 / 17.4 / 42.9 s with the
  integral basis for k = 8 / 12 / 16 / 20, against 0.8 / 1.3 / 1.9 / 2.8 s
- a high degree in y gains nothing. On `y^9` over `x^4 - a` the time is 31.3 s against
  30.0 s, because 23 s of it is spent writing the integrand in the function field (the
  division by F_y), which both routes pay
- over Q such curves run up to 2x slower lazily, which is why the setting is opt-in.

**The real root `Surd[u, n]` (unreleased: fix C12).** `Surd[u, n]` of x is taken as the
principal radical `u^(1/n)`. That is the same element of the function field, and the
algorithm chooses no branch, so an answer written in y holds for the real branch too. The
answer is mapped back to `Surd` (`(k u)^r -> k^r Surd[u, n]^(r n)`, k a positive rational),
and is returned only when three checks pass:
- the mapping is complete
- it checks exactly (`PossibleZeroQ`)
- it checks numerically on the real line with Surd's values, where u < 0 as well as u > 0.

For example, `Integrate[1/(x Surd[x^3 + 1, 3]), x, Method -> "Trager"]` gives an `ArcTan`
and a `Log` in `Surd[1 + x^3, 3]`. A certificate holds for the same function field, so
`1/((x - 2) Surd[x^3 + 1, 3])` is `Integrate::nonelem`. The Automatic cascade does not route
Surd to Trager (its gate admits Power radicals only), so there such an integrand stays
unevaluated unless an earlier stage answers it.

**Definite integrals (unreleased: fix C17).** `Integrate[f, {x, a, b}, Method -> "Trager"]`
(or `"TragerKauers"`) is Newton-Leibniz on Trager's antiderivative F. F is exact on the
curve, but its ArcTan and Log terms can jump on the real line, at a pole of an ArcTan's
argument or where a logarithm's argument crosses the negative axis. When the driver's
NIntegrate cross-check refuses `F(b) - F(a)`, those jumps are taken out:
- they are located numerically, by a grid and bisection on each piece between the poles of
  f and the cuts of F
- each is valued exactly as `c Pi k`, for a term `c h(x)` and a Gaussian integer k
- a RootSum term is written out over its Root objects first
- the corrected value must pass the same cross-check.

The poles of an integrand with `Surd` are located on the principal reading, which has the
same zero set, so a branch point of a Surd is a breakpoint. There each one-sided limit of F
is taken on the radical that equals Surd on that side: `u^(1/n)` or `-(-u)^(1/n)`.

`Integrate[x^(1/3)/(1 + x^2), {x, -1, 1}, Method -> "Trager"]` is a complex closed form,
`0.84048913775570440588 + 0.48525662993421239033 I`, equal to NIntegrate to 30 digits. The
value is complex because x^(1/3) is the principal root, complex for x < 0. With `Surd[x, 3]`
the value is real.

**Across branch points of the integrand (unreleased: R4-B04).** The jump correction above
now runs for every method, not only a pinned Trager. A branch point of f is a real zero or
pole of a radicand of f, nested radicands included. There the principal branches of f's
radicals change: `Sqrt[x] Sqrt[x - 1]` is real on (-3, 0), imaginary on (0, 1) and real on
(1, 3). The integral is the sum over the pieces between branch points of `F(p_{i+1}-) - F(p_i+)`,
complex parts included. When the cross-check refuses `F(b) - F(a)`, the driver:
- ends the jump scan's pieces at the branch points as well
- takes `F(p+) - F(p-)` out at each branch point that is not already a breakpoint, from
  exact one-sided values computed node by node (`nl_side_value`), not by the Limit engine.
  Arithmetic is continuous. A fractional power `u^r` takes `U^r` when u tends to `U` off the
  negative axis or from `Im u >= 0`, and `(-U)^r (-1)^(-r)` from `Im u < 0`; the side is read
  off u at `p +- 10^-120` to 250 digits. `Log`, `ArcTan`, `ArcCot`, `ArcTanh`, `ArcCoth` and
  `ArcTan[u, v]` take the one of finitely many exact candidates (`h(U)` plus or minus the
  quantum of the jump across their cut, or their values at infinity) that the node matches
  to 1e-12 at that point. Any other head, or no matching candidate, is a refusal.

  At an interior cut breakpoint that is also a branch point, the telescoping takes these
  one-sided values before it calls the Limit engine.
- splits the NIntegrate cross-check at the poles, the cuts and the branch points. Unsplit,
  `Sqrt[1 + 1/x]/(x + 2)` on [-1, 1] is resolved only to about 1%, and the 1e-3 check refused
  a correct value.

An integral whose one-sided values cannot be decided this way stays unevaluated. Examples,
equal to NIntegrate split at the branch points to 30 digits or better:
- `Integrate[Sqrt[x] Sqrt[x - 1]/(x^2 + 1), {x, -3, 3}]` = `-1.10646478048673713 + 0.31002528589649336 I`.
  F jumps at the branch points 0 and 1, and at `Sqrt[2] - 1`, inside (0, 1)
- `Integrate[Sqrt[1 + 1/x]/(x + 2), {x, -1, 1}]` = `I Pi - I Pi/Sqrt[2] - Sqrt[2] ArcTanh[1/2] + 2 ArcTanh[1/Sqrt[2]]`
  = `0.98591097482699 + 0.92015118451061 I`
- `Integrate[Sqrt[x - Sqrt[x^2 - 1]]/x, {x, -3, -1/2}, Method -> "Trager"]` = `-0.24645048028046 - 1.30452699699831 I`
  (0.7 s; the one-sided Limit at -1 used to run past 60 s)
- `Integrate[(x - Sqrt[x^2 - 1])^(1/3)/x, {x, -4, -1/2}, Method -> "Trager"]` = `-1.55270940716682 - 1.36115910452134 I`.
  The jump of `3 (x - Sqrt[x^2 - 1])^(1/3)` at -1 is algebraic, not `c Pi k`.

**The log part over the field of one residue (unreleased: Trager minimal field).** When
the residues of the Hermite remainder generate a field larger than the field of one
residue, the logarithmic part is built one Galois orbit at a time over `K(gamma)`,
`deg gamma = deg q` for each irreducible factor q of the residue polynomial over the
constant field K. The answer is a sum of `RootSum[q, # Log[u(#)] &]/k`, and quadratic
factors become Log, ArcTan or ArcTanh over the quadratic field.
- *Orbit divisors.* The plain divisor is `Delta(gamma) - kappa P`. For residues closed
  under the e-th roots of unity, e composite (`y^4 = G`: `gamma, I gamma, -gamma,
  -I gamma`), the symmetrised divisor `Sum_{d | rad e} (rad e/d) mu(d) Delta(Z^d -
  gamma^d)` is used. In positive genus, factors whose roots are rational multiples of
  each other are taken together as one orbit class. In genus 0 each factor is taken
  alone (unreleased: fix C03): every orbit divisor is principal there, and the grouped
  divisor `Delta(gamma) - Delta(-gamma)` has a dense generator.
- *Scope.* This applies over the constant field Q. With I, radical or Root constants the
  former order stays.
- *Fallback.* Trager's Q-basis over the splitting field of the residue polynomial runs
  only when an orbit divisor is not shown torsion. That happens when the residues
  satisfy Q-linear relations beyond the residue theorem, the root-of-unity symmetry and
  rational scalings. An orbit failure is never a certificate. Every answer is verified
  exactly, as before.
- *Example.* `x^6/((2 + x^4)(2 x^4 - 3)^(3/4))` was a degree-32 `Root` with 70-digit
  coefficients after 15 s; the minimal-field log part made it two quartic `RootSum`s
  after 0.5 s, and at v0.7090 the presentation pass turns those into a real `ArcTan`
  form (leaf 395, about 2.4 s).
- *Option.* `Trager`Private`tragerOption["MinimalFieldLogPart"] -> False` restores the
  former order. The derivation is in `docs/notes/TRAGER_PLAN.md`, "The minimal-field log
  part".

**A single radical of large index (unreleased: fix C03).** `(x + 1)^(1/n)/x` timed out
(60 s) for n = 10, 12, 14, 16-24, 26, 28-30, and `1/(x (x^12 + 1)^(1/12))`,
`(x^2 + 1)^(1/50)/x` and `((x + 1)^2 + 1)^(1/k)/(x + 1)` (k = 10, 13, 20) did too, all in
genus 0 or reducible to it. The cliff followed the divisors of n, not n: for even n the
factors `q(Z)` and `q(-Z)` of `Z^n - 1` were grouped into one orbit, whose generator
`(Y - gamma)/(Y + gamma)` is dense in the integral basis, and the exact residual inverted
it by a symbolic determinant of its n x n multiplication matrix. Four changes, each where
it lives: no scaled grouping in genus 0; inverses by `rationalElementInverse`, with a
closed form for `a + b Y^j` on a radical curve and a fraction-free adjugate in the FLINT
kernel over `K[x]` otherwise; the orbit's reference `P^(-kappa)` in closed form
(`P^m = (x - a) O`) instead of an ideal inverse; the shifted `u = (x + c)^k` reduction
above. Every n = 2..30 now answers in under 10 s of CPU time (n = 30: 9.7 s), the reduced
families in 1-12 s. Each answer is still verified exactly by the residual in `K(x)(Y)`
and by `PossibleZeroQ[D[F, x] - f]`. Tests: `test_trager_high_index` (push tier) and
`test_trager_high_index_stress` (the full sweep, nightly).

**Fast ideal and divisor arithmetic (v0.7065).**
- *Reduced classes.* The class mod p of a divisor `Sum b_k Delta_k` with a large
  coefficient (the trace-certificate divisors carry coefficients like 758 and
  `8 10^10`) is assembled from the reduced classes of the single residue divisors by
  doubling and adding, at `O(log |b_k|)` class operations. The ideal of the whole
  divisor is not formed first. The reduced representative is unique, so the class and
  every order read from it are the same.
- *Scalars mod p.* They are reduced during the ring operations (`FLINT\`FiniteFieldReduce`).
- *Parameters.* An integrand polynomial in its symbolic parameters, which occur in the
  numerator only (`(a x^2 + b)/(...)`), is integrated one coordinate at a time over Q.
  The verified sum is returned when every coordinate is elementary; otherwise the
  route over `Q(params)` runs.
- *Example.* `(4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4))`, whose residue divisors are
  3-torsion over a residue field of degree 8, took more than 300 s. It then took 3.5 s:
  a RootSum of degree 8, leaf 338 (at v0.7090 the presentation pass returns a real
  form, leaf 1726, in about 9 s on a loaded machine). The same family with symbolic `a`, `b` took more than
  150 s and now takes 5.2 s.
- *Options.* `tragerOption["ReducedSpecClass"]`, `["DirectScalars"]` and
  `["ParamLinearSplit"]` set to `False` restore the former routes. See
  `docs/notes/TRAGER_PLAN.md`, "Fast ideal and divisor arithmetic: literature and
  design".

**Parameters (v0.7070).** Over Q(params) the radical engine now covers
four more classes, and its declines name their limitation. The audit behind these changes is
`docs/notes/TRAGER_PARAMETERS.md` (`tools/trager_param_audit.py`, 265 parametric variants
checked against their rational baselines).
- *Nested radicals with a parameter in a conic's leading coefficient.* `Sqrt[b - a x^2 +
  c x Sqrt[a x^2 - b]]` used to decline. Unnest's Euler step needs `Sqrt[a]`, and
  `Unnest\`paramSquareUnnest` now writes `a = kappa^2` (more generally `p = kappa^2/r`
  when the leading coefficient is `r p S^2`). The image is integrated over Q(kappa, b, c),
  and the answer is mapped back with `kappa = Sqrt[a]` and verified. A certificate over
  the larger constant field is one over Q(params).
  - `Sqrt[b - a x^2 + c x s]` (s = `Sqrt[a x^2 - b]`) answers in 4 s.
  - `1/(b - a x^2 + c x s)^(3/2)` gives an algebraic answer in 0.7 s.
  - `s/(b - a x^2 + c x s)^(3/2)` is not elementary. It becomes elementary exactly at
    `c^2 = a`.
  - Option: `Unnest\`$ParameterSquares`.
- *Radicals of parameters.* `1/((x - Sqrt[a]) Sqrt[x^3 + 1])` and
  `1/Sqrt[x^3 + Sqrt[a]]` were `Trager:algebraic-constant`. `tragerParamRadicals` writes
  `p = kappa^n`, so the constant field Q(params)(p^(1/n)) is again a rational function
  field Q(kappa, ...). Verdicts carry over, and answers are checked at
  `kappa = p^(1/n)`. A radical of a multiple of a parameter (`Sqrt[2 a]`) is still out of
  scope. Option: `tragerOption["ParamRadicals"]`.
- *Good specialisations* compare the curve's squarefree decomposition: each
  multiplicity with its total degree. They used to compare a factorisation, and
  irreducible factors over Q(params) never matched their product at a rational point
  (internal `NoGoodParameterSpecialization`). Option:
  `tragerOption["SpecializationProfile"]`.
- *The orbit log part's residual* is read at two good specialisations first.
  - On a zero, the log part is taken, and the final exact check proves the answer.
  - If that check fails, the integration runs again on the exact residual.
  - Certificates always come from the exact residual.
  - Example: `1/((x^4 + b)^2 (x^4 + a)^(1/4))` used to fail its check after 34 s. It now
    answers in 6 s.
  - Option: `tragerOption["SpecializedResidual"]`.
- *Root numericalisation.* For a polynomial with machine-real complex coefficients at
  an MPFR precision, the polynomial body is taken at its exact dyadic value. This was
  the PossibleZeroQ false negative behind `AntiderivativeCheckFailed` on correct
  parametric RootSum answers.
- *In the Automatic cascade*, a Trager answer that keeps a RootSum on a pseudo-elliptic
  integrand is offered to GeneralisedGoursat. The answer with fewer RootSums, then fewer
  leaves, is kept, so `Integrate[1/((x^4 + b)^2 (x^4 + a)^(1/4)), x]` stays an
  ArcTan + ArcTanh.
- *Remaining gaps.*
  - Composita and nested radicals that Unnest cannot flatten over Q(params): the
    general-curve engine does not take parameters, and the decline says so.
  - Some degree-6 radicals over Q(a) time out (`(x^2 + b)/x (x^4 + a)^(1/6)`).
  - Generic answers and certificates hold off a proper subvariety of parameter values.
    There is no `ConditionalExpression` for the special values yet.

**Parameters, round 2 (v0.7073).** Every one of the audit's 265
parametric variants now gets a verdict, against 257 at v0.7070. All 156 answers verify,
and no verdict that was decided before changes (`docs/notes/TRAGER_PARAMETERS.md`,
sections 9 to 15).
- *Residue fields with parameters.* A residue field Q(params)[t]/(mu) whose minimal
  polynomial involves the parameters, such as Q(a)[t]/(t^6 - a), now runs in the FLINT
  `ffield` kernels (`ff_fnx_ctx_init_param`). The kernels used to accept only a `mu`
  over Q, so every product and division went through the package. Inverses modulo `mu`
  use the adjugate of the multiplication matrix, which is division-free, instead of the
  extended Euclidean algorithm over Q(a).
  - `(x^2 + b)/x (x^4 + a)^(1/6)`: timeout to not elementary in 4 s.
  - `x^(5/2)/(a^2 + 2 a x + x^2 - x^3)`: over 40 s to 0.7 s.
  - Options: `tragerOption["NativeParamExtension"]`, `tragerOption["AdjugateInverse"]`.
- *Composita over Q(params).* A radical sum in the denominator is cleared in the Kummer
  ring (`KummerRationalize`), and the Kummer split then integrates one radical per piece.
  A piece that is alone in its Kummer class and not elementary certifies the integrand:
  the character projection commutes with D (Theorem K). Such pieces are screened first
  under a 3 s budget. The screen only reorders the work and never answers.
  - `1/(Sqrt[x + a] + Sqrt[x - b])`: answers in 0.1 s.
  - `1/(Sqrt[x] + (x + a)^(1/3))` and `(1 + x)^(1/3)/(Sqrt[x] + a)`: not elementary.
  - Options: `tragerOption["KummerRationalize"]`, `["KummerScreenBudget"]`.
- *kappa back map.* An answer over Q(kappa), with `a = kappa^2` or `p = kappa^n`, is mapped
  back through its RootSums with their bodies evaluated
  (`Unnest\`ReplaceThroughRootSums`). No `(Sqrt[a])^2` is left. The nested
  `Sqrt[b - a x^2 + c x Sqrt[a x^2 - b]]/(b + a x^2)^2` goes from leaf 5181 to 1027.
- *Special parameter values: the convention.*
  - By default an indefinite antiderivative over Q(params) is generic. It holds at
    every parameter value off a proper Zariski-closed set, so never fails at a generic
    point, and it carries no condition.
  - `Integrate[f, x, GenerateConditions -> True]` returns
    `ConditionalExpression[F, c_1 != 0 && ...]`. The c_i come from
    `Trager\`GenericConditions[f, F, x]`. They cover the poles of F's coefficients, the
    zeros of its radical of a parameter, and the parameter values where a radicand, a
    denominator, a logarithm's argument or a RootSum polynomial vanishes identically or
    changes its roots.
  - The conditions follow Definition 14.2.1 of *Symbolic Integration II* (v0.7397): the
    atoms of a logarithm include `1 + u^2` (ArcTan) and `1 - u^2` (ArcTanh), and the
    leading coefficients are those of the full norm in x of the numerator and the
    denominator, not of one coefficient. `1/((x^3 + a) (x^3 + 1)^(1/3))` gives
    `a != 0 && -1 + a != 0 && -8 + 9 a != 0 && 8 - 27 a + 27 a^2 != 0`; a = 1 and
    `a^2 + 1 = 0` were missed before. The last two conditions are conservative: they
    follow from the definition, and the answer may also hold there.
  - F is proven to be an antiderivative wherever no c_i vanishes (Theorem C). The
    conditions on the radicands are taken on a gcd-free base of their numerators and
    denominators (and the radical-free denominator of f), so a radicand that is not
    squarefree (`((x - a)^2 (x - b))^(1/3)`) and radicands that share a numerator
    (`Sqrt[x/(x - a)] + Sqrt[x/(x - b)]`) both record `a - b != 0`.
  - Radicals of parameters: a parameter's own radicals are read through `p = kappa^n`
    (`Sqrt[a]`, and radicals nested over it, become flat over Q(kappa)), and several
    remaining radicals are accepted when multiplicatively independent; an atom holding one
    is conditioned by its norm. `Integrate[1/((x^2 + x + a) Sqrt[x]), x, Method -> "Trager",
    GenerateConditions -> True]` is conditioned on `a != 0 && -1 + 4 a != 0`.
    A numeric radical (`Sqrt[3]`) is not one: it has no special locus, so
    `1/((x^3 + a) (x^3 + 1)^(1/3))` is conditioned on `a != 0 && -1 + a != 0`.
  - Outside the scope (a nested radical of x, dependent radicals of the parameters such as
    `Sqrt[c]` beside `Sqrt[1/c]`) the generic answer is returned with `Integrate::gencond`:
    the condition request is never dropped silently.
  - `Integrate[1/(a + x^3)^(1/3), x, GenerateConditions -> True]` is
    `ConditionalExpression[..., a != 0]`.
  - Certificates stay generic. A non-elementary family can be elementary at special
    values where a divisor becomes torsion (g1-04 at `a = 1`). That set is a countable
    union of subvarieties and is not computed.

**Parameters, round 3 (unreleased: Trager parameters 3).** See `docs/notes/TRAGER_PARAMETERS.md`, sections 16 to 20.
- *General plane curves over Q(params).* Nested radicals that Unnest cannot flatten
  (`1/Sqrt[a + Sqrt[x^3 + 1]]`) and composita whose Kummer split leaves two monomials in
  one class (`1/(Sqrt[x] Sqrt[x^3 + a]) + 1/Sqrt[x^4 + a x]`) now go through the
  general-curve engine instead of declining.
  - Its integral basis over Q(params) is computed by Round 2, the idealiser iteration.
    It is exact and needs no specialisation, so the engine's structural certificates hold.
  - The residue polynomial is read at specialisations and proved exactly.
  - In positive genus, the trace certificate is taken at a good specialisation (same
    genus, pole degree and residue degrees).
  - Examples: `D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x]` gives `Log[x + Sqrt[a + Sqrt[x^3 + 1]]]`.
    `1/((x - b) Sqrt[a + Sqrt[x^3 + 1]])` is not elementary.
  - Options: `tragerOption["ParamIntegralBasis"]`, `["ParamResidueNorm"]`,
    `["ResidueBySpecialization"]`, `["ParamGeneralTraceCertificate"]`.
- *RootSum bodies in lowest form.* The logands of a RootSum over Q(params) are made monic
  and reduced modulo the RootSum polynomial. `(a - 2 - (a + x)^(1/3) #^2)/(a - 2)` over
  `#^3 = a - 2` becomes `(a + x)^(1/3) - #`. Option: `tragerOption["RootSumReduceBodies"]`.
- *Even quartic RootSums over Q(params)* are written out with formal radicals, with no
  sign assumed, as binomials already were. For example, `1/((x^2 + x + a) Sqrt[x])` has a
  real answer. Switch: ``RootSumPresent`$ParamBiquadratic``.
- *Speed.* Over Q(params) the residue resultant is replaced by a minimal polynomial proved
  from a specialisation, and an inverse modulo a polynomial is one linear system
  (`tragerOption["ParamCoprimeInverse"]`). `D[Log[(x^2 + b) Sqrt[x^3 + a] + x^3 + 1], x]`
  took 7.7 s and now takes 1.0 s.
  - Against the round-1 audit, the conditions exclude all 80 special points where the
    generic answer was singular or wrong.
- *Remaining gaps.* The general-curve engine still takes no parameters. A compositum
  whose Kummer split leaves two monomials in one class, or a nested radical that Unnest
  cannot flatten, declines as before.

**Parameters, round 4 (unreleased: Trager parameters 4).** See `docs/notes/TRAGER_PARAMETERS.md`, sections 21 to 26.
- *Torsion on general curves.* A residue divisor that is not principal gets its order at a
  good specialisation of the parameters. Then N0 times it is tested for principality over
  Q(params) (Theorem T4: specialisation is injective on torsion). Before, it declined.
  Option: `tragerOption["ParamGeneralTorsion"]`.
- *Composita.* Over Q(params), Kummer monomials whose quotient is rational are one piece:
  `D[Sqrt[x + a] (x + b)^(1/3), x]` goes through one radical. The rational piece of a split
  may carry parameters. Option: `tragerOption["KummerReduceExponents"]`.
- *Constants with parameters.* `Sqrt[2]`, `3^(1/3)` and `I` beside parameters are taken as
  further parameters, and the answer is specialised and verified.
  `D[Log[x + b + Sqrt[x^4 + Sqrt[2] a]], x]` is answered. A generic certificate proves
  nothing at the constant's value, so it is returned as a decline.
  Option: `tragerOption["ConstantsAsParameters"]`.
- *Products of parameters.* An integrand that depends on a and b only through `a b` or
  `a/b` is integrated in one parameter (`tragerOption["ParamMonomial"]`).
  `Sqrt[1 - a b x^2 + x Sqrt[a b x^2 - 1]]` has a real answer in 1.8 s.
- *Residues.* A residue minimal polynomial of degree <= 2 with parametric coefficients is
  found by one linear system over Q(params) and proved (`tragerOption["ParamResidueMinimalPolynomial"]`).
- *Even quartics.* A biquadratic RootSum over Q(params) is also written over
  Sqrt[c0/c4], and the smaller real form is kept. `1/((x^2 + x + a) Sqrt[x])` has
  leaf 313, against 626 before (270 since the coefficient tidying cancels the common
  factor A + B). Switch: `Trager`WithTragerOptions[{"EvenQuarticDenest" -> False}, ...]`.
- *Speed.* The presentation no longer simplifies parametric log arguments
  (`((2 x + 1)/(x + a))^(1/6)`: 48 s -> 1.3 s). The trace certificate tries its first good
  points under a budget each (`tragerOption["TraceSpecializationPoints"]`,
  `["TraceSpecializationBudget"]`).
- *Kauers' engine.* With parameters, its Groebner bases are computed over Q(params).
  Before, the parameters were taken as extra variables. Its least principal power is read
  at a specialisation first (`tragerOption["KauersSpecializedScreen"]`).

**Parameters, round 5 (unreleased: params5).** See `docs/notes/TRAGER_PARAMETERS.md`, sections 27 to 32.
- *Constants beside parameters: certificates.* `Sqrt[2]`, `I`, radicals of rationals, Root
  objects and radicals of algebraic numbers beside parameters are taken as further
  parameters s (Root and nested constants are new). When the integral over Q(p, s) is not
  elementary, the certificate is read at a good point (p0, theta) over the number field
  Q(theta) by the number-field engine (Theorem GC, `src/internal/trager/ConstPoint.m`): a
  pole at infinity, a remainder without residues, or a Q-basis residue divisor of infinite
  order there proves the integral not elementary over Q(theta)(params).
  `1/((x - b) Sqrt[x^3 + Sqrt[2]])` is certified (it declined). On radical curves only; a
  constant lying on the special locus declines. Option:
  `tragerOption["ConstPointCertificate"]`.
- *The general engine over Q(params).* Round 2's eliminations run in FLINT
  (`FLINT`FieldRowReduce`, fraction-free; `tragerOption["NativeRowReduce"]`), and the
  residue resultant is taken factor by factor (`tragerOption["ResidueNormByFactors"]`).
  `1/((x - c) Sqrt[a + Sqrt[x^3 + b]])` is certified in 6 s (it timed out).
  `TragerIntegrateCurve` declares the parameters of its curve, so a curve over Q(params)
  gets its integral basis by Round 2 (it declined `integralBasis`).
- *Kauers on general curves over Q(params).* The heuristic runs there, within
  `tragerOption["KauersBudget"]`; Trager's construction takes the component when it
  declines or runs out (`tragerOption["ParamGeneralKauers"]`, `["ParamGeneralKauersFallback"]`).
- *Residues.* Lemma R'' (parametric residue minimal polynomials) runs in every degree up to
  `tragerOption["ParamResidueNativeMaxDegree"]` (12), its linear system solved in FLINT.
- *Compact Kummer answers.* A compositum integrand c L'/L, L a radical factor of its
  denominator, is answered by c Log[L] (verified) instead of the sum of its Kummer pieces:
  `D[Log[Sqrt[x - a] + Sqrt[x - b] + x], x]` has leaf 21 (it had 222).
  Option: `tragerOption["KummerOwnLogand"]`.

**Parameters, adversarial review R3 (unreleased: d06, d07).** See `docs/notes/TRAGER_ADVERSARIAL_R3.md`.
- *Hermite forms over Q(theta)(a).* With one parameter and entries that involve it, the
  native kernel (`FLINT`PolynomialHermiteForm` modulo D) specialises the parameter at
  integers, takes the certified multi-modular form over Q(theta) at each point, reconstructs
  every coefficient as a rational function of a (interpolation and the extended Euclidean
  algorithm, checked at two further points) and certifies the candidate exactly over
  Q(theta)(a): Hermite shape, every generator reduced to 0, and the total diagonal degree
  read at the specialisations (a degree that only rises under specialisation), so the form
  is the module's (`ff_hnf_param`, src/poly/ffield/ff_hnf.c; at most 32 points, then the
  direct elimination). The direct elimination ran the Euclidean remainder sequence over the
  rational function field: a 12 x 3 form modulo a degree-6 D took 6.3 s, now 0.08 s.
  `"Modular" -> False` keeps the direct route.
- *Generators lifted from specialisations (general curves).* Over Q(params) the generator of
  N0 delta, a torsion residue divisor of order N0, is computed over Q at good points a = v
  (native kernels), normalised (the numerator's leading coefficient 1 as an expression in z,
  Y) and its coefficients reconstructed in a (`generalParamLiftGenerator`, one parameter).
  Not a certificate: the log part is verified exactly by its residual, and a failure reruns
  the exact construction (`I^N0` by Hermite forms over Q(a)[z], whose entries grow with N0
  although the generator is small). The order-5 Kubert function on a plane cubic over Q(a)
  is answered in 8.5 s (it timed out at 280 s). Option `tragerOption["ParamGeneratorLift"]`.
- *A constant factor of a curve integrand.* `TragerIntegrateCurve[b f, ...]` with b free of x
  and y integrates f and multiplies (`tragerOption["CurveConstantFactor"]`).
- *One parameter beside algebraic constants: answers lifted from the constant points.* When
  the integral over Q(p, s) (constants as parameters) is not elementary and no certificate is
  read at a constant point, the answer is lifted from the points a = v
  (`tragerParamConstantsLift`, Pipeline.m; `tragerCurveParamConstantsLift` on a plane curve):
  the number-field engine decides each point over Q(theta), its torsion tests landing there
  the pieces of the answer (one logand per coefficient, up to a constant, and the algebraic
  part) are normalised, every coordinate on the power basis of the primitive element of
  Q(theta) is reconstructed as a rational function of a, and the candidate is returned only
  when `antiderivativeQ` proves it. Never a certificate. The Kubert integrands of orders 4
  and 5 at t = a + Sqrt[2] and t = a + I in the expanded form A + B/Y, which lie on the
  special locus of the constants-as-parameters family, are answered in 2-7 s (they declined,
  or timed out at 255 s). Options `tragerOption["ParamConstantsLift"]`,
  `["ParamConstantsLiftBudget"]` (60 CPU s).

**Presentation (unreleased: Trager presentation).** The verified answer of the radical
engine goes through a last pass, `presentLogs` (LogToArcTan.m). Each step is an identity
up to a constant, and the result is kept only when it is no larger and verifies again.
- *Cubic residue fields (unreleased, review R3 D09).* A RootSum over an irreducible rational
  cubic is written out: Cardano's real root (formal radicals while the candidate is built) and
  the complex pair for one real root, Viete's `2 Sqrt[-P/3] Cos[(phi - 2 Pi j)/3]` for three
  (`cubicRoots`, RootSumPresent.m). The logarithmic-derivative screen's answers go through the
  same presentation, and a RootSum-free real form is kept whatever its size. A quartic residue
  polynomial with two real roots is still left as a RootSum.
- *Coefficients (unreleased, review R3 D12).* At the outermost entry the answer is written as
  its algebraic part plus Sum c_i h_i over its transcendental atoms, each x-free coefficient in
  its smallest exact form (`tidyCoefficients`), kept when smaller and verified:
  `Integrate[(1 + Sqrt[2])/(x Sqrt[x^3 + 3 + 2 Sqrt[2]]), x, Method -> "Trager"]` is
  `Log[...]/3`, where it carried `(-1 + Sqrt[2]) (1 + Sqrt[2])`, and the a + Sqrt[2] variant
  `-Log[x^3]/3 + Log[...]/3`, where a factor `Sqrt[2] + a` cancelled.
  Coefficients in a rational ratio share their common factor (`tidyCommonFactor`):
  `1/(x (x^4 + 1)^(1/4))` gives `(ArcTan[y] - ArcTanh[1/y])/2`, where it was
  `(2 ArcTan[y] - 2 ArcTanh[1/y])/4`. A coefficient is also put over one denominator with
  its radicals as atoms, which cancels the factor A + B of the even quartic over Q(a)
  (313 -> 270 leaves).
- *Algebraic part.* Collected in the powers of the radical: `x^5 (3 x^2 + 2)^(3/2)` gives
  `((2 + 3 x^2)^(5/2) (32 - 120 x^2 + 315 x^4))/8505`.
- *RootSum families.* Factors free of the root, the construction's reference poles,
  leave the family.
- *Logarithms.* Logarithms with coefficients equal up to sign are combined, and the
  logarithm of a perfect power is reduced. A conjugate pair `Log[(A + r B)/(A - r B)]`
  becomes `2 ArcTanh[r B/A]`. A logand is written in the radical alone when the
  radicand is linear in `x^k`.
- *Half angles.* `ArcTan[P/Q]` and `ArcTanh[P/Q]` are halved while `Q^2 +- P^2` is a
  square.
- *Rational lines (v0.7533).* On one radical `y^n = alpha x^k + beta`, the subfield
  `Q(x^k, y)` is rational with uniformiser `u = y` (`x^k = (u^n - beta)/alpha`). When
  `n | k`, so is the subfield invariant under `x -> zeta x`, with `u = y/x^(k/n)`. A `Log`,
  `ArcTanh` or `ArcTan` whose argument is `x^d R(u)` is written as rational integration
  writes it (`lineLogands`, LogToArcTan.m):
  - `Log[x]` plus the logarithms of the irreducible factors of `R` over the constants
  - for `ArcTan[P/Q]`, one ArcTan per factor of `Q + I P` over the constants and `I`.
    A linear factor `u - p - I q` gives `ArcTan[(u - p)/q]`, a polynomial argument. On
    `u = y/x^w` this is offered beside the same ArcTan as a polynomial in `x^w/y`, and
    the one with fewer real jumps is kept. A higher factor gives Rioboo's ArcTans of
    polynomials.
  Terms are then collected over the factors, and the fibre relation
  `Prod phi_j(u) = c x^(+-k)` shortens the result. This is the balance of ArcTan and
  Log that GeneralisedGoursat reaches through its uniformisers.
  `Integrate[t^-4/(t^3 - 1)^(1/3), t, Method -> "Trager"]` is
  `(t^3 - 1)^(2/3)/(3 t^3) + ArcTan[(2 y - 1)/Sqrt[3]]/(3 Sqrt[3]) + (Log[t] - Log[1 + y])/6`
  (`y = (t^3 - 1)^(1/3)`; 72 leaves, was 177 with an ArcTan of a degree-6 quotient).
  `1/(x^3 - 1)^(1/3)` gives `-ArcTan[(x + 2 y)/(Sqrt[3] x)]/Sqrt[3] - Log[x - y]/2` (49, was
  111). Like the other rewrites, the form is kept when it is no larger and verifies. The
  cubic families that PresentRootSums writes out get the same pass. There only the
  changed summands are checked, by their derivative and their real jumps. Answers over
  `Q(params)`, and constants in Viete's trigonometric form, are left as they are. Option
  `tragerOption["LineLogands"]`.
- *Real form.* `ArcTanh` is oriented to be real.

Examples: `1/(x Sqrt[x^4 - 1])` gives `ArcTan[Sqrt[x^4 - 1]]/2` (was
`-ArcTan[(2 - x^4)/(2 Sqrt[x^4 - 1])]/4`). `(1 + 3 x^3)/(Sqrt[3 + x^3](x + 2 x^4))` gives
`-Sqrt[2/5]/3 ArcTanh[Sqrt[5/2]/Sqrt[3 + x^3]] - 2/(3 Sqrt[3]) ArcTanh[Sqrt[3]/Sqrt[3 + x^3]]`,
the GeneralisedGoursat answer. `Trager`Private`tragerOption["LogPresentation"] -> False`
restores the former presentation.

**Constant fields, one radicand, curves (v0.7062).**
- *Over I and radical constants* the log part is also built one orbit of residues at a
  time, over fields absolute over the constant field. Only its verified answer is taken
  any decline, or 25 s of CPU, hands back to the former route, which alone certifies.
  `1/((3 Sqrt[3] + x)(x^2 - 3)^(1/3))` gives
  `RootSum[-1/24 + #^3 &, Log[3 - Sqrt[3] x - 12 (x^2 - 3)^(1/3) #] # &]/2` (was leaf
  16713 over a degree-12 field). Option `tragerOption["MinimalFieldConstants"]`.
- *Radicals of one linear radicand* (`Sqrt[x - 2]` beside `(x - 2)^(1/3)`) are integrated
  on the rational curve `t^6 = x - 2` and written back in the integrand's radicals:
  `D[Log[3 x + 1 + Sqrt[x - 2] + (x - 2)^(1/3)], x]` gives
  `Log[7 + (x - 2)^(1/3) + Sqrt[x - 2] + 3 (x - 2)]` (was leaf 3693). Option
  `tragerOption["LinearRadicandRational"]`.
- *`Trager`TragerIntegrateCurve`* answers go through the presentation pass, checked
  modulo the curve: `Log[(1 + x) (3 + 2 y)]` on `y^3 - x y - 1 = 0`, where the former
  answer was `Log[(3 + 3 x + 2 y + 2 x y)^2/9]/2`. Option
  `tragerOption["CurvePresentation"]`.
- Radicals in the answer are written over the integrand's own radicand before the pass.

**Nested radicals (v0.69xx).** A radical inside another radical's base (`Sqrt[x + Sqrt[x]]`,
`(x^3 + Sqrt[x^6 - 1])^(1/3)`) is brought to flat radicals by exact changes of variable,
`Unnest\`UnnestRadicals[f, x]` (`src/internal/algebraic/Unnest.m`), innermost radical first:
- *flattening* (Lemma 3.2 of the ParallelMixedTower paper): a radicand Moebius in the variable,
  `b = (a v + c)/(d v + h)`, gives `u := b^(1/n)` (n the lcm of the degrees of `b`'s roots) and
  `v = (h u^n - c)/(a - d u^n)`
- *Euler* on a conic `y^2 = q(v)`, `q` quadratic: `w := y + alpha v` (`alpha^2` the leading
  coefficient) or `w := (y - y0)/(v - v0)` through a point; `alpha` and `y0` rational, or a
  constant square root the integrand already holds; the simplest image is kept
- the *conic in v^k*: `q` quadratic in `X = v^k`, the Euler parameter of that conic and
  `v = X(w)^(1/k)`, when every other radical becomes flat.

Each new variable is defined as a literal expression in the integrand's radicals
(`u = Sqrt[x]`, `w = x + Sqrt[x^2 + 1]`), and `b^(k/n) = (b^(1/n))^k` holds for the principal
branches everywhere, so the answer for the image comes back by plain substitution: no sign is
chosen at a sample point and no radicand is split. The image is integrated by the same
pipeline (Kummer split included) and the mapped answer is accepted only when it passes the
complex `PossibleZeroQ` check above. A proof for the image is a proof for `f` (`x = phi(u)` is
rational, so an elementary `F` would give the elementary `F o phi`), and the change of variable
is an isomorphism of differential fields. `Integrate[Sqrt[1 + x Sqrt[x]], x, Method ->
"Trager"]` is `Integrate::nonelem`; `Sqrt[x + Sqrt[x^2 + 1]]` gives
`(-3 + (x + Sqrt[1 + x^2])^2)/(3 Sqrt[x + Sqrt[1 + x^2]])` (v0.7090), the answer
in `w = x + Sqrt[1 + x^2]` read back. In the Automatic cascade nested radicals
skip the early Trager stage (it runs before DerivativeDivides and would change their
answers' form) and reach Trager at the nested-radical stage "16a", just before
ParallelMixedTower (see "Trager and Bronstein in the Automatic cascade" below).

**General curves (v0.7035).** When the simple-radical route, the Kummer split and
`Unnest` all *decline*, the integrand is treated on one plane curve `F(x, y) = 0` and
integrated by Trager's algorithm in full ([T] Ch 2–6
`src/internal/trager/CurveGeneral.m`, `GeneralPipeline.m`, `Surface.m`). A NonElementary
verdict from the radical routes is final, and the general engine never runs after one.
- *The curve.* The radicals are gathered into atoms `b_i^(1/q_i)`, innermost first. A
  primitive element `theta = Sum c_i b_i^(1/q_i)` and a lexicographic Groebner basis give `F` and
  each atom as a rational function of `x` and `theta` (shape position). Both are checked
  numerically at a sample point, against the principal branches.
- *The integral basis* is van Hoeij's (`IntegralBasis`, `src/alg_curves`), read exactly
  through `c["IntegralBasisData"]`. It is computed on the shifted curve `x = a + 1/z`,
  `y_h = Y / z^k`, where `y_h = lc_y(F) y` makes the curve monic. This keeps the shifted
  curve monic, so the monic model adds no singularity at `z = 0`.
- *Normal at infinity.* `x = a` is an ordinary point, so `z^(-k j) Y^j` is a local
  integral basis there, and Trager's normalisation ([T] Ch 2 §3) runs against it. The genus
  is `Sum delta_i - n + 1`, and `dim L(0)` is the absolute-irreducibility test.
- *Hermite reduction* is the coupled system of [T] eq. (11), solved modulo `V` by the
  adjugate.
- *Residues* are the roots of `Res_z(Norm(Z D' - G), D)`.
- *Divisors.* A residue `alpha` at a branch place is handled by the divisor
  `<D_alpha> + <D_alpha, G - alpha D'>^e`, with no change of model ([T] p.63 suggests one).
  Here `D_alpha = gcd(D, Norm(alpha D' - G))` and `e` is the largest ramification index
  over it; the derivation is in `docs/notes/TRAGER_PLAN.md`.
- *Log part.* Divisors are found principal by [T] Ch 6 §1, and the result
  `r = Sum c du/u` is checked exactly.
- *Torsion (v0.7037).* A residue divisor that is not principal on a curve of positive
  genus is reduced modulo two good primes p < q (`TorsionGeneral.m`, [T] Ch 6 §2–3).
  - *Good prime:* p > deg_y F; denominators prime to p; the residue polynomial stays
    squarefree with no zero root; the residue field has a prime of degree 1 over p; the
    reduced curve keeps its genus and stays absolutely irreducible
    (`IntegralBasis[…, Modulus -> p]`); each reduced divisor keeps its degree.
  - *The class group over GF(p):* infinity is moved to a GF(p)-point where the curve's
    fibre is irreducible, so it is one inert place `P`. Classes are reduced to `A − s P`,
    and `s = 0` iff the class is zero (Hess 2002). The order divides the class number
    `h = L(1)`, which comes from the place counts over GF(p^k), k ≤ genus
    (`c["PlaceCounts", g, Modulus -> p]`).
  - *Decision:* if the prime-to-pq parts of the two orders differ, the divisor has
    infinite order (`Integrate::nonelem`). Otherwise `N = n0 p^a q^b` is the only possible
    order, and one exact principality test of `N delta` over Q decides. The former
    `N ≤ 4` cap is gone. Example: `x/(y - x)` on `(y - x)^2 = x^4 + 10 x^2 - 96 x - 71`
    gives a verified `1/8 Log[…]`; with `- 70` it is non-elementary (the orders modulo
    two primes disagree: 3 and 5 at v0.7090, 5 and 7 when this was written; FriCAS
    agrees).
  - *Cost (unreleased: Trager timeout optimisation).* The place counts go by closed
    points over Zech-logarithm fields. The order is found one prime of `h` at a time.
    A class `Sum c_i delta_i` with large `c_i` (trace functionals reach 10^4) is
    reduced through a basis of the degree-0 lattice, with multiples of small reduced
    classes, instead of one ideal of degree ~ `Sum |c_i| deg delta_i`. Ideal inverses
    and residue ideals take their Hermite forms modulo a known multiple of the
    determinant. The results are unchanged; `nested-cube-03` went from 216 s to 17 s,
    and `curve12-rand2` from 258 s to 5 s.
- *Orbits (v0.7040).* When R(Z) has an irreducible factor of degree > 1, the log part is
  built one Galois orbit at a time over `Q(gamma) = Q[Z]/(q)` (genus 0 always; positive
  genus when the splitting field is large), with the degree-0 divisor
  `n delta_gamma - kappa (z - c)_0`, giving `RootSum` terms. The splitting field (up to
  `d!`) is never built: `(3 x - 1)/((2 x^2 + 2 x + 2) y)` on `y^3 = y + x` went from
  > 400 s to 2 s (FriCAS 0.2 s). The construction is certified by traces down to Q.
- *Trace certificate (v0.7040).* In positive genus, before the field of all residues is
  built, every trace functional `Tr(alpha gamma^j)` over `Q(gamma)` of one residue gives a
  divisor `Sum lambda_k Delta(f_k)` over the factors `f_k` of R over `Q(gamma)`
  (`residueFactorIdeal`: `<D_f, D'^d f(G/D')>`). Orders mod two primes that disagree, or
  an order refuted at a third prime (`generalTorsionScreen`), prove non-elementarity:
  `(1 + x)^(1/3)/(Sqrt[x] + 1)` is non-elementary in 3 s.
- *Without good primes (v0.7040).* A curve whose monodromy has no n-cycle (the
  biquadratic `Sqrt[x^2 + Sqrt[x^4 + 1]]`) never has an inert fibre mod p; the small
  multiples `k delta`, `k <= 12`, are then tried exactly before declining (never a
  certificate). DDI `Sqrt[x^2 + Sqrt[x^4 + 1]]/((x + 1)^2 Sqrt[x^4 + 1])` is now integrated.

- *Constants (v0.7041).* A curve over Q(constants), e.g. radical constants in the
  integrand or in a radicand, is integrated over that number field.
  - The base stages (record, coupled Hermite, residue norm and resultant) run over
    `constNF[]` as a number field. The log part reads the record back to explicit
    constants, and every residue field is an absolute field carrying the constants, so
    ideal products stay in the FLINT kernels. Over a rational residue, the orbit works in
    `constNF[]`.
  - Constants the curve does not need are split off by linearity. With
    `K = Kc(a_1, ...)`, `a_i = b_i^(1/q_i)` and `Prod q_i = [K : Kc]`, the integral is
    `Sum a^e Integrate[f_e]`, each on the curve over `Kc`. A certificate for one piece
    is a certificate for f, by the embeddings of K over Kc.
  - DDI `(3^(1/3) x + w^2)/w`, `w = (Sqrt[3] Sqrt[27 - x^3] + 9)^(1/3)` (a FriCAS-only
    case at v0.7040), is now integrated in 61 s.
- *Constant field K0 ([T] Ch 3, v0.7041).* An explicit curve irreducible over Q but not
  absolutely irreducible has `dim L(0) = d > 1`, e.g.
  `y^4 - 2 (x^3 + 1)^2 = (y^2 - Sqrt[2](x^3 + 1)) (y^2 + Sqrt[2](x^3 + 1))`.
  - A basis element `gamma` with `delta = 0` and a minimal polynomial of degree d
    generates K0.
  - `F` is factored over `Q(c)`, where c is gamma's value on a branch. The engine runs on
    that factor, and `c -> gamma(x, y)` gives an antiderivative over Q, checked modulo F.
  - Example: `TragerIntegrateCurve[x^2/y, {y^4 - 2 (x^3 + 1)^2, y}, x]` is
    `y^3/(3 (1 + x^3))`, and `1/y` there is not elementary.
  - An answer whose log constants lie beyond K0 is not defined over Q this way, and
    declines.
- *Kauers' heuristic (v0.7041).* `Method -> "TragerKauers"` and
  `TragerIntegrateCurve[…, "Kauers"]` run Kauers' Groebner heuristic on a general curve
  in the original coordinates, with the ideal `<F, D, H - Z D', q>`. In the shifted
  coordinates the places over `x = infinity` are affine and a logand rarely exists.
  - The candidate is checked exactly in the record and declines otherwise; it is never a
    certificate.
  - The logands are compact: `1/y` on `y^3 = y + x` gives `3/2 y^2 - Log[y]`.
- *Differential suite (v0.7041).* 30 classical simple-radical integrands are integrated
  by the radical engine and, as the explicit curve `y^n - g = 0`, by the general engine
  (`trager_general_differential_tests`).
  - The verdicts agree on 29.
  - The 30th, `(x^2 - 2)/((x^2 + 2) (x^4 + 4)^(1/4))`, is not decided by the general
    engine in 30 s (no inert fibre mod p).

Examples:
- `x Sqrt[2 x^2 - 3]/Sqrt[5 x Sqrt[2 x^2 - 3] - 2 x^2 + 3]` was out of reach of `Unnest`.
  It is now integrated on its quartic curve.
- `Sqrt[1 + Sqrt[1 + x^3]]` is proved not elementary (FriCAS agrees).
- At curve level, `Trager\`TragerIntegrateCurve[f, {F, y}, x]` takes an arbitrary curve:
  `TragerIntegrateCurve[1/y, {y^3 - y - x, y}, x]` is `3/2 y^2 - 1/3 Log[x + y]`.

Scope and limits:
- Where the general engine runs (`Trager\`$GeneralCurves`, `Automatic`; `True` or
  `False` force it):
  - under a pinned `Method -> "Trager"` or `"TragerKauers"`
  - in the Automatic cascade at the nested-radical stage "16a" (v0.7041), inside
    `$TragerCascadeBudget` (10 s CPU) and never resumed (`Integrate\`$TragerNestedStage`).
- Measured on the 12 DDI Vol. 1 nested radicals that reach the general engine:
  - before, the cascade left all 12 unevaluated in 0.05–3 s each
  - now it integrates 4 of them (1.5–10.8 s)
  - the other 8 cost their budget (about 10 s each) and stay unevaluated.
- Coefficients are over Q or a number field of explicit constants. Symbolic parameters,
  Q(i) and the constant trace certificate over Q(constants) are not yet supported.
- The class group mod p needs an inert fibre (one place at infinity). Kummer curves
  `y^3 = G` at `p = 2 mod 3`, and curves without an n-cycle in their monodromy, have
  none; genus 3 then needs large primes and place counts over GF(p^3) (~p^3), so those
  cases time out. Ramified residue divisors over a large field (genus 7,
  `1/((x^6 + 1) Sqrt[(x^6 + 1)^(1/3) - x^2])`) are slow too.
- FriCAS comparison: `python3 tools/trager_fricas_stress.py --general` (nightly
  `trager_general_fricas_stress`), 157 general-curve integrands plus the 125 nested
  radicals of DDI Vol. 1: 0 WRONG, 0 DISAGREE (`tests/data/trager_general_report.md`).
- Log arguments over a large residue field are verified but not yet simplified.
  `Trager\`$LastEngine` names the engine of the last call.

**Scope: Trager's algorithm over Qbar(x) (unreleased: Trager scope).** The claim the
implementation makes, and what lies outside it.

*Covered.* An integrand `f` that is an algebraic function of `x` over Qbar, with
algebraic-number constants, gets either a verified antiderivative or a certificate
that it has no elementary antiderivative. "Implementation incomplete" is not the
answer, except in the one case under "Inside the class, but not yet decided" below.
Two forms of input are covered:
- `f` written with radicals in `x`. This includes one radical, several radicals (Kummer
  split and compositum curve), and nested radicals (Unnest, then a general curve).
  A real root `Surd[u, n]` counts as a radical (fix C12).
  This is `Integrate[f, x, Method -> "Trager"]` and `Trager`TragerIntegrate[f, x]`.
- `f(x, y)` on a plane curve `F(x, y) = 0`, via `Trager`TragerIntegrateCurve[f, {F, y}, x]`.

The constants may be any explicit algebraic numbers:
- rationals and I
- radicals of rationals, including even roots of negative numbers
- nested and complex radicals
- Root objects (any number of them, with or without a primitive element known to
  `ToNumberField`)
- AlgebraicNumber objects.

They may appear anywhere: as factors, in denominators, in the radicand, and in the
curve's equation. A curve over Q that is not absolutely irreducible is integrated over
its constant field K0, including K0 = Q(i) and Q(Sqrt[-3]).

*How each answer is justified.*
- An antiderivative is returned only after the exact check
  `PossibleZeroQ[D[F, x] - f]`, or `curveZeroQ` on the curve.
- A "not elementary" answer is one of Trager's certificates: a pole at infinity, or a
  nonzero holomorphic remainder, or a residue divisor of infinite order. Infinite
  order is shown by its orders modulo two good primes, by a trace functional, or by a
  refuted only possible order.
- The order of a divisor modulo p comes from the class number `h = L(1)`, after
  Lagrange (`h cl = 0`) is asserted:
  - the place counts give L for `p^genus <= 4*10^7`
  - beyond that, p-adic cohomology gives it (`c["LPolynomial", Modulus -> p]`):
    Kedlaya's algorithm for curves of degree 2 in y, Gaudry and Guerel's for binomials
    `a_m y^m + a_0`, and its generalisation to radicands with mixed multiplicities
    (each exponent prime to m); Tuitman's algorithm for every other plane curve
    (v0.7066), including binomials with an exponent not prime to m.

*Outside the claim, and how it is reported.*
- **Symbolic parameters** (`Sqrt[x^3 + a]`). Phase 4.4 decides most of these, but not
  all. The remaining gaps report "implementation incomplete" with a site id:
  `Trager:parameters-with-constants`, `Trager:logpart` over Q(a),
  `Trager:algebraic-constant` (the radical of a parameter), `Trager:not-algebraic`.
- **Transcendental constants.** One of Pi or E is taken as a parameter, since
  Q(Pi) and Q(a) are isomorphic. Both together (`Sqrt[x^3 + Pi + E]`) report
  "implementation incomplete" (`Trager:radicand-not-rational`), because their
  algebraic independence is open.
- **Constants written as values of transcendental functions** (`Cos[Pi/7]`) are
  reported as a transcendental function, outside the class. Write them as radicals,
  Root objects or AlgebraicNumber.
- **Non-algebraic integrands** (`x^Sqrt[2]`, `Sqrt[x] Sin[x]`, an unknown `g[x]`) are
  declined as outside Trager's class. Integrate comes back unevaluated, or points to
  `Method -> "Bronstein"` for Log/Exp towers.
- **Curves that are reducible over Q** (`{y^2 - x^2, y}`), or over the field of the constants
  of F, decline with a reason that says so: `outside Trager's class: the curve ... = 0 is
  reducible, (x - y)*(x + y) up to a constant; ...` (formerly the opaque `integralBasis`).
  The integrand is not a function on an irreducible curve; integrate it on the factor it lives
  on. A curve irreducible over Q that splits over a larger field is not this case: the
  constant-field route takes it. A curve **linear in y** is no algebraic curve: y = -F_0/F_1,
  the integrand is rational and is integrated as such, verified on the curve (formerly internal
  `generalCurveDegree`). A reducible radical
  declines in the same way when the denominator vanishes on a component.

*Inside the class, but not yet decided* (v0.7068). One narrow
case. The former gap -- curves of genus at least 13 whose every good prime has
p^genus above the place-count range, general plane curves and binomials with an
exponent not prime to m -- is closed by Tuitman's algorithm
(`c["LPolynomial", Modulus -> p]`, `src/alg_curves/ac_tuitman.c`): on
`{y^3 + x y + x^14 + x + 1, y}` (genus 13) `1/((x - 2) y)` is certified not
elementary in 19 s (formerly past 600 s). The good-prime search of the general
torsion no longer has a cap and provably ends (`docs/notes/TRAGER_PLAN.md`, "The
good-prime bound"). Each condition it tests either holds outside an explicit finite set
of primes, or holds on a set of positive density (Chebotarev):
- the frame, the genus and the residue degrees: `generalCurveBound`, from the
  discriminant of `lc_y(g) disc_y(g) Dn` (Beckmann's good-reduction theorem)
- Tuitman's hypotheses: `c["TuitmanBadPrimes"]`.

So `TorsionGeneral:no-good-primes` is an internal invariant. A failure outside the bad
set is reported as an internal error, never as a decline. A curve whose branch points
collide modulo the first 60 odd primes, which the former search left at
`TorsionGeneral:no-good-primes`, is now decided past them.

The one case left: a curve whose *equation* has algebraic constants, is not of
degree 2 in y or a binomial, and has no good prime inside the place-count range.
Tuitman's algorithm works over Q and is given a lift of the reduction, which is a
model of another curve, so the search keeps a bound there and reports
`TorsionGeneral:class-number`. No audited input reaches it. For integrands written
with radicals, and for curves over Q, the statement is unconditional. Radicals with
mixed multiplicities whose exponents are prime to m, such as
`((x^2 + 1)^2 (x^13 + x + 1))^(1/3)` (genus 14), are decided (v0.7062). The site
`TragerGeneral:constantFieldAnswer` is gone: `curveZeroQ` is complete for algebraic
constants.

*Resources.* A verdict can cost more than a session allows. These inputs are slow:
- residue fields of high degree over a large constant field
- a p-adic L-polynomial at a large first prime (the genus-14 witness at p = 59 takes
  22 s)
- a few K0 components
- the timeouts listed in `docs/notes/TRAGER_PLAN.md`.

These inputs are in the class the algorithm decides; the claim is that no search
bound stops them, not that each verdict arrives in a usable time. A cost that grows
much faster than the problem is a defect, though: the cliff at radical index n >= 10
found by an adversarial review (C03) is fixed (v0.7107, `docs/notes/TRAGER_PLAN.md`, "A
single radical of large index"). The audit table in TRAGER_PLAN.md ("Completeness audit
(current)") lists every remaining site and its class.

**Adversarial review R4 (v0.7283-v0.7287).** See `docs/notes/TRAGER_ADVERSARIAL_R4.md` for the
findings and `tests/test_trager_adversarial_r4.c` (one ctest per finding) for the witnesses.
- *Results independent of the session.* The class-number memo of the general torsion is keyed on
  the curve reduced mod p, not on its spelling: a curve over Q(Sqrt[2]) and the same spelling over
  Q(2^(1/4)) are different curves mod p (R4-D01).
- *Self-checking certificates.* Every "nonzero holomorphic differential" certificate first checks
  that the residual is holomorphic at every place (finite: squarefree least denominator on the
  integral basis and a numerator vanishing at its places; infinity: the record's own test); a
  failure is an internal error, never a verdict. The curve entry verifies a RootSum answer by the
  exact trace of its summand (degree <= 6), the points test beyond. `TragerIntegrateCurve`
  declines an integrand that is not a rational function of x and y (a radical of x beside y,
  which gave a false "not elementary").
- *Constants.* Over a constant field other than Q, a component whose residue field is larger than
  one residue's goes to the general engine (constant-aware trace certificate, orbits, Q-basis)
  before the Q-basis construction over the splitting field; the general fallback past the radical
  torsion's budget takes constants; the absolute field of a residue over constants of several
  radical bases is built by the norm over K0; a curve over Q whose components are lines over a
  constant field is integrated once over Q(s)(x), s -> gamma(x, y); a curve with constants in its
  equation finds its constant field over those constants. Under Automatic, the algebraic-constant
  Trager stage is resumed after its budget (R4-C01, C02, C04, D03, A01; D02 in part).
- *Ratchet.* A radical-torsion budget decline that the general engine does not settle is the
  counted site `TorsionModP:radical-budget`.
- *The log part on the whole curve.* When at least two components a_i y^i of an integrand on a
  radical of index n >= 3 have irrational residues, the general engine integrates it on y^n = g at
  once (route `WholeCurve`); the per-component construction remains the fallback (R4-E01).
- *Dependent radicands.* Radicands that share irreducible factors are rewritten over them, each radical
  with a locally constant unit (`Sqrt[-x] = u Sqrt[x]`, u = +-I by region), integrated over Q(units)
  and put back (route `RadicalBasis`, or `RadicalBasisInterpolate` when the units' values must be taken
  one by one). `Sqrt[1/x]` is no longer identified with `1/Sqrt[x]` (false for x < 0) (R4-B01/B02).
- *u = x^k.* k is read from the gcd of the exponents of x (R4-C03).
- *Root objects of x.* An integrand rational in x and one `Root[p(x, #), k]` is integrated on the curve
  p(x, y) = 0 (`Method -> "Trager"`; R4-C06).
- *The direct package entry.* `Trager`TragerIntegrate` called outside every Integrate takes the
  general-curve engine, as `Integrate[f, x, Method -> "Trager"]` does (``Integrate`InsideQ[]``
  tells it from the cascade's early Trager stage, which runs inside Integrate and leaves the engine
  to stage 16a). `Trager`$GeneralCurves = False` turns it off; a decline reason then says so (R4-C05,
  M9).
- *Presentation.* `arcTanhPair` (`TragerKauers`) takes the ArcTanh form only when N + D and N - D
  are nonzero modulo the curve (no `ArcTanh[ComplexInfinity]`; R4-E04).
- *Definite integrals.* King's rule's midpoint probe and Newton-Leibniz's sample and limit probes are
  muted: a pole there no longer prints `Power::infy` / `Infinity::indet` or trips `Check` (R4-B04).

**Symbolic parameters (Phase 4.4, v0.6574).** A symbol other than `x` (not a
`System\`` constant: `Pi`, `E` and `Log[2]` are not parameters) is a transcendental
constant with derivative 0, and the constant field is C = Q(a, b, ...). Every verdict
is exact over C (theory note E4.4, `docs/notes/bronstein_extensions.tex`):
- an antiderivative is an identity over C, so it is valid for every value of the
  parameters outside a proper Zariski-closed set (where a denominator, leading
  coefficient or discriminant met in the answer vanishes). That set is not reported
- "not elementary" holds over C, and for every parameter value outside a
  **countable** set, which need not be Zariski-closed: `x^a E^x` is not elementary
  over Q(a), but is elementary at every a in Z>=0.

Residue fields are `Q(a)[t]/(q)` (`fieldFn`), so a residue polynomial with parameter
coefficients gives a `RootSum` over Q(a). For example,
`(x + a)/((x^2 - a) Sqrt[x^2 + a])` has its log part over a quartic in Q(a); the
presentation pass writes it as two `ArcTanh` terms in `Sqrt[a]` (leaf 110 at v0.7090), and
`1/Sqrt[x^3 + a]` is proved not elementary. The x-free content of each log argument
is dropped.

Torsion in positive genus (v0.6575) is decided by specialising the parameters
(E4.4d). At a good point a0 in Q^r, the curve, the residue field, the residues and
the residue places keep their shape. The order N0 of the specialised divisor is the
only possible order. Principality of N0 delta is then decided over Q(a) itself.
- `1/(x Sqrt[x^3 + a])` is elementary: its divisor is 3-torsion for every a.
- `1/(x Sqrt[x^3 + a x + 1])` is not elementary over Q(a): N0 delta is not
  principal. It is elementary at a = 0, a point of the countable exceptional set.
- `1/((x - 2) Sqrt[x^3 + a])` is not elementary: at a0 the orders modulo two
  primes disagree.

When Phase 4.4 landed it did not take parameters together with Q(i) or radical
constants, nor a radical of a parameter. Both are now handled by later rounds
(`tragerConstantsAsParameters`, `tragerParamRadicals`; `docs/notes/TRAGER_PARAMETERS.md`):
at v0.7090 `I/Sqrt[x^2 + a]` gives `I Log[x + Sqrt[a + x^2]]`, `(2 x + Sqrt[5])/((x^2 +
Sqrt[5] x + a) Sqrt[x^2 + Sqrt[5] x + a])` gives `-2/Sqrt[a + Sqrt[5] x + x^2]`, and
`1/((x - Sqrt[a]) Sqrt[x^3 + 1])` is certified not elementary. What remains is listed
under "Outside the claim" in the scope section above.

Since v0.6587 the Automatic cascade passes parametric integrands to this method
by default (`Integrate\`$CascadeParameters` names `"Trager"`; see "Trager and Bronstein
in the Automatic cascade"). `Integrate[1/Sqrt[x^3 + a], x, Method -> "Trager"]`
certifies `Integrate::nonelem` over Q(a); under Automatic an earlier stage answers the
same integrand first, with a `Hypergeometric2F1` (v0.7090), so no message is issued. Inside the cascade, a log part over Q(a) that has
orbits of degree > 1, no torsion proof, and a crude splitting-field degree above 24
declines instead of building the splitting field. That construction can run for
minutes (benchmark 258, torsion-006).

The method follows B. M. Trager, *Integration of Algebraic Functions* (MIT thesis,
1984), restricted to simple radical extensions. It is implemented in Mathilda's own
language in `src/internal/trager/` (one file per stage, every function with a
`::usage` docstring) and loaded on first use.

**Pipeline.**

1. **Canonical form** `f = Sum a_i(x) yh^i`, where `yh = q r^(1/n)` and `yh^n = g` is
   in Q[x].
2. **Components.** `a_0` is integrated as a rational function. Each other component
   `a_i yh^i` is integrated on its own curve `Y^m = G` with `Y = yh^i/s`. This curve
   is absolutely irreducible, and every multiplicity is below `m` ([T] Appendix A:
   `f` is elementary iff every component is).
3. **Shift.** If the differential has a pole at infinity, infinity is moved to an
   ordinary finite point by `x = a + 1/z`.
4. **Hermite reduction** on the integral basis `w_i = Y^i/d_i`, which is diagonal for
   d/dx and normal at infinity.
5. **Two non-elementarity certificates.** A pole at infinity left in the remainder,
   or a nonzero remainder with no residues, proves the integral is not elementary.
6. **Residues.** They are the roots of `S(Z^m)`, where
   `S(W) = Res_x(W E'^m - N^m G, Bp)`. From them the residue field K, a Q-basis of
   the residues, and integer coordinates are computed.
   - **Genus 0, or a large residue field:** cubic and higher factors of the residue
     polynomial are handled one Galois orbit at a time, over `Q[Z]/(q)`. The divisor
     is `Delta(gamma) - kappa P` (or `m Delta(gamma) - kappa (x - c)_0`), and the
     answer is a `RootSum`.
   - **Positive genus:** the complete Q-basis construction over the splitting field
     comes first, because a single orbit divisor need not be torsion when the
     residues satisfy Q-linear relations.
7. **Divisors.** One divisor per basis element, built as a product of the ideals
   `(N Y - alpha E', Bp)` of the integral closure.
8. **Torsion order and generator.** The order of each divisor class comes from its
   orders modulo two primes of good reduction ([T] Ch 6 §2–3). If the prime-to-pq
   parts disagree, or N·delta is not principal, the divisor is not torsion and the
   integral is not elementary. Otherwise the generator `u` is the basis row that is
   regular at infinity after normalising at infinity ([T] Ch 6 §1).
   - **Reduced class arithmetic** (`Jacobian.m`). Over GF(p), classes are kept in
     reduced form, so a class addition has constant cost:
     - The frame is centred at a root of G whose multiplicity is prime to m, so
       infinity is one totally ramified place P of degree 1.
     - Each class is `[A - deg(A) P]` with A effective of degree at most the genus,
       found by Riemann–Roch through a Popov-reduced basis.
     - With a single place, the reduced representative is unique, so its Hermite
       form is a canonical key.
   - **Order search.** The order modulo the smaller prime p is found by linear
     steps, then baby-step giant-step with a bound multiplied by 16 until the order
     turns up. The work is O(√order), and the Weil bound is only the theorem's
     ceiling (exceeding it is an internal error). Modulo q the order must be
     `n0 p^a q^b`: the q-free part a is read off `p^a (q^B c)` and then b off
     `q^b (p^a c)`, in A + 2B multiplications.
   - **Trace-functional certificates** (`traceCertificate`, `Pipeline.m`). The
     Q-basis construction needs the field of *all* residues, which can be
     enormous (degree 36–64 in practice), but a proof of non-elementarity does
     not. If the integral is elementary, `r = Σ c_j du_j/u_j`, and for every
     Q-linear λ on the span of the residues,
     `Σ_i λ(α_i) Δ(α_i) = Σ_j λ(c_j) div(u_j)` is torsion. For a residue γ and
     `g ∈ Q(γ)`, `λ_g(α) = Tr(α g)` is unchanged by every automorphism fixing γ,
     so it is constant on the roots of each factor `f_k` of R over Q(γ). Its
     divisor `Σ_k λ_k Δ(f_k)` is therefore defined over Q(γ), whose degree is
     that of a single factor of R. `Δ(f) = (Bp, Ep^d f(N Y/Ep))` is the divisor
     of the places whose residue is a root of f. With g = γ^j, j = 0 … deg − 1
     (one power can vanish when power sums of R do), each such divisor of
     infinite order is a certificate. When none is found the full construction
     follows. Examples: integrals that needed splitting fields of degree 36–64
     (220 s to over 30 min) are certified in 0.06–0.15 s; one over a degree-12
     field takes 18 s.
   - **Torsion screen.** Before N·delta is formed over the residue field, `N delta`
     reduced at three further good primes must be principal. Reduction is a
     homomorphism, so a nonzero class there proves that N·delta is not principal.
     N is the only possible order, so that is a certificate of infinite order,
     reached without characteristic-0 arithmetic. In characteristic 0 the heights
     of a non-torsion class grow quadratically in N; the two genus-1 cases with
     predicted order 21 went from over 240 s to 0.5 s.
   - **Large orders over the residue field.** For N above 12 with a rational root
     of G, N·delta is formed by doubling and adding in reduced form. Its generator
     is then a short product, which gives a sum of logarithms.
   - **Smaller N.** The ideal of N·delta is built in one step. Each residue
     contributes `(A^k, Y - phi_k)`, with `phi_k` the Hensel lift of the branch
     value, and its inverse `(A^k, H_k)/A^k`.
   - **Hermite forms** of ideal products are taken modulo the known determinant.
   - **Native kernels.** The Hermite forms (with the ideal products and the
     `idealReduce` step fused in), the Popov reduction, determinants and adjugates
     (the inverse of an element), and division and gcds over Q(θ)[x] run in C on
     FLINT's generic rings: ``FLINT`PolynomialHermiteForm``,
     ``FLINT`PolynomialWeakPopovForm``, ``FLINT`PolynomialDetAdjugate``,
     ``FLINT`PolynomialQuotientRemainder``, ``FLINT`PolynomialExtendedGCD`` and
     ``FLINT`PolynomialFieldGCD`` ([FLINT context](../flint/index.md)). The package routines
     remain the reference: `tragerOption["NativeKernels"] = False` selects them.
     A GF(p) class addition went from 0.2–0.7 s to a few milliseconds.
9. **Exact check of the log part** in K(x)(Y). A nonzero difference is a holomorphic
   differential and proves the integral is not elementary.
10. **Reassembly.** The answer is rewritten in the user's radical (lowest powers),
    turned into real form (complex log pairs become `ArcTan`), and checked with
    `PossibleZeroQ[D[F, x] - f]`.
11. **Collected arguments** (`collectLogArgs`, `LogToArcTan.m`; Bronstein's answers
    pass through the same presentation). Each `Log`/`ArcTan` argument that involves a
    radical `b^(1/n)` of the integrand is simplified (`Simplify`, no assumptions,
    0.5 s CPU per argument, arguments above 400 leaves left alone), written over one
    denominator, reduced modulo `(b^(1/n))^n = b` (no `b^(4/3)`), and numerator and
    denominator are collected in the powers of `b^(1/n)` with their constant content
    in front. Every step is an identity of the argument on every branch (no
    `PowerExpand`). A summand `c Log[a]` or `c ArcTan[a]` whose argument becomes a
    constant is dropped (a constant of integration). An argument is replaced only
    when its new form is no larger, and the answer only when it is no larger and
    passes the `PossibleZeroQ` check again. `intsimp_finalize` no longer spreads an
    radical-bearing inverse-trig argument with a denominator in `x` over one fraction
    per numerator monomial when that would make it larger. Example:
    `Integrate[x^3/(x^3 - 1)^(1/3), x, Method -> "Trager"]` is
    `x (-1 + x^3)^(2/3)/3 + ArcTan[(1 + 3 x^2 (-1 + x^3)^(1/3) - 3 x (-1 + x^3)^(2/3))/(Sqrt[3] (1 - 2 x^3 + x^2 (-1 + x^3)^(1/3) + x (-1 + x^3)^(2/3)))]/(6 Sqrt[3]) - Log[-1 + 3 x^2 (-1 + x^3)^(1/3) - 3 x (-1 + x^3)^(2/3)]/18`
    (LeafCount 125, was 262).

**Results.** An antiderivative is returned only after it has been verified. The
method symbol returns `{"not elementary", reason}` (also announced as
`Integrate::nonelem`, which `Quiet` silences and `Check` catches) or
`{"failed", reason}`. `Integrate` leaves both unevaluated. Under the pinned
`Method -> "Trager"` (or `"TragerKauers"`) a `{"failed", reason}` -- an internal invariant, a
heuristic that did not close -- is announced as `Integrate::tragerfail`, so `Check` fires on an
integral the method left without a verdict (routed through the message funnel: `Quiet`
silences it). The cascade's unpinned probes of the same method stay silent.

**No search is capped.** Shift points, good primes, torsion orders and residue
fields are searched or built for as long as the problem needs. Every such loop
provably ends: finitely many bad points, a positive density of good primes, the
Weil bound, and a splitting field of finite degree. The good-prime argument needs
every datum reduced by ONE homomorphism of the constant field: the constants are
first canonicalised (`canonicalRadicalGenerators`: b^(p/q) -> b^(1/q), so 2^(1/3),
2^(-1/3), 2^(-2/3) -> 2^(1/3); a generator the others give is dropped), and
`gfMod` reduces every element of the field, a Root-object spelling included. Until
then 2^(-1/3) (the evaluator's spelling of 2^(2/3)/2) made a three-generator field
whose primitive element was a Root object; the frame root, written in it, reduced to
no root mod p, and the radical engine's search (`goodPrimes`, `TorsionModP.m`)
rejected every prime to past 98 000. That search also carries a defensive bound,
`tragerOption["GoodPrimeSearchMax"]` (20000 primes): reaching it is an internal
failure (`goodPrimeSearchBound`, announced by `Integrate::tragerfail`), never an
endless loop or a verdict. Large splitting fields that
`ToNumberField` cannot build come from an algebraic tower (`residueFieldTower`).
The tower adjoins one root of a nonlinear factor at a time, factors over the
current field by Trager's norm method, and takes the primitive element
`beta + c theta` of each new layer. A genuinely hard integral therefore takes
longer instead of declining; a time limit is the caller's (`TimeConstrained`).

**Declines (no verdict):**

- (no longer a decline) several radicands that `KummerSplit` cannot separate:
  `1/(Sqrt[x] + Sqrt[x + 1])`, the former example, is integrated at v0.7090
  (`2/3 (1 + x)^(3/2) - 2/3 x^(3/2)`), and a separable compositum is split and each
  piece integrated
- transcendental functions
- an internal invariant failure (a bug never becomes an answer or a false
  certificate).

**Outside the algebraic class: Integrate::tragerclass** (unreleased: Trager
outside-class warning). Trager's method decides algebraic integrands. Under the
explicit `Method -> "Trager"` (or `"TragerKauers"`), an integrand outside that class
returns unevaluated with the warning `Integrate::tragerclass`, not
`Integrate::incomplete`. It has two forms:
- **A transcendental function** (`Sin[x] Sqrt[x]`, `E^x/Sqrt[x]`, `Sqrt[x] Log[x]`): the
  warning suggests `Method -> "Bronstein"`, which takes elementary towers of Log and Exp:

  ```
  In[1]:= Integrate[E^x/Sqrt[x], x, Method -> "Trager"]
  Integrate::tragerclass: The integrand E^x/Sqrt[x] holds a transcendental function of x:
  Method -> "Trager" decides algebraic functions only; try Method -> "Bronstein", which
  takes elementary towers of Log and Exp.
  Out[1]= Integrate[E^x/Sqrt[x], x, Method -> "Trager"]
  ```

- **No algebraic function at all**, and not Bronstein material either: a power with an
  exponent that is not rational (`x^Sqrt[2]`, `x^a`), `x` inside an unknown function
  (`Sqrt[x] f[x]`), or a denominator that vanishes identically on a component of a
  reducible radical (`1/(Sqrt[x^2] - x)`). The plain form gives the reason without a
  suggestion.

Further details:
- The warning goes through the message funnel. `Quiet[...]` and
  `Quiet[..., Integrate::tragerclass]` silence it, and `Check` sees it.
- The method's result list is unchanged (`{"implementation incomplete", reason}` or
  `{"failed", reason}`). So Bronstein, the Kummer split, ParallelMixed and the Automatic
  cascade, which call the same routine, behave exactly as before.
- The cascade does not print the warning.
- Nested radicals and radical composita are algebraic, so they keep
  `Integrate::incomplete` when the general engine does not decide them.

The mechanism is `Trager`$LastOutcome`, the record of the last failure: its class and
whether the integrand is outside the class (`"Bronstein"`, `"plain"`). It is read
through `Trager`TragerOutsideClass[]` by the pinned method only.

Algebraic and complex constants are accepted: `Integrate[1/Sqrt[x^2 + Sqrt[2]], x,
Method -> "Trager"]` is `Log[x + Sqrt[Sqrt[2] + x^2]]`, and `1/Sqrt[x^3 + I]` is
certified non-elementary.

**A general number field of constants (v0.6916).** The constants may be any exact
algebraic numbers: nested radicals (`Sqrt[1 + Sqrt[2]]`), `Root` objects and
`AlgebraicNumber`s, with or without `I` (`src/internal/trager/Constants.m`).
Before, only radicals of rationals were taken, and anything else gave
`Integrate::incomplete` ("algebraic constant in the integrand").
1. The constant atoms are collected, inner ones first. An atom joins the
   generators when it raises `[Q(generators) : Q]`. The degrees come from
   `ToNumberField` (the exact qqbar engine), so a dependent atom is found, not
   assumed: `Sqrt[23 + 17 Sqrt[2]] = (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]`.
2. K = Q(generators) = Q(γ), with γ a primitive element. Each dependent atom is
   written in γ (qqbar, certified, then checked again exactly by `RootReduce`)
   and read back in the tower basis `∏ g_i^e_i` of the generators. The
   integrand then carries only the generators.
3. The algorithm runs with every coefficient in K. Zero tests are exact
   polynomial arithmetic modulo the minimal polynomial of γ. Reduction mod p
   uses a degree-1 prime of K. The absolute field of each residue orbit is
   built by Trager's primitive element `δ = β + k γ` over K's own generator: a
   resultant and a subresultant, with no numerical compositum. The field of all
   the residues is built one root at a time over K. Elements are read back in
   the tower basis, and square roots of constants have their rational content
   taken out (checked again).
4. The orbit construction comes first, and the Q-basis construction over the
   field of all the residues is the complete fallback. That field has absolute
   degree `[K : Q]` times the splitting degree.

| Integral | Result |
|---|---|
| `Integrate[(34 + 9 Sqrt[2] + 6 Sqrt[23 + 17 Sqrt[2]] + 7 x)/((-26 - 18 Sqrt[2] + 6 Sqrt[82 + 58 Sqrt[2]] + 2 (1 + 3 Sqrt[1 + Sqrt[2]]) x + x^2) Sqrt[x^3 - 30 x - 56]), x, Method -> "Trager"]` | four logarithms over Q(Sqrt[2], Sqrt[1 + Sqrt[2]]) and the square roots of two residues, ~2.6 s |
| `Integrate[1/((x - Root[#^3 - # - 1 &, 1]) Sqrt[x^2 + 1]), x, Method -> "Trager"]` | an antiderivative in the `Root` |
| `Integrate[Sqrt[x^2 + Sqrt[1 + Sqrt[2]]]/x, x, Method -> "Trager"]` | `Sqrt[..] - (1 + Sqrt[2])^(1/4) ArcTanh[..]` (the two logarithms combined by the presentation pass) |
| `Integrate[1/Sqrt[x^3 - Sqrt[1 + Sqrt[2]] x + 1], x, Method -> "Trager"]` | `Integrate::nonelem` (holomorphic remainder) |
| `Integrate[x/((x - Sqrt[1 + Sqrt[2]]) Sqrt[x^3 + 1]), x, Method -> "Trager"]` | `Integrate::nonelem` (residue divisor of infinite order) |

Limits:
- I together with a nested radical gives large absolute fields. For
  `Sqrt[x^2 + I Sqrt[1 + Sqrt[2]]]/x` the field of one residue orbit has degree
  16, and the integral takes about 70 s. The time goes to expression-level
  reduction modulo a degree-16 minimal polynomial.
- `Method -> "Bronstein"` still refuses non-radical constants
  (`Tower:algebraic-constant`).

**Examples.**

| Integral | Result |
|---|---|
| `Integrate[1/Sqrt[x^2 + 1], x, Method -> "Trager"]` | `Log[x + Sqrt[1 + x^2]]` |
| `Integrate[1/Sqrt[1 - x^2], x, Method -> "Trager"]` | `ArcTan[x/Sqrt[1 - x^2]]` |
| `Integrate[1/(x Sqrt[1 - x^3]), x, Method -> "Trager"]` (torsion order 3) | `1/3 Log[(-2 + x^3 + 2 Sqrt[1 - x^3])/x^3]` |
| `Integrate[(x^4 + 1)^(-1/4), x, Method -> "Trager"]` (genus 3, torsion 4) | `1/4 Log[...] + 1/4 ArcTan[...]` |
| `Integrate[x/Sqrt[1 - x^3], x, Method -> "Trager"]` | `Integrate::nonelem` (pole at infinity after Hermite) |
| `Integrate[1/Sqrt[x^3 + 1], x, Method -> "Trager"]` | `Integrate::nonelem` (holomorphic remainder) |

**`Method -> "TragerKauers"`** runs the same stages 1–6. For each irreducible factor
`q` of the residue polynomial it then looks for the least `k` such that
`<Y^m - G, Bp, N Y - Z E', q>^k` is principal modulo the curve and `q`
(lexicographic Groebner bases). The logands give
`(1/k) RootSum[q, # Log[p] &]`. The result is checked exactly by traces over
Q[Z]/(q). Where the heuristic does not close (e.g. `(x^4 + 1)^(-1/4)`) the method
declines. Its non-elementarity certificates come only from the shared stages 3–6.

Since the Groebner decision procedure (unreleased), a component whose curve has a
one-point model goes to it first (`Trager\`GroebnerLogPart` below: Kauers' per-factor
ideals tested once each by the weighted-order criterion, then the complete Q-basis
core), within `"GroebnerKauersBudget"` CPU seconds (default 30). Its certificates are
proofs, so `TragerKauers` now certifies non-elementarity on those curves too. Curves
that are not C_ab get the general one-point model (`Trager\`OnePointModel`) when their
genus is at most `"GroebnerKauersOnePointGenusMax"` (default 2; option
`"GroebnerKauersOnePoint"`, default `True`): on the corpus of the integrate-family
suites, 225 components moved to the Groebner engines (`Sqrt[x^2 + 1]/(x^3 + 1)` from
Kauers' heuristic, `x/Sqrt[x^4 + 10 x^2 - 96 x - 71]`, order 8, from Trager's
construction) at equal speed, while genus 3 to 10 cost up to 36 s more
(`x^6/((2 + x^4) (2 x^4 - 3)^(3/4))`: 0.25 s to 36 s; `(x^6 + 1)^(-1/6)`: 3.3 s to 25 s
two genus-6 curves: 0.2 s to 31 s, the budget) and are gated. On any
other curve, or after that budget, the lexicographic heuristic above runs, now re-run
once on its residual when the residual is again a remainder `(N2/E2) Y dx`
(Kauers' Example 9; option `"KauersRounds"`, default 2), and Trager's construction
after it. With `Trager\`$LogPartEngineLog = {}` each component appends
`<|"Curve" -> {m, G, x}, "Engine" -> e, ...|>`, e one of `"GroebnerPerFactor"`,
`"GroebnerQBasis"`, `"Hermite"`, `"KauersLex"`, `"Trager"`.

### Trager`GroebnerLogPart

**`Trager\`GroebnerLogPart[f, x]`** (unreleased) decides whether the integral of `f` --
an algebraic function of `x` over Q: a rational function of `x` times radical powers
on a curve `Y^m = G(x)`, plus a rational part; several components, nested radicals
and several radicands are reduced to that (below) -- is elementary, by Groebner bases, and returns the record of the
decision. It completes Kauers' heuristic. Kauers searches the reduced basis of `J^k`
for a generator, for `k` up to a fixed bound. That search can miss a generator that is
not a basis element. It also has no proved stopping `k`, and per-value residue
divisors are not Trager's Q-basis divisors. The procedure:

1. **One-point model.** The curve is used as is when `G` is squarefree and
   `gcd(m, deg G) = 1`. Then there is one place `P` at infinity, it is rational, and
   `Q[x, Y]/(Y^m - G)` is the integral closure. Otherwise a rational root `a` of `G` of
   multiplicity prime to `m` is moved to infinity (`x = a + 1/z`). Any other curve
   gets the one-point model of `Trager\`OnePointModel` (below) at a rational place off
   the residue divisors, in a frame where the differential is regular at infinity
   (the curve itself, or an ordinary point moved to infinity). A curve with no
   rational place found is **twisted**: for the first rational `a` with `G(a) != 0`
   off the poles of the differential, `c1` the m-th-power-free part of `G(a)` and
   `theta = c1^(1/m)`, the curve `Y1^m = G/c1` (`Y = theta Y1`) has the rational place
   `(a, r)`. Over `Q(theta)` the two curves are isomorphic and `c Y dx = theta (c Y1 dx)`,
   with `c Y1 dx` a differential over Q, so its decision is the decision of the
   integral: the verdict and certificate carry over, and the antiderivative is `theta`
   times that of `c Y1 dx` with `Y1 = Y/theta`. This is the book's construction over a
   place of degree `m` with descent of the generator (Lemma ch18:lem:descent), done
   once for the curve. The `"Model"` record then carries `"Twist" -> {G, Y -> theta Y}`
   and `"Curve"` is the twisted curve. (`y^2 = -x^2 - 1` has no rational point at all
   `(3 - x^2)^(31/2)`, `x^6/((2 + x^4) (2 x^4 - 3)^(3/4))`, ... none within the search.)
2. **Weighted order.** `x` and `Y` have pole orders `m` and `deg G` at `P`. The weight
   matrix `{{m, deg G}, {0, 1}}` (residue-field generators in a lower block) orders
   the monomials `x^a Y^b`, `b < m`, by pole order, and their weights are distinct.
3. **Criterion.** Let `f` be the least element of the reduced basis of an ideal `a`.
   Then `a` is principal iff `w(f) = dim O/a`, and then `a = f O`. Negative
   coefficients go through `g = Prod A_i^(N b_i)`. Its divisor is `N B + C`, where `C`
   is the conjugate places, so the closed form of the ideal quotient `g O : I(N B)` is
   `I(C)`. `N delta` is principal iff `I(N A) I(C)` is, and then `u = f/g`. On a
   one-point model `g` is the least element of `I(N B)` (`div g = N B + C - w(g) P`)
   and the tested ideal is the quotient `(g I(N A) : I(N B)) = I(N A) I(C)`.
   A residue place over the `x` of `P` (another place over `x = a`, a pole of the
   generators' denominators `(x - a)^k`) is reached by local expansion: `Y` is lifted
   to `(x - a)`-adic precision raised by the denominators' degree, and each generator
   `u_i = num_i/den_i`, regular there, is `(num_i(x, Phi)/s_i)/(den_i/s_i)` with `s_i`
   the part of `den_i` at those roots, an exact quotient (`gbOPContract`). This
   closes what was declined as `"PlaceConflict"`.
4. **Stages.** On a one-point model of positive genus the `"PerFactor"` stage runs at
   the model's place `P` (v0.7397; only the `"QBasis"` stage ran there before): the order
   of `Delta(gamma) - kappa P` is found by reduction modulo two primes with `P` as a
   reference place of its own (an ordinary rational place `(a0, y0)`, kept ordinary and
   off the residue places and the frame centre at every prime used; a rational branch
   place is the frame root), then `I(N_q Delta(gamma))` has the weighted test in `O_P`. A
   place at infinity of the model's chart, an infinite order or a failed test gives no
   verdict, and the `"QBasis"` stage decides. `x/Sqrt[x^4 + 10 x^2 - 96 x - 71]` (two
   places at infinity) is decided there with the orders `{8, 4}`, in 0.1 s. In genus 0 every divisor of
   degree 0 is principal (Riemann-Roch), so `N_q = 1` with no order search and the
   `"PerFactor"` stage runs on the one-point model too: it is complete there and never
   builds the field of all residues (`1/((x - 2^(1/3)) Sqrt[x^2 + 1])`: a degree-6
   residue polynomial, past 300 s in the `"QBasis"` stage, 14 s now). The `"PerFactor"` stage takes one factor `q` of the residue polynomial
   at a time, over `Q(gamma)`. It tests the per-value divisor `Delta(gamma) - kappa P`
   once, at its only possible order. If every factor passes, its answer or certificate
   is final; otherwise it gives no verdict. The `"QBasis"` stage is complete. It groups
   the factors whose roots are tied by Q-linear relations, found by LLL on the
   numerical residues. A spurious relation only merges groups, and a group's
   certificate is rerun with all factors together. Then, for each Q-basis divisor
   `delta_j = A_j - B_j`:
   - it computes the only possible order `N_j` by reduction at two good primes, and
     unequal prime-to-pq parts are a `"NonTorsion"` certificate
   - it runs one weighted test at `N_j`, and failure is a `"NotPrincipal"` certificate.

   When the field of all residues is larger than the field of one residue, the stage
   first tries Trager's trace functionals over `Q(gamma)` (`"Stage" -> "Trace"`). Any
   Q-linear functional maps the Q-basis divisors to a torsion divisor when the
   integral is elementary, so one of infinite order is a `"NonTorsion"` certificate
   (`"Functional" -> "Trace"`), and no splitting field is needed. A group whose field
   may have degree above `"GroebnerFieldDegreeMax"` (default 720) is a `"Decline"`,
   `"Reason" -> "ResidueFieldTooLarge"`.
5. **Remainder.** It computes `r - Sum_j (beta_j/N_j) du_j/u_j` exactly. This is zero
   (`"Elementary"`) or a nonzero holomorphic differential (`"NonzeroRemainder"`).

The record keys:

| Key | Content |
|---|---|
| `"Curve"`, `"Model"` | `{Y^m == G}`; `<|"Type" -> "Cab", "Frame", "Variables", "Relation", "Weights", "WeightMatrix"|>`, or the `"OnePoint"` record of `Trager\`OnePointModel` |
| `"Residues"`, `"QBasis"` | all residues; a Q-basis `beta_j` of their span (also after the `"PerFactor"` stage, which never builds the field of all residues: computed for the record, `Missing["NotComputed"]` past `"GroebnerFieldDegreeMax"`) |
| `"Divisors"` | `{A_j, B_j}` as lists `{residue, multiplicity}` (`"PerFactor"`: `{{gamma, 1}}, {{Infinity, kappa}}`) |
| `"Ideals"`, `"Orders"` | the bases of `I(N_j A_j)`, `I(N_j B_j)`; the `N_j` |
| `"Bases"`, `"Weights"`, `"Degrees"` | the reduced basis of the tested ideal; its least pole order; its degree |
| `"Generators"`, `"LogPart"` | `u_j`; `Sum_j (beta_j/N_j) Log[u_j]` in `x` and the radical |
| `"AlgebraicPart"`, `"Remainder"`, `"Antiderivative"` | the Hermite part; the holomorphic remainder; the whole antiderivative (with the rational part) |
| `"Verdict"`, `"Certificate"` | `"Elementary"` / `"NotElementary"` / `"Decline"`; `{"Principal", ...}`, `{"NonTorsion", <|"Primes" -> {p, q}, "OrdersModP" -> {n_p, n_q}, ...|>}` (both primes and both reduction orders), `{"NotPrincipal", ...}`, `{"NonzeroRemainder", ...}`, `{"PoleAtInfinity", ...}` |
| `"Engine"`, `"Stage"`, `"Reason"` | `"GroebnerPerFactor"`, `"GroebnerQBasis"`, `"Hermite"`; the deciding stage; the reason of a decline |

The values use the fixed symbols `Trager\`Y`, `Trager\`z`, `Trager\`t` (residue-field
generator) and `Trager\`Z`. Two runs give the same record. The package loads itself on
the first call. Option `"Stages" -> {"QBasis"}` skips the per-factor stage.

The routines under their algorithm names:
- **`Trager\`ResidueDivisorIdeals[f, x]`** (or `[f, x, k]`) gives the Q-basis divisors
  as ideal pairs `{I(k A_j), I(k B_j)}`. The ideal of `e Delta(alpha)` is
  `<A^e, Y - Phi_e>`, with `Phi_e` the Hensel lift of `Y`.
- **`Trager\`WeightedOrder[m, G, x]`** gives the model and its weight matrix, or `None`.
- **`Trager\`PrincipalGenerator[gens, model]`** gives the criterion as
  `<|"Basis", "Generator", "Weight", "Degree", "Principal"|>`. The three-argument
  Hermite-form test `Trager\`PrincipalGenerator[F, B, I]` is unchanged.
- **`Trager\`GroebnerTorsionOrder[f, x]`** gives the two-prime order of each Q-basis
  divisor.

| Input | Result |
|---|---|
| `Trager\`GroebnerLogPart[Sqrt[x^3 + 1]/((x - 2) (x^2 - x + 1)), x, "Stages" -> {"QBasis"}]` | `"Orders" -> {3}`, `"Weights" -> {6}`, `"Degrees" -> {6}`, `"Generators" -> {(10 - 6 x + 12 x^2 + x^3 - 6 Y - 6 x Y)/(x - 2)^3}` (the order-3 divisor `2P`, `P = (2, 3)`, that the lexicographic search declined up to `k = 16`) |
| the odd part of `D[Log[(y - x - 2)^3/((y - 2 x + 1) (y - 3 x + 4)^2)], x]`, `y = Sqrt[x^3 - 2]` | `"PerFactor"` declines (residues `±1/2, ±1, ±3/2`, each per-value divisor of infinite order); `"QBasis"`: `beta = 1/2`, `N = 1`, `"Elementary"` |
| `Trager\`GroebnerLogPart[5/((x - 3) Sqrt[x^3 - 2]), x]` | `"NotElementary"`, `{"NonTorsion", <|"Primes" -> {7, 11}, ...|>}` |
| `Trager\`GroebnerLogPart[1/((x - 2) Sqrt[x^3 + 1]), x]` | `"NotElementary"`, `{"NonzeroRemainder", ...}` (torsion, `N = 6`, nonzero holomorphic remainder) |
| `Trager\`GroebnerLogPart[Sqrt[x^2 + 1]/(x^4 + 1), x]` | `"Elementary"` on the one-point model at `y/x -> 1` (Kauers' Example 2; genus 0, `O_P = Q[u1]`, `u1 = (x + y)/2`), `"Orders" -> {1, 1}` |
| `Trager\`GroebnerLogPart[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x]` | `"Elementary"`, `"Orders" -> {8}`, `"Weights" -> {8}`, `"Degrees" -> {8}` (one-point model at `(-1, 6)` after the ordinary point `0` is moved to infinity; semigroup `<2, 3>`) |
| `Trager\`GroebnerLogPart[(3 x - 3 (1 + x^3)^(1/3))/(2 (1 + x^3)^(2/3)), x]` | `"Elementary"`, two `"Components"` (the `y` part on the C_ab model at the branch point `-1`, the `y^2` part on a one-point model) |

**Several components and other radicals.** An integrand `Sum_i c_i(x) yh^i` with
several nonzero `c_i` is decided one component at a time: the integral is elementary
iff the integral of each component is (over `Q(zeta)` the components are the
eigencomponents of `yh -> zeta yh`, and an elementary integral projects onto an
elementary integral of each; Liouville's theorem does not depend on the constant
field). The record then has `"Components"` (one record each) and the summed
`"Antiderivative"`; a certificate is `{"Component", <|"Component" -> i, "Certificate" -> ...|>}`.
Nested radicals go through `Unnest` (`x = phi(u)` rational; an antiderivative maps
back, and is verified; a certificate transfers when the field is the same) and
several radicands through the Kummer split (each Kummer piece through one radical
a piece alone in its class that is not elementary certifies `f`), as in Trager's
pipeline; the record has `"Reduction"` (`{"Unnest", u -> ...}` or `"Kummer"`).
**Algebraic constants (Galois descent).** An integrand over a number field
`K = Q(constants)` is reduced to integrands over Q, and the record has
`"Reduction" -> {"ConstantField", <|"Basis" -> {e_j}, "Substitution" -> x -> lambda u + mu|>}`:
1. When a radicand `b(x)` has coefficients outside Q, an affine change
   `x = lambda u + mu` with `b(lambda u + mu) = kappa b~(u)`, `b~` over Q, for every
   radicand: `mu` the translation killing the subleading coefficient (or 0) and
   `lambda` a root of a coefficient ratio, a translation alone and a real root first
   (`x - 2^(1/3) = u`; `x^3 + Sqrt[2] = Sqrt[2] (u^3 + 1)` at `x = 2^(1/6) u`). Then
   `b^q = (kappa^(1/n))^(q n) (b~^(1/n))^(q n)` as algebraic functions, and the answer
   maps back with `b~^(1/n) = b^(1/n)/kappa^(1/n)`.
2. The integrand `g = Sum_j e_j g_j`, `e_j` the tower basis of the field of its
   coefficients and `g_j` over Q (the denominator made free of the primitive element
   by its adjugate; the split is checked numerically).
3. `Integral g` is elementary iff every `Integral g_j` is: an automorphism `sigma` of
   `Qbar` fixes the `g_j`, so an elementary `g` makes every `sigma(g) = Sum_j sigma(e_j) g_j`
   elementary, and the matrix `(sigma(e_j))` is invertible. Each `g_j` is decided over
   Q; a certificate for one is `{"Component", ...}` for `f`; the antiderivatives
   combine and the sum is verified by `PossibleZeroQ`.

**Rational integrands** are the genus-0 case: Hermite reduction and Czichowski's
Groebner basis of `(D, A - t D')` for the logarithmic part
(`Integrate\`CzichowskiLogPart`), `"Engine" -> "Czichowski"`, `"Stage" -> "Rational"`
(with algebraic constants after the descent above). A component `c(x) yh^i` whose
radical is rational up to a locally constant `rho` (`Sqrt[x^2 (x^3 + 1)] Sqrt[x^3 + 1]/x`)
is `rho` times a rational integral.

Still declined, with the reason in `"Reason"`: `"ConstantField"` when no affine
change of `x` with a constant twist moves the curve to Q (`y^2 = x^3 - Sqrt[1 + Sqrt[2]] x + 1`,
whose j-invariant is not rational; a model over the number field would be needed),
or a nested radical with constants in the outer radicand; `"Compositum"` (a Kummer
class with several monomials: a general plane curve) and `"NestedRadicals"` (Unnest
does not flatten it), both because the residue ideals `<A^e, Y - Phi_e>` assume `Y`
is a radical (Trager's multiplication-matrix ideals of a general plane curve are not
connected to the one-point models); `"ResidueFieldTooLarge"`; and `"Integrand"`
(not algebraic, `Sqrt[x]^Sqrt[2]`). Time-outs are one-point models of genus 4 to 12
(`K = 3g + 1` Riemann-Roch spaces) and residue polynomials whose splitting field the
`"QBasis"` stage must build on a curve of genus 1.

### Trager`OnePointModel

**`Trager\`OnePointModel[y^m == G, {x, y}]`** (unreleased) is a one-point model of the
curve `y^m = G(x)` (`G` over Q, `y^m - G` absolutely irreducible and reduced): the
ring `O_P` of the functions whose only poles are at one rational place `P`, presented
so that the weighted-order criterion of `Trager\`GroebnerLogPart` applies. A C_ab
curve is its own model (`"Type" -> "Cab"`). Any other curve:

1. **The place.** A rational place at infinity when `m | deg G` and `lc(G)` is an
   `m`-th power (in `z = 1/x`, `y1 = y/x^(deg G/m)` the ordinary point `(0, lc^(1/m))`),
   else the first rational ordinary point `(a, y0)`, `G(a) = y0^m != 0`, among the
   rationals of height up to `tragerOption["OnePointPlaceSearch"]` (24), else a
   rational root `a` of `G` of multiplicity `r` prime to `m` (one totally ramified
   place: `x - a = c t^m`, `Y = t^r W(t)`, `L(K P)` from the ideal `P^(-K)`). Inside
   `Trager\`GroebnerLogPart` the ordinary point avoids the residue places when it can
   otherwise `P` may be one of them, and the criterion decides the part of each
   divisor off `P` (`delta' - (deg delta') P`, whatever `deg delta'`). A residue place
   over the same `x` as such a `P` is a decline (`"PlaceConflict"`; the record's `"Reason"` reads `"Decline"`).
2. **Riemann-Roch.** `L(K P)`, `K = 3 g + 1`, is the part regular at infinity of the
   fractional ideal `(x - a)^(-K) <(x - a)^K, H_K>` (`H_K = (Y^m - Phi^m)/(Y - Phi)`,
   `Phi` the Hensel lift of `y0`), from the integral basis normalised at infinity. Its
   dimension `K + 1 - g` is asserted.
3. **The semigroup.** Row reduction of the Laurent pole parts at `P` gives one
   function of each pole order that is a non-gap; the `g` gaps are asserted. The
   minimal generators `n_1 < ... < n_s` (all `<= 3g`) give `u_i -> phi_i`, constant
   term 0 at `P`, scaled to a primitive integral numerator over a primitive
   denominator (`x + y`, not `(x + y)/2`).
4. **Miura's relations.** The order is the weight `w(u_i) = n_i`, ties broken by the
   exponent of `u_s`, then `u_(s-1)`, ..., `u_2`. The least monomial of each weight is
   standard; each minimal non-standard monomial `mu` has the relation
   `mu = Sum c_s sigma_s + c_0` read off the Laurent expansions (what is left in
   `L(0)` is the value at `P`), verified on the curve. These are the reduced Groebner
   basis of the kernel of `Q[u] -> O_P` (asserted: its leading monomials are exactly
   the non-standard ones), and standard monomials have distinct pole orders.

The record: `"Type" -> "OnePoint"`, `"Curve"`, `"Place"`, `"PlaceDegree"` (1),
`"Genus"`, `"Semigroup"`, `"Gaps"`, `"Conductor"`, `"Variables"` (`Trager\`u1`, ...),
`"Functions"`, `"Weights"`, `"Relations"`, `"WeightMatrix"`, `"StandardMonomials"`.
Option `"Place"` chooses the place: `Infinity` or `{Infinity, c}` (`y/x^(deg G/m) -> c`),
`{a, b}` (an ordinary point) or `{a, 0}` (a rational branch point of multiplicity prime
to `m`: the C_ab model of `x = a + 1/z`, `y = Y/z^k` when that curve is C_ab, as
`Trager\`GroebnerLogPart` frames it, with `"Chart"`). A curve with no rational place
found is a Decline record, `"NoRationalPlace"`: the
construction over `K(P)`, `deg P > 1`, with the descent of the generator, is not
implemented. Inside the decision, a residue ideal reaches `O_P` as the kernel of
`O_P -> F[x]/(M)`, `u_i -> phi_i(x, Phi) mod M` (`<M, Y - Phi>` the ideal of the
divisor off `P` and off the branch points), computed by the Buchberger-Moeller
algorithm, and the ideal quotient `(g a : b)` the same way.

| Input | Result |
|---|---|
| `Trager\`OnePointModel[y^3 == 1 + x^3, {x, y}]` | `"Place" -> {x -> Infinity, y/x -> 1}`, genus 1, `"Semigroup" -> {2, 3}`, `"Functions" -> {u1 -> x^2 + x y + y^2, u2 -> -1 + x^3 + x^2 y + x y^2}`, `"Relations" -> {7/3 - u1^3/3 + 3 u2 + u2^2}` |
| `Trager\`OnePointModel[y^3 == 1 + x^3, {x, y}, "Place" -> {-1, 0}]` | the C_ab model at the branch place: `"Chart" -> {z -> 1/(1 + x), Y -> y/(1 + x)}`, `"Relation" -> Y^3 - 3 z^2 + 3 z - 1`, `"Weights" -> {3, 2}` |
| `Trager\`OnePointModel[y^2 == x^2 + 1, {x, y}]` | genus 0, `"Semigroup" -> {1}`, `"Functions" -> {u1 -> x + y}`, `"Relations" -> {}` (the place `infinity_+`; `"Place" -> {Infinity, -1}` gives `u1 -> x - y`) |
| `Trager\`OnePointModel[y^2 == x^6 + x + 1, {x, y}]` | `"Place" -> {x -> Infinity, y/x^3 -> 1}`, genus 2, `"Semigroup" -> {3, 4, 5}`, four relations |
| `Trager\`OnePointModel[y^2 == -x^2 - 1, {x, y}]` | `"Decline"`, `"NoRationalPlace"` |

Tests: `tests/test_groebner_logpart.c`.

**Tracing the algorithm: `Trager`$VerboseLevel` (unreleased: Trager verbose).** Setting
`Trager`$VerboseLevel` prints the run of Trager's algorithm, stage by stage, as
`Method -> "Trager"`, `"TragerKauers"` or the Automatic cascade's Trager stages run it,
so that the run can be followed as in Trager's thesis.

- `False` or `0` (the default): nothing is printed. Every trace site holds its arguments
  (`tragerVerbose`, `HoldRest`), so nothing is computed either. On a battery of 30 Trager
  integrands the total CPU time is the same before and after the wiring, within noise.
- `True` or `1`: one header per stage with its key results, indented by the descent depth
  (nested `TragerIntegrate` calls, Kummer pieces, unnested images, constant splits), with
  the CPU seconds since the previous line. The stages are: the route (`xPowerReduce`,
  `KummerSplit`, `Unnest` with its change of variable, the general engine, the parameter
  and constant-field routes), the canonical form, each component's curve `Y^m = G` with its
  genus and `curveBasis` `{d, s, delta}`, `regularAtInfinityQ` and `shiftCurve`,
  `hermiteReduce`, `componentResiduePolynomial` (R(Z) and its factors), the choice of
  log-part construction, each divisor with its torsion order (genus 0: principal
  otherwise the two good primes, the orders modulo each, the order N) and its generator,
  Kauers' ideal `J_q` and its least principal power, the exact verification, the
  back-substitutions (unshift, Kummer back, Unnest back), every presentation pass with
  what it kept (`realForm`, `collectLogArgs`, `presentLogs`, `PresentRootSums` with the
  continuity repair), and the answer with the total CPU time. A value longer than 240
  characters is cut to its first 200 and its leaf count.
- `2`: also the intermediate objects, every value in full: the factors of `G`, the divisor
  ideals (Hermite form and denominator) and their generators, the divisor specs, every good
  prime tried and the baby-step giant-step search modulo each, failed parameter
  specialisations, the integral basis of the general record, the sub-steps of `presentLogs`,
  the real jumps of the ArcTans before and after the continuity repair, and every
  `PossibleZeroQ[D[F, x] - f]` check with the leaf count of `F`.
- A failure is printed where it is thrown: its class (`NonElementary`, `Decline`,
  `Incomplete`, `Unimplemented`, `Internal`), its reason (for `NonElementary`, the
  certificate) and the stage after which it was thrown.

The output is `Print` on stdout, an opt-in diagnostic rather than a message, so `Quiet`
does not silence it. The answer is the same at every level. The general-curve engine
traces the same way: `Block[{Trager`$GeneralCurves = True, Trager`$VerboseLevel = True},
Trager`Private`tragerIntegrateGeneralSurface[f, x, "Trager"]]` prints the radical atoms,
the primitive element theta and the curve F(x, y), then the general record (genus, delta,
E, the shift), the Hermite reduction, the residue norm and R(Z), and the log part.

An excerpt of the level-1 trace of
`Integrate[Sqrt[4 - (x - 1) (Sqrt[x^2 + 4] - x)]/Sqrt[x^2 + 3], x, Method -> "Trager"]`
(`w`, `z`, `Y`, `Z` are the run's fresh symbols):

### Tracing the integration methods: `$VerboseLevel` (unreleased: method verbose levels)

Four more methods trace their runs the way `Trager`$VerboseLevel` does, each under its own
symbol in its package's context:

| Symbol | Method |
|---|---|
| `Bertrand`$VerboseLevel` | `Method -> "Bertrand"` and the cascade's Bertrand stage |
| `GeneralisedGoursat`$VerboseLevel` | `Method -> "GeneralisedGoursat"` and its cascade stage |
| `GeneralisedGunther`$VerboseLevel` | `Method -> "GeneralisedGunther"` and its cascade stage |
| `LaurentReduction`$VerboseLevel` | `Method -> "LaurentPolynomialReduction"` |
| `ParallelMixed`$VerboseLevel` | `Method -> "ParallelMixedTower"`, its cascade stage and the special-function stage |

All five share Trager's semantics. They also share its code:
`src/internal/algebraic/MethodVerbose.m` (package `MethodVerbose``) holds the printing,
nesting, clock and elision. Each method keeps a few `HoldRest` wrappers that pass the
method's name and the value of its level symbol. Trager's own helpers (`tragerVerbose`,
`tragerVerboseNest`, ...) are now wrappers on the same functions, under their old names.

- **Levels.**
  - `False` or `0` (the default): nothing is printed. Every trace site holds its arguments,
    so nothing is computed either. The off cost of a site is two comparisons:
    `v =!= False`, and no enclosing traced run.
  - `True` or `1`: one header per stage with its key results and the CPU seconds since the
    previous line, indented by depth.
  - `2`: also the intermediate objects. GeneralisedGoursat and GeneralisedGunther then print
    every internal `stage[...]` with its value and leaf count.
- **Elision.** Below level 2, a value longer than 240 characters is cut to its first 200
  characters and its leaf count. A package's private symbols print without their context:
  `x$67`, not ``GeneralisedGoursat`Private`x$67``.
- **Failures.** A decline or a certificate prints its class, its reason and the stage it
  came after.
- **Total.** The outermost level ends with the value returned and the total CPU seconds.
- **Output.** Output is `Print`, so `Quiet` does not silence it. The answer is the same at
  every level.

**Nesting.** While a traced method runs, its level is inherited by every method it calls
(`MethodVerbose`$TraceActive`). So another method's machinery prints its sub-stages under
the caller's, indented one level more and printed once, without that method's flag:

- Trager's presentation pipeline under `GuntherPresent`.
- Trager's verification of a Bertrand candidate.
- A Trager descent called from ParallelMixedTower's Kummer pieces.

Bertrand runs on Trager's machinery: `canonicalForm`, `realForm`, and the failure protocol
`throwDecline` / `throwNonElementary`. So `Trager`$VerboseLevel` used to trace it in the
cascade. Bertrand's entry (`btDescent`) now turns Trager's flag off for the run, and
Bertrand is traced only by `Bertrand`$VerboseLevel`. Trager's flag still traces nothing of a
GeneralisedGunther run: Trager's presentation pipeline traces itself only inside a traced
run.

**GeneralisedGoursat.** The run prints, in order:

- The classification: Sqrt / Cbrt / Qrt, the radicand, the eigencomponents.
- For each component, its Hermite reduction.
- The symmetry reduction:
  - for a square root, Goursat's involutions as Moebius maps `S(t)`, each with its conic
    descent `X(t)`, the uniformiser and the reduced rational integrand
  - the order-3 substitution when j = 0
  - for a cube root, the Hessian-root uniformisers
  - for a fourth root, the binomial uniformisers.
- The residual's Hermite reduction and its kind (zero, second kind: a certificate, or third
  kind), and the second level.
- The chain-rule verification of the deferred answer (`Verify.m`).
- The rational integrals (`RatInt.m`) and the map back to `x`.
- Under `GoursatPresent`, the presentation candidates with their leaf counts, which ones
  verify, and the continuity repair.

The answered case below is `Integrate[(t^2 - 1)/((t^2 + 1) Sqrt[t^4 + 1]), t, Method -> "GeneralisedGoursat"]`
at level 1 (excerpt):

`1/Sqrt[t^3 - 1]` prints `kind = second-kind (not exact, no residues: a certificate of
non-elementarity)`. `1/Sqrt[t^5 + 1]` prints `Decline thrown`, `reason = unsupported
radicand` and the stage it came after.

**GeneralisedGunther.** The run prints, in order:

- The field (`Field.m`): the radical, the base field (Q, Q(params) or Q(theta)) and the
  eigencomponents.
- For each twist j: the polynomial radicand, the Hermite step, a Moebius map for a pole at
  infinity, and the residue polynomial's factors with their degrees.
- For each fibre, the integer N:
  - for n >= 3, the Riemann-Hurwitz bound with its terms
  - for n = 2, the good primes, the orders `N_p` and the valuation test of Corollary 6.6.
- The Padé reconstruction of `u = A/(B y^j)` that succeeded (level 2 adds each N that did
  not).
- The remainder, the answer construction and the verification.
- Under `GuntherPresent`, the passes of Trager's pipeline, indented, then the kept form.

The answered case below is `Integrate[(x - 1)/((x + 2) Sqrt[x^3 - 1]), x, Method -> "GeneralisedGunther"]`
at level 1 (excerpt):

A decline prints the class and the reason of the throw. For example, `1/Sqrt[x^3 + 1]`
prints `No (not a reduced sum of pullbacks) thrown`, `reason = holomorphic remainder is
non-zero`.

**Bertrand.** The run prints, in order:

- The hyperelliptic model (`Model.m`): `f`, the genus, `w`. For an even degree it also
  prints the Weierstrass point moved to infinity and the odd model.
- The Hermite reduction `U`, `P`, `Q`.
- The log part. Either:
  - the per-orbit construction (each orbit's field and order), with the trace certificate
    or
  - the Q-basis construction: `R(Z)`, the residue field, the residues and their Q-basis,
    and the basis divisors in Mumford representation `{A, B}`.
- Torsion by Cantor arithmetic: the good primes and the Weil bounds, then for each divisor
  the order at the first prime and the candidate order at the second.
- Each generator `u + v w`.
- The residual check.
- The candidates with their leaf counts, and their verification (Trager's check, indented
  under Bertrand).
- The continuity repair.

The non-elementary case below is `Integrate[1/((x - 2) Sqrt[x^3 + 1]), x, Method -> "Bertrand"]`
at level 1 (excerpt):

**ParallelMixedTower.** The run prints, in order:

- The pre-passes: `u = x^k`, a kernel substitution, the Kummer split.
- The mixed tower built: its transcendental generators with their derivatives, the
  algebraic generator `y^m = q`, and its height. The integrand is shown as a pair on the
  tower.
- Then, one level deeper, each solve on a tower:
  - the rung of the retry ladder
  - the analysis: determined logarithms, RootSum logands, special logands, units and
    S'-units
  - the ansatz: the denominator, the degree bounds and whether they are proved, the special
    exponents, the candidate logarithms and special logands, and the unknown count
  - the linear system: its size, the route, the solve CPU seconds, and whether it was
    solved
  - the solution
  - the real form of the logarithmic part.
- The verification, with the branch unit `u` such that `D[F] = u f`.
- For a certificate, its confirmation by an independent decider.
- A decline or certificate, with its reason. A Liouville certificate names the non-constant
  residue and its prime.

The answered case below is `Integrate[Sqrt[x + Sqrt[x]], x, Method -> "ParallelMixedTower"]`
at level 1 (excerpt):

The other cases print as follows:

- `E^x/x` prints `NonElementary returned`, `reason = the residue ... at the prime x is not a
  constant`, and then `certificate stands`.
- A tower that cannot be built prints `Decline returned`, `reason = tower construction
  failed`.

The `"Verbose" -> True` option of `ParallelMixed`ParallelIntegrateMixed` is unchanged. It is
the separate, SymPy-comparable trace of the research code.

Tests: `bertrand_verbose_tests`, `goursat_verbose_tests`,
`integrate_gunther_verbose_tests` and `parallelmixedtower_verbose_tests` (integrate-family).
Each checks four things:

- nothing is printed when the trace is off, including under Trager's flag
- the stage headers of answered, certified and declined cases
- the level-2 objects
- the answers are the same at levels 0, 1 and 2.

### Integrate`Bertrand

`Integrate[f, x, Method -> "Bertrand"]` (and `Integrate\`Bertrand[f, x]`, which
returns the failure lists instead of leaving the call unevaluated) integrates a
rational function of `x` and one square root `Sqrt[b(x)]`, `b` in Q(x), by
Bertrand's algorithm (L. Bertrand, *On the implementation of a new algorithm for
the computation of hyperelliptic integrals*, ISSAC '94). It is Risch-Trager
specialised to the hyperelliptic curve `y^2 = f(x)`, with the Jacobian handled in
Cantor's Mumford representation `[a, b]` (polynomial gcds instead of Trager's
matrices of polynomials). Source: `src/internal/bertrand/` (8 files, `bt`-prefixed,
on Trager's field layer). Decision predicate: `Bertrand\`ElementaryIntegralQ[f, x]`.

**Scope.** One square root over Q(x) whose squarefree part `f` has degree >= 3
(genus >= 1). Out of scope, it declines (`{"failed", reason}`) and the cascade
moves on to Trager: genus 0, other radicals, several radicands, symbolic
parameters, algebraic or complex constants.

**Nested radicals (v0.6984).** A nested radical (`Sqrt[x^3 + Sqrt[x]]`,
`Sqrt[1 + (1 + x^2)^(5/2)]`) first goes through Trager's unnesting pre-pass
(`src/internal/algebraic/Unnest.m`): exact rational changes of variable
`x = phi(u)` (the Moebius flattening, the Euler parametrisation of a conic) turn it
into flat radicals in `u`. When the image is again one square root of genus >= 1,
Bertrand integrates it, the answer is mapped back through the literal generators
and returned only when `PossibleZeroQ[D[F, x] - f]` confirms it. A certificate for
the image is reported (`"after unnesting the radicals: ..."`) only when the change
of variable keeps the integrand's field, as in Trager. An image of genus 0, or a
nesting the pre-pass cannot flatten, is a decline. In the Automatic cascade the early
Bertrand stage ("08a") still excludes nested radicals. They reach Bertrand at the
nested-radical stage "16a", before Trager (v0.6985, below).

**Algorithm.**
1. *Model.* `integrand = A + B w`, `w^2 = f` squarefree (`w = Y/s` for `Y^2 = s^2 f`).
   `A` is integrated as a rational function. Degree `2g + 1` is Bertrand's setting
   (one place at infinity). For degree `2g + 2`, a root `a` of `f` goes to infinity
   (`x = a + 1/t`, `w = W/t^(g+1)`): a rational root when there is one, otherwise a
   root `theta` of the lowest-degree irreducible factor, and the rest of the
   pipeline runs over Q(theta).
2. *Hermite reduction*, specialised: one extended gcd per squarefree layer of the
   denominator, branch places included (`d(C w / V^k)`). Then the place at infinity
   is reduced with `d(x^k w)`. A leftover of degree `g .. 2g - 1` is a pole of order
   `>= 2` at infinity, a second-kind certificate.
3. *Residues* `R(z) = S(z^2)`, with `S(W) = Res_x(W Q'^2 f - P^2, Q)`. The residue
   field and the integer Q-basis come from Trager's `residueField` and `qBasis`; over
   Q(theta), the absolute field of the norm is used. The residues come in pairs
   `+-r`, and the places of `-r` are the conjugates of those of `r`. So each basis
   divisor is `D_i = E_i - sigma(E_i)`, with `E_i` effective and semi-reduced, built
   by Hensel lifting and CRT. No reduction is needed in characteristic 0.
4. *Torsion order* of each `E_i`, by Cantor's composition and reduction over
   GF(p).
   - The order `o1` at the smallest good prime comes from baby-step giant-step with
     a geometrically grown bound, `O(Sqrt[order])`, capped by the Weil bound.
   - Reduction is injective on torsion at an unramified `p > 2`, so a torsion
     divisor has order `o1 p1^a`, for the least `a` with `(o1 p1^a) E = 0` at `p2`.
     If no `a` up to `log_p1` of the Weil bound works, that is a certificate.
   - The candidate must also vanish at 3 further screening primes. One that does not
     is refuted, which is also a certificate. This stops a coincidental candidate
     from reaching the characteristic-0 generator, whose cost grows with `n`.
   - The paper's two-order comparison is `btCombineOrders`, corrected: the paper
     strips the wrong prime from each order.
   - When the field of all residues is large (the product of the factorials of the
     factor degrees of `R` exceeds 8, Trager's rule), Trager's per-orbit
     construction runs first, over `Q(alpha)` for each irreducible factor `q` of `R`.
     It gives `RootSum[q, alpha |-> alpha/n Log[(u + v w)/(u - v w)]]`, halved for an
     even `q`.
   - An orbit divisor of infinite order is not a certificate by itself. Trager's
     trace certificate is tried next, over the field of one residue. The complete
     Q-basis construction is the fallback.
5. *Generator.* `n E_i` is principal iff one extended Euclidean algorithm on
   `(A^n, B_n)`, with `B_n` the square root of `f` mod `A^n`, stops at a remainder of
   degree `<= n deg A / 2` whose cofactor gives `u + v w` with `u^2 - f v^2 = c A^n`.
   The degree bounds force the stopping index, so failure proves `n E_i`
   non-principal. This replaces the paper's `NTimesDivi`, which carries the
   function through `n` Cantor steps. The log term is
   `beta_i/n Log[(u + v w)/(u - v w)]`, or `2 beta_i/n Log[u + v w]` when the norm is
   constant.
6. *Verification.* The remainder minus the log part must be exactly 0 over the
   residue field. When the construction is right this residual is `T/w` with
   `deg T <= g - 1`, so it is tested at `g + 1` integer points, and a nonzero value
   is confirmed by the full normal form. Otherwise it is a holomorphic differential `T/w`,
   `deg T <= g - 1`, which is a certificate; any other shape is an internal error.
   The assembled answer is presented as the smaller of the two equivalent log forms
   (ratio, or `2 c Log[u + v w] - c Log[norm]`), with Trager's `realForm` for
   complex residues. It is checked with `PossibleZeroQ[D[F, x] - f]` before it is
   returned. An answer with an `ArcTan` then goes through the continuity repair the
   radical engine, GeneralisedGoursat and GeneralisedGunther share
   (`RootSumPresent\`PresentContinuous`, 4 CPU s, `btOption["RepairTime"]`): the
   real form of a conjugate log pair, `ArcTan[x Sqrt[1 + x^3]/(x - 1)]`, jumped by
   `Pi` at `x = 1` where the integrand is smooth, and is now
   `ArcTan[(1 - x - x Sqrt[1 + x^3])/(1 - x + x Sqrt[1 + x^3])]`, verified again
   (adversarial fixes B, unreleased). An answer that keeps a `RootSum` (an orbit term
   over a complex residue field) goes through `RootSumPresent\`PresentRootSums`
   instead (`btOption["RootSumTime"]`, 10 CPU s): its small `RootSum`s written as
   real terms and repaired. In the cascade each pass gets at most what is left of
   `$BertrandCascadeBudget`, and an answer that `RootSumPresent\`RealJumps` still sees jump
   (an `ArcTan`, or `c Log[a]` with `c` not real crossing the cut of `Log`) is declined, so the
   later stages answer; `Method -> "Bertrand"` keeps it.

**Generator budget** (v0.7397). One generator of `n E` (the Hensel lift and the half-gcd of
degree `n deg A`) has at most `btOption["GeneratorTime"]` (30) CPU seconds; past them the
run declines with the multiple and the degree of the field. Appendix A.1,
`(39 x^2 + 9 x - 1)/Sqrt[x^6 + 4 x^4 + 10 x^3 + 4 x^2 - 4 x + 1]`, has no rational
Weierstrass point: its model is over a field of degree 6, and `78 E` there gives
`{"failed", "the generator of 78 E over a field of degree 6 was not built within 30 CPU
seconds ..."}` in 30 s, where it did not return in minutes. With `"Cascade"` it declines at
once (`no rational Weierstrass point`), and the Trager stage answers.

**Examples** (the paper's Sec 3):

| input | output |
|---|---|
| `Integrate[(5x^9-5x^6+9x^5-5x^4-x^2+1)/((x^5-x^2+x-1) Sqrt[x^5+x-1]), x, Method -> "Bertrand"]` | `2 Sqrt[-1 + x + x^5] + Log[(x - Sqrt[-1 + x + x^5])/(x + Sqrt[-1 + x + x^5])]` |
| `Integrate[(2+21x^5+12x^2+5x^4+2x-3x^3)/(2 x Sqrt[x^3+1]), x, Method -> "Bertrand"]` | `(-1 + x + 3 x^2) Sqrt[1 + x^3] - 1/3 Log[x^3] + 2/3 Log[1 - Sqrt[1 + x^3]]` |
| `Integrate[1/((x^2+1) Sqrt[x^5-x-1]), x, Method -> "Bertrand"]` | unevaluated, `Integrate::nonelem` (orders 5 mod 3 and 71 mod 5) |
| `Integrate[(x^2-1)/((x^2+1) Sqrt[x^4+1]), x, Method -> "Bertrand"]` | `-ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]` (a root over Q(theta)) |
| `Integrate[x/Sqrt[x^4-1], x, Method -> "Bertrand"]` | `1/2 Log[x^2 + Sqrt[-1 + x^4]]` (a rational root) |
| `Integrate[1/(2 Sqrt[x^2+10x-96 Sqrt[x]-71]), x, Method -> "Bertrand"]` | `1/8 Log[10001 + 3124 x - 1408 x^(3/2) + ... + Sqrt[-71 - 96 Sqrt[x] + 10 x + x^2] (781 - 528 Sqrt[x] + ...)]` (nested, unnested by `x = u^2`) |
| `Integrate[1/Sqrt[x^3+Sqrt[x]], x, Method -> "Bertrand"]` | unevaluated, `Integrate::nonelem` (first kind after unnesting) |

The genus-9 example of the paper's Sec 3.3 takes 0.11 s (Trager 0.38 s; the paper
reports 20 s for its Maple implementation and 4350 s for Maple's Trager). Benchmark
269 (`benchmarks/269-hyperelliptic-bertrand/`) compares it with Trager and
GeneralisedGoursat on one corpus.

### Bertrand`BertrandData

`Bertrand\`BertrandData[f, x]` runs the stages of Bertrand's algorithm on `f` and
returns their results as an Association instead of an antiderivative
(`src/internal/bertrand/Data.m`). Keys, each present only when its stage ran:

| Key | Value |
|-----|-------|
| `"Genus"`, `"Curve"`, `"w"` | genus, the squarefree radicand `f` (`w^2 = f`), `w` in the integrand's radical |
| `"RationalPart"`, `"B"` | integrand = `RationalPart + B w` |
| `"OddModel"`, `"ModelVariable"` | `F(t)` of the odd model `W^2 = F(t)` and `t` (`f` and `x` for odd degree) |
| `"WeierstrassPoint"`, `"Transformation"`, `"WeierstrassPolynomial"` | the root `a` moved to infinity and `x -> a + 1/t` (`Infinity`, `None` for odd degree); the irreducible factor `a` is a root of, when `a` is not rational |
| `"Hermite"` | `{U, P, Q}`: `B w dx = d(U w) + P/(Q w) dx` on the model |
| `"ResiduePolynomial"`, `"ResidueField"`, `"Residues"`, `"QBasis"` | `R(Z)`, `"Q"` or the field's minimal polynomial, the residues, their Q-basis |
| `"Divisors"` | the basis divisors `E_i` in Mumford form `{A, B}` |
| `"GoodPrimes"`, `"OrdersModP"`, `"CandidateOrders"` | the good primes, `<|p -> order of E_i mod p|>` per divisor, the only possible order `n_i` (`Infinity`: none, or refuted at a further prime) |
| `"Generators"`, `"LogCoefficients"` | `{u, v}` with `u + v w` of divisor `n_i E_i` (`None` when not principal), and `beta_i/n_i` |
| `"Verdict"`, `"Reason"` | `"Elementary"`, `"NonElementary"`, `"Declined"` or `"Failed"`, with the reason |

Two differences from the integrator: the log part is always the Q-basis
construction (no per-orbit construction first), and the order of each `E_i` is
computed at every good prime. Field elements are explicit algebraic numbers, and no
symbol of a `Private` context appears (`t` and `Z` are minted by `Unique` in the
caller's context).

Tests: `tests/test_bertrand_data.c`.

### Integrate`Bronstein

`Integrate[f, x, Method -> "Bronstein"]` (and `Integrate\`Bronstein[f, x]`)
integrates an elementary function built from rational operations, logarithms,
exponentials and ONE radical `y = P^(1/n)`, where the radicand `P` involves the top
transcendental monomial θ of the tower. Examples are `Sqrt[x + Log[x]]`,
`(x + E^x)^(1/3)` and `Log[1 + E^x]^(1/3)`. This is M. Bronstein, *Integration of
elementary functions*, J. Symbolic Computation 9 (1990) 117–173, Part 2,
restricted to n-th roots. The design is in `src/internal/bronstein/BRONSTEIN_PLAN.md`.

**Hand-offs.** Other integrands are routed elsewhere:
- one without a radical goes to `Integrate\`RischTranscendental`
- one without a Log/Exp kernel goes to `Method -> "Trager"`
- one whose radicand is a Möbius function of x is changed to the variable
  `u = P^(1/n)`, which removes the radical.

All of these are verified like the main path.

**Tangents as hypertangent monomials (v0.6929).** An integrand whose trigonometric content
is `Tan`/`Cot` of one argument and/or `Tanh`/`Coth` of one argument (even powers of
`Sec`, `Cos`, `Csc`, `Sin`, `Sech`, `Cosh` are first written through them) is integrated
with `t = Tan[u]` (`D t = u' (1 + t^2)`) or `t = Tanh[u]` (`D t = u' (1 - t^2)`) as a
monomial of the tower, before any `TrigToExp` (`src/internal/bronstein/Hypertangent.m`):
- radical-free: `Integrate\`RischTranscendental` on the native integrand (its C
  hypertangent tower, Bronstein §5.10), certificate from `Risch\`ElementaryIntegralQ`
- a radical `y^n = b(x)` below the tangent (Shape B): the component method over the
  hypertangent θ — Hermite at the normal places and Rothstein–Trager over `Q(x)(y)`
  (derivation-generic), the *reduced* part at the special places (one Risch DE
  `D b + (s - m λ(α)) b = w` per pole order, over `k(i)` at `t = I` for `Tan`, at `t = ±1`
  for `Tanh`), and the *polynomial* part (coefficients by division above degree 1, the
  `t^1` equation a consistency condition, `t^0` one level down)
- one tangent kernel and nothing else of x (`Sqrt[Tan[x]]`, `Tanh[x]^(1/3)`): the
  substitution `t = Tan[u]`, the algebraic integral in t, back-substituted.

The answer is in `Tan`/`Tanh`/`Log`/`ArcTan` and verified by `PossibleZeroQ[D[F, x] - f]`.

**The rest of the tangent cases (v0.6932).** Before the tower, identities keep it a tower
of monomials (the structure theorem): `Tan[n w]` beside `Tan[w]` is written as a rational
function of `Tan[w]` (`Tan[x] Tan[2 x]`, `Tan[x/2] Tan[x]`, `Tanh[x] Tanh[3 x]`); `Tanh[v]`
whose `E^(2 v)` depends on the exponentials and logarithms of f (`Tanh[x] E^x`,
`Tanh[Log[x]]`) becomes `(E^(2 v) - 1)/(E^(2 v) + 1)`, while an independent one
(`Tanh[x] E^(x^2)`) stays a monomial; sines and cosines of even total degree go through
the tangent (`Sin[x] Cos[x] -> Tan[x]/(1 + Tan[x]^2)`); a complex constant is split off,
`f = A + I B` with `A`, `B` over the real field, elementary iff both are (complex
conjugation is an automorphism commuting with `D`), so a certificate for either part is
one for f. Then:
- Shape A with the tangent θ in the radicand and more of x (`D[x Sqrt[Tan[x]], x]`,
  `D[Sqrt[x + Tan[x]], x]`): the algebraic part natively, `D b + s b = c` over `k(θ)` by
  `Risch\`RischDECertified` with the tangent at the top of its tower (`s` has θ-degree 1
  when θ divides the radicand: its NoCancel3 / `PolyRischDECancelTan` case)
- several tangents in Shape B (`Sqrt[x] Tan[x] Tanh[x]`, a tangent below a `Log`/`Exp`
  top): the component method at every hypertangent level
- a radical in the tangent's argument on a genus-0 curve (`Tan[Sqrt[x]]^2`,
  `x Tan[Sqrt[1 + x^2]]`): the rational parametrisation, with `Tan[u(t)]` native in t
- a logarithm or exponential of a tangent (`Log[Tan[x]]`, `E^Tan[x] Sec[x]^2`): the C
  integrator (radical-free) or the kernel substitution in `t = Tan[u]`
- everything else with a radical (a logarithmic part in Shape A, `Sqrt[Tan[x] + Tanh[x]]`,
  a genus-1 radical in an argument, a radical beside `E^Tan[x]`): the **Moebius
  exponential** — every `Tan[u]` as `i (1 - θ)/(1 + θ)`, θ = `E^(2 i u)` (`Tanh[u]` as
  `(θ - 1)/(θ + 1)`, θ = `E^(2 u)`). With `t = Tan[u]`, θ = `(1 + i t)/(1 - i t)`, so
  `k(i)(t) = k(i)(θ)` as differential fields (Bronstein, *Symbolic Integration I*,
  p. 166; the C integrator already does this for a split tangent top): the special
  places `t = ±i` are θ's 0 and ∞, where the exponential case's Puiseux expansions and
  residues ([B] Def 2.21, Prop 2.17–2.22) decide. Its certificates are ones for f (the
  rewrite is an identity, and elementarity over `k(i)` and `k` agree); its answers are
  written back in the tangents, `E^(2 n i u) -> ((1 + i t)/(1 - i t))^n`, and presented
  real (`(F + σF)/2` and Trager's real form), each verified.
The `TrigToExp` front end remains for what none of these decides.

**Fix (v0.6931).** The polynomial part over a hypertangent read `b_2` from a table that
held only `b_0, b_1` when the polynomial had degree 0, so `Missing[...] =!= 0` made the
`t^1` condition fail: `D[Sqrt[x] Tanh[x]^2/(1 + Tanh[x]^2), x]` (elementary) was
certified non-elementary in v0.6929.

| Input | Result |
|---|---|
| `Integrate[Tanh[1/x]^3/x^2, x, Method -> "Bronstein"]` | `(-2 Log[Cosh[1/x]] + Tanh[1/x]^2)/2` (was in `E^(2/x)`) |
| `Integrate[Tan[x]^3, x, Method -> "Bronstein"]` | `(2 Log[Cos[x]] + Tan[x]^2)/2` |
| `Integrate[Sqrt[Tan[x]], x, Method -> "Bronstein"]` | `ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + ArcTan[1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + Log[1 - Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2]) - Log[1 + Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/(2 Sqrt[2])` |
| `Integrate[Tan[x]/(2 Sqrt[x]) + Sqrt[x] Sec[x]^2, x, Method -> "Bronstein"]` | `Sqrt[x] Tan[x]` |
| `Integrate[Sqrt[x] Tan[x]^2, x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (the `t^1` condition) |
| `Integrate[Sqrt[x] Cos[x]^2, x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (the reduced part's Risch DE over `k(i)`) |
| `Integrate[(x Sec[x]^2 + 2 Tan[x])/(2 Sqrt[Tan[x]]), x, Method -> "Bronstein"]` | `x Sqrt[Tan[x]]` (was `x Sqrt[(-I + I (Cos[2 x] - I Sin[2 x]))/(1 + Cos[2 x] - I Sin[2 x])]`) |
| `Integrate[(1 + Sec[x]^2)/(2 Sqrt[x + Tan[x]]), x, Method -> "Bronstein"]` | `Sqrt[x + Tan[x]]` |
| `Integrate[x Sqrt[Tan[x]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (Moebius exponential: residue at a special place) |
| `Integrate[Tan[Sqrt[x]]^2, x, Method -> "Bronstein"]` | `-x + 2 Log[Cos[Sqrt[x]]] + 2 Sqrt[x] Tan[Sqrt[x]]` |
| `Integrate[D[Sqrt[x] Tan[x] Tanh[x], x], x, Method -> "Bronstein"]` | `Sqrt[x] Tan[x] Tanh[x]` (was in `E^(-2 x)` and `E^((-2 - 2 I) x)`) |
| `Integrate[Tan[x] Tan[2 x], x, Method -> "Bronstein"]` | `(-2 x - Log[-1 + Tan[x]] + Log[1 + Tan[x]])/2` |
| `Integrate[E^x Sech[x]^2 + E^x Tanh[x], x, Method -> "Bronstein"]` | `E^x Tanh[x]` |
| `Integrate[Log[Tan[x]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (was undecided) |
| `Integrate[E^Tan[x] Sec[x]^2, x, Method -> "Bronstein"]` | `E^Tan[x]` |
| `Integrate[I + Tan[x], x, Method -> "Bronstein"]` | `I x - Log[Cos[x]]` |

**Splits, tried when the single tower is out of reach.** Both are exact, so a split's
answer is verified and its certificate is one for `f`:
- *Galois components* (v0.6645). Several independent square roots (`Sqrt[x]` beside
  `Sqrt[1 + x]`) are split into the eigencomponents `c_e Prod Sqrt[b_i]^e_i`; f is
  elementary iff every component is (theory note §E8).
- *Support groups* (v0.6647). The terms of `Expand[f]` are grouped by the radicals
  they contain, at any depth (inside a `Log` or an exponential too), and, when a group
  is still undecided, by their `Log`/`Exp` kernels instead. Every group elementary: the
  sum of the answers. Exactly one group certified and the others elementary: f is not
  elementary (linearity; §E9). Two or more non-elementary groups: `Integrate::incomplete`
  (*several non-elementary support groups*). A group the methods cannot decide leaves
  f's own reason unchanged.
- *A free square root* (v0.6648). A square root `Sqrt[b]` that occurs only outside
  every `Log`, exponential and other radical, and is independent of the other radicals,
  splits f into `(f + σf)/2` and `(f - σf)/2` (`σ: Sqrt[b] -> -Sqrt[b]`). f is elementary
  iff both are (§E8 over the field of everything else; §E9). Tried when the support groups
  leave two non-elementary groups or a group undecided.

**A radical at the bottom of the tower (Phase 5; M1 v0.6651, M2 v0.6689, L1 v0.6690, L2
v0.6692).** When the radical `y = b(x)^(1/n)` sits inside a logarithm or an exponential, with
further monomials above it (`Log[x + Sqrt[1 + x^3]]`, `E^(x Sqrt[1 + x^3])`, `Log[1 + x
Sqrt[1 + x^3]]`), the integrand lies in a tower `Q(x)(y)(t_1)...(t_s)`. It is decided there by
transcendental Risch over the curve (theory note E1, E2). The method takes any number of
monomials. Each level's Risch DE, limited integration and logarithmic-derivative problems
reduce to the level below, ending in Trager's algorithm and the Risch DE on the curve. For
example, `Integrate[Log[x] Log[1 + x] E^(x Sqrt[x^3 + 1]), x, Method -> "Bronstein"]` is
certified non-elementary, while `D[Log[x] Log[x + Sqrt[1 + x^3]] Log[1 + x Sqrt[1 + x^3]], x]`
integrates. Still declined, with `Integrate::incomplete`:
- a dependent kernel with a nonzero constant offset (`Log[2 x + 2 y]` beside `Log[x + y]`
  theory E2off)
- constants other than rationals
- the radical in the middle of the tower
- a logarithmic-derivative witness that needs an n-th root at level >= 2.

`E^x/Sqrt[1 + x^2] + (x Log[x] + Sqrt[2 + x^2] Log[x + Sqrt[2 + x^2]])/(x Sqrt[2 + x^2])`
has a radical inside a logarithm and a second radical, so no single tower holds it; the
groups are `E^x/Sqrt[1 + x^2]` (certified) and the rest (`Log[x] Log[x + Sqrt[2 + x^2]]`),
so it is not elementary.

**Pipeline.** The integrand is split into its components `a_i y^i`, each one on its
curve `Y^m = G(θ)` over `k = Q(x)(lower monomials)`. Trager's thesis, Appendix A,
shows that `f` is elementary iff every component is.

1. **Hermite reduction** at the normal places: the system (S) of [B] pp.132–134 in
   the component's one coordinate.
2. **Reduction at the special places** of an exponential θ (θ = 0, ∞): one Risch DE
   in k per leading coefficient ([B] Prop 2.18).
3. **Residues** at the normal places, with the resultant criterion ([B] Prop 2.9).
   Residues at θ = ∞ for a logarithm (Def 2.10), and at θ = 0, ∞ for an
   exponential (Def 2.21).
4. **Residue divisors** over `k(t)` (`t` generating the residues) by Trager's ideal
   arithmetic, on a rational-function coefficient field. Places above the special
   points are moved to finite ones by `θ = a + 1/u`.
5. **Torsion orders by specialization.** x and the lower monomials are set to
   rationals that preserve the curve's shape, and Trager's mod-p order is
   computed there. Principality of `N δ` is then tested generically.
6. **The log part** `Σ (β_j/N_j) Log[u_j]`, projected to the component's weight. For
   a square root this is `(β/(2N)) Log[u/σ(u)]`.
7. **The algebraic part.** This is the Risch DE `D b + s b = c` over `k(θ)`, with
   `s = DG/(mG)`. It is solved by `Risch\`RischDECertified`, and for a logarithmic θ
   by the top-down polynomial solve of [B] Prop 2.15.

Every certificate is a theorem of [B]/[T] applied to a decided sub-step: a Risch DE
"NoSolution" from the certified solver, `Risch\`ElementaryIntegralQ` False, an
infinite-order divisor at a good specialization. Every antiderivative is checked
by `PossibleZeroQ[D[F, x] - f]` before it is returned.

**Implementation incomplete (v0.6545).** Every stop that is neither an answer nor
a certificate is one of three kinds, and only the first two are reported:

| Kind | Meaning | Result | Message |
|---|---|---|---|
| Incomplete | outside one simple radical extension, and not decided by the general engine below either (several transcendental constants, a `Root` object) | `{"implementation incomplete", reason}` | `Integrate::incomplete` |
| Unimplemented | inside it, on a branch of the algorithm not written yet (trigonometric kernels, algebraic or complex constants, a radical in the middle of the tower, ...) | `{"implementation incomplete", reason}` | `Integrate::incomplete` |
| Decline | a non-elementary function in the input (`Erf`, `Abs`, ...), an approximate number, a resource bound | `{"failed", reason}` | none |

`Integrate::incomplete` reads *The integrand f was not decided in x: implementation
incomplete (reason).* It is issued by `Method -> "Bronstein"` and `Method ->
"Trager"`, and by the Automatic cascade when every stage declined and the integrand
is algebraic over an elementary tower but outside the decided class
(`Bronstein\`BronsteinScope[f, x]` classifies it without integrating). It is held
like `Integrate::nonelem`: never printed when a later stage answers or proves
non-elementarity, never inside a definite integral, silenced by `Quiet` and caught
by `Check`. Several radicals that generate a cyclic Kummer group are one simple
radical in disguise (`Sqrt[x]` with `(x + 1)^(1/3)` is `y^6 = x^3 (x + 1)^2`), so
they are in scope, not Incomplete. The completion campaign drives the
Unimplemented sites to zero; `make check-bronstein-completeness` lists them, with
the uncertain steps of the C Risch DE, against a ratchet that only moves down.

**Proof witnesses (v0.7758).** A certificate site that can state the hypotheses
of the theorem it applies attaches a *witness*: the objects the theorem is
applied to, and the list of facts it takes as given ("tower of monomials",
"Hermite reduction", "generic parameters"). Before a certificate leaves the
Trager or Bronstein package it is replayed by an independent checker
(`src/internal/trager/Witness.m`), which shares no code with the deciders beyond
the kernel's arithmetic: its own tower derivation, its own normal/special split,
its own resultant and constancy test. A rejected witness is reported as an
internal error (`{"failed", "internal: certificate witness rejected ..."}`), an
unfinished check as `Integrate::incomplete`; neither is ever "not elementary".
`Trager\`$LastCertificate` records the last certificate with its witness and the
check; `Bronstein\`CheckCertificate[w]` (or `[]` for the last one) replays a
witness. Kinds so far: the resultant criterion on a radical component ([B] Prop
2.6, 2.9) and relays of inner certificates (a Kummer piece, the algebraic base,
a good specialisation), which replay the inner witness. The sites still without
a witness are listed by `make check-certificate-witnesses`, a ratchet that only
moves down.

| Input | Result |
|---|---|
| `Integrate[Sqrt[Log[x] + Sqrt[Log[x]]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (general engine) |
| `Integrate[Sqrt[Log[x] + Sqrt[E + Pi + Log[x]]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::incomplete` (whether `E` and `Pi` are independent is not known) |
| `Integrate[Sqrt[x] + Sqrt[x + 1], x, Method -> "Bronstein"]` | `(2 x^(3/2) + 2 Sqrt[1 + x] + 2 x Sqrt[1 + x])/3` (Galois components, v0.6645) |
| `Integrate[E^Sqrt[1 + x^3] + Log[x + Sqrt[2 + x^2]]/x, x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (general engine, on the sum as a whole) |
| `Integrate[Sin[x] Sqrt[Log[x]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (certified through the trigonometric front end) |
| `Integrate[Erf[x] Sqrt[Log[x]], x, Method -> "Bronstein"]` | unevaluated, no message |

**Algebraic functions at any level of the tower (the full algorithm).** When the
single-radical routes report an integrand incomplete, the general engine decides it
(`src/internal/bronstein/General*.m`; theory: Part G of
`docs/notes/bronstein_extensions.tex`). It implements Theorems 1 and 2 of Bronstein's
1990 paper for any algebraic function, on top of a tower, below it, or inside a
logarithm or an exponential:

- nested radicals and several independent radicals: `Sqrt[Log[x] + Sqrt[Log[x]]]`
- radicals inside a kernel: `Log[1 + Sqrt[Log[x]]]`, `E^Sqrt[x + Sqrt[x]]`
- general powers: `x^Sqrt[2]`, `x^x`, `Log[1 + x]^Sqrt[x]`
- circular and hyperbolic functions and their inverses, through exponentials
- constants in Q, radicals of rationals, `I`, and symbolic parameters
- transcendental constants: `2^x Sqrt[1 + 2^x]`, `x^Pi`, `Sqrt[Pi + Log[x]]`.

An answer is verified on the surface; `Integrate::nonelem` is a proof. With one constant
that is provably transcendental (`Pi`, `E`, `Log[2]`, `E^Sqrt[2]`) both verdicts are
possible. With several (`E` and `Pi`, `Log[2]` and `Log[3]`), or one of another kind
(`Cosh[1]`), an unknown relation could make a certificate false, so only answers are
returned. A certificate that depends on the sign of a parameter (`Sqrt[a^2]`) is
withdrawn. There is no verdict when the order of a divisor class over an algebraic
coefficient field is needed.

| Input (`Method -> "Bronstein"`) | Result |
|---|---|
| `Log[1 + Sqrt[Log[x]]]/x` | `Sqrt[Log[x]] - Log[x]/2 - Log[1 + Sqrt[Log[x]]] + Log[x] Log[1 + Sqrt[Log[x]]]` |
| `E^x/(4 Sqrt[1 + E^x] Sqrt[1 + Sqrt[1 + E^x]])` | `Sqrt[1 + Sqrt[1 + E^x]]` |
| `E^Sqrt[x + Sqrt[x]]` | unevaluated, `Integrate::nonelem` |
| `x Log[1 + Sqrt[Tan[x]]]` | unevaluated, `Integrate::nonelem` |

In the Automatic cascade the engine is a stage of its own (`"BronsteinGeneral"`), after
the substitution stages and before ParallelMixedTower, for the outermost integral only,
under `$BronsteinCascadeBudget`; ParallelMixedTower may then offer a smaller answer.
``Bronstein`$GeneralCurves`` (`Automatic`) set to `True` sends every integrand of the
method to this engine, and `False` switches it off.

**Symbolic parameters (Phase 4.4 step 5, v0.6578).** `Method -> "Bronstein"` takes
symbolic parameters with the same semantics as Trager (see `### Integrate\`Trager`):
a symbol other than `x` that is not a `System\`` constant is a transcendental
constant with derivative 0. The constant field is C = Q(a, b, ...), and every
verdict is exact over C:
- an antiderivative holds for every parameter value outside a proper
  Zariski-closed set
- "not elementary" holds for every value outside a countable set.

The parts that change:
- every coefficient field is `Q(params)(x, lower monomials)`
- the certified Risch DE takes the parameters as constants
  (`Risch\`RischDECertified[f, g, x, {kernels}, {params}]`)
- the linear systems for the constants of the algebraic part and of limited
  integration are solved over Q(a), with an exact zero test
- a constant κ in Q(a) at a special place builds its places over Q(a)(κ^(1/m))
- residues of degree ≥ 2 over Q(a) are taken one Galois orbit at a time and
  presented as `RootSum`s
- torsion at the normal and the special places is decided by specialising the
  parameters too, at a good point, then specialising x and the lower monomials
  (E4.4 composed with E3).

The checks with a numeric sample (the κ branch differences and the sign patterns)
give no certificate when a parameter is present. They decline instead.

| Input | Result |
|---|---|
| `Integrate[Sqrt[a + Log[x]]/x, x, Method -> "Bronstein"]` | `2/3 (a + Log[x])^(3/2)` |
| `Integrate[E^x/Sqrt[E^(2 x) + a], x, Method -> "Bronstein"]` | `-Log[-E^x + Sqrt[a + E^(2 x)]]` |
| `Integrate[1/Sqrt[E^(3 x) + a], x, Method -> "Bronstein"]` | an antiderivative (genus 1, special place at E^x = 0) |
| `Integrate[Sqrt[a + Log[x]], x, Method -> "Bronstein"]` | `Integrate::nonelem` |
| `Integrate[(x + a)/(x Sqrt[x + Log[x]]), x, Method -> "Bronstein"]` | `Integrate::nonelem` (elementary at a = 1 only: the exceptional set) |
| `Integrate[1/Sqrt[1 + a E^x + E^(3 x)], x, Method -> "Bronstein"]` | `Integrate::nonelem` (special-place divisor of infinite order) |

Not yet supported:
- parameters together with Q(i) or radical constants
  (`Bronstein:parameters-with-constants`)
- a radical of a parameter (`Sqrt[Sqrt[a] + Log[x]]`)
- a log term over an extension of Q(a) of degree ≥ 3 that is not binomial, outside
  the per-orbit construction (`Pipeline:parameter-field-value`).

In the Automatic cascade, parametric integrands reach the Trager stage by default
and the Bronstein stage only on request (`Integrate\`$CascadeParameters`, see
"Trager and Bronstein in the Automatic cascade" below).

**Front-end rewrites (v0.6547).** Each is a pointwise identity, so the answer is
verified against the user's own integrand. The proofs are in
`docs/notes/bronstein_extensions.tex`, E6a–E6c.

- **One radical in disguise.** Several radicals with a cyclic Kummer group are
  written as one radical `B^(1/N)`, for example `Sqrt[x]` and `(x + 1)^(1/3)` as
  `(x^3 (x + 1)^2)^(1/6)`. The rewrite uses only `rho_i^d_i = b_i`. The answer is
  mapped back to the user's radicals (`B^(1/N) -> Sqrt[x] (x + 1)^(1/3)`), so it
  holds on every branch.
  - Since v0.6549, radicals that agree with one radical only up to a locally
    constant sign (`Sqrt[x^2 (x + 1)]`, `Sqrt[x + 1]`) are integrated one sign
    region at a time. The answer carries the indicators `(1 +- eps)/2`.
  - Radicals that agree only over a larger constant field (`Sqrt[2 x]`,
    `Sqrt[x]`) are one radical over Q(Sqrt[2]) since v0.6564.
  - Since v0.6567, square roots that occur only as a product (`Sqrt[x - 1]
    Sqrt[x + 1]`, which `TrigToExp` writes for `ArcCosh[x]`) are merged as
    `eps Sqrt[x^2 - 1]`. A square root of a negative multiple of another
    radicand is written as `Sqrt[-x] = eps I Sqrt[x]`. Both go through the sign
    split, and the answer is presented over the user's radicals when that form
    verifies: `Int ArcCosh[x]/Sqrt[x^2 - 1] = Sqrt[x - 1] Sqrt[x + 1]
    Log[x + Sqrt[x - 1] Sqrt[x + 1]]^2/(2 Sqrt[x^2 - 1])`.
  - A sign taken only on a branch cut never certifies:
    `Sqrt[x + 1] Sqrt[1/(x + 1)]` is 1 on every open set.
- **Exponents with a log part.** `E^(x + Log[x]/2)` is `Sqrt[x] E^x` and
  `E^(Log[a]/3)` is `a^(1/3)`. Before, they were a new monomial or a decline.
- **Reducible logarithms.** `Log[x^2]` beside `Log[x]` is `2 Log[x] + kappa`,
  with `kappa = Log[x^2] - 2 Log[x]` locally constant. The integrand is expanded
  in `kappa`, and the answer carries it explicitly.
  - Example: `Int Log[x^2] Sqrt[Log[x]]/x = 4/5 Log[x]^(5/2) + 2/3 Log[x]^(3/2) (Log[x^2] - 2 Log[x])`.
  - A non-elementary coefficient is a certificate, because on each region
    `kappa` is 0 or a transcendental constant (Hermite–Lindemann).
  - Since v0.6567, several reducible logarithms are decided when every
    `kappa` is a rational multiple of `2 Pi I`, as for `Log[x^2] - 2 Log[x]`
    and `Log[x^3] - 3 Log[x]`. On a region the integrand is a polynomial in the
    one transcendental number `2 Pi I` (Lindemann). Other cases, such as
    `Log[2] + 2 Pi I m`, would need Schanuel's conjecture and stay undecided.
    So does a reducible logarithm in a denominator.

| Input | Result |
|---|---|
| `Integrate[Sqrt[x] (x + 1)^(1/3), x, Method -> "Bronstein"]` | `Integrate::nonelem` (Chebyshev's case, certified) |
| `Integrate[(Sqrt[x] + (x + 1)^(1/3))/(x (x + 1)), x, Method -> "Bronstein"]` | an antiderivative in `Sqrt[x]`, `(x + 1)^(1/3)` |
| `Integrate[E^(x + Log[x]/2)/x, x, Method -> "Bronstein"]` | `Integrate::nonelem` (`E^x/Sqrt[x]`) |
| `Integrate[(Log[x^2] - 2 Log[x]) Sqrt[Log[x]], x, Method -> "Bronstein"]` | `Integrate::nonelem` |
| `Integrate[(Log[x^2] - 2 Log[x]) (Log[x^3] - 3 Log[x]) Sqrt[Log[x]], x, Method -> "Bronstein"]` | `Integrate::nonelem` (v0.6567) |
| `Integrate[ArcCosh[x]/Sqrt[x^2 - 1], x, Method -> "Bronstein"]` | an antiderivative with the sign `Sqrt[x - 1] Sqrt[x + 1]/Sqrt[x^2 - 1]` (v0.6567) |

**Trigonometric integrands (v0.6554).** Trigonometric and hyperbolic functions
and their inverses are rewritten by `TrigToExp` and integrated over Q(i); the
answer is verified, and shown in trigonometric form when that form verifies too.
For example, `Integrate[Sqrt[Tan[x]], x, Method -> "Bronstein"]` is an
antiderivative, and `Integrate[Sqrt[Sin[x]], x, Method -> "Bronstein"]` prints
`Integrate::nonelem`.

**The real ArcTan form of a transcendental part (v0.6588).** `TrigToExp[ArcTan[w]]`
is `I/2 (Log[1 - I w] - Log[1 + I w])`: two logarithms over Q(i), a tower the
transcendental Risch integrator may not decide. A radical-free part (after any
rational parametrisation of the radical) is first integrated on its real form:
`Log[1 ± I w] -> Log[1 + w^2]/2 ± I ArcTan[w]` for every such logarithm with `w`
free of complex constants. That identity holds for `|Im w| < 1`, an open set
containing the real line, so an answer or a certificate of the real form is one
of the integrand. The real form goes to `Integrate`RischTranscendental`, then to
ParallelMixedTower (its package entry, for at most 20 s: a `Method -> "Bronstein"`
call holds the heavy-method region, in which the `Integrate`ParallelMixedTower`
builtin declines). An answer is written back in the logarithms and verified
against the integrand; anything else falls through to the old route.
`Integrate[x^2 ArcTan[Sqrt[x]]^3, x, Method -> "Bronstein"]` goes from
`Integrate::incomplete` after 19 s to `Integrate::nonelem` in 0.3 s (x = u^2, then
`2 u^5 ArcTan[u]^3`, Prop. 9.2(b) of ParallelMixedTower).

**Complex constants (v0.6551).** Gaussian-rational constants are in scope: the
constant field is Q(i). For example, `Integrate[Sqrt[x + I]/x, x, Method ->
"Bronstein"]` and `Integrate[1/Sqrt[E^(2 I x) + 1], x, Method -> "Bronstein"]`
are antiderivatives. Torsion questions over Q(i) on curves of positive genus
are not decided yet: they report `Integrate::incomplete`. Trigonometric
functions (through `TrigToExp`) and other number fields are next.

**Special places on curves of positive genus (v0.6548).** A log part with residues
at `theta = infinity` (a logarithm) or `theta = 0, infinity` (an exponential), on a
curve of genus at least 1, is decided:
- the order of the residue divisor is found by specialisation and reduction
  modulo two primes, with the special places included
- `N delta` is then tested for principality.

For example, `Integrate[1/(x (1 + Log[x]^3)^(1/3)), x, Method -> "Bronstein"]` is
an antiderivative. The theory is E3 in `docs/notes/bronstein_extensions.tex`.
| `Integrate[Sqrt[x + Sqrt[x]]/x^2, x]` | closed by an earlier stage, no message |

**Shape B: the radical below the tower (v0.6527).** In Shape B the radicand
`b(x)` is rational in x, so `y = b^(1/n)` sits under the Log/Exp monomials. This is
the transcendental Risch algorithm over the algebraic base `k0 = Q(x)(y)`.

- **Kernel arguments free of y (the component method, `BaseAlgebraic.m`).** Each
  component `a_i y^i` lies in a space `k(θ)·Y` that D preserves, because
  `D(βY) = (β' + sβ)Y` with `s = G'/(mG)`. Per component, with θ the top
  monomial:
  - Hermite reduction at the normal places
  - Rothstein–Trager over the field k0. The residue criterion of [B] Prop 2.9
    gives the certificate, and the logands are gcds in `k0[θ]` (`K0.m`)
  - for the polynomial part, one Risch DE `β' + (s + jη')β = e_j` over k per
    coefficient, solved by the certified C solver. The weight rules out
    constants, so there is no limited integration
  - the `θ^0` coefficient: the same method one level down, ending in Trager's
    `TragerIntegrateCurve`.
- **A kernel argument containing the radical, on a genus-0 curve.** A Möbius
  radicand, or the square root of a quadratic with a rational point (Euler's
  substitution through it), is parametrised rationally, `Q(x)(y) = Q(u)`. The
  transcendental algorithm in u then decides. The answer is written back in
  `Q(x)(y)` canonically (`brCurveCanon`).
- **A kernel argument containing the radical, genus ≥ 1** (the curve-monomial
  case, `BaseCurve.m`, v0.6528). The integrand is `Q(x)(Y)(θ)` with one
  `θ = Log[h]` or `E^h`, where `h ∈ Q(x)(Y)` involves Y. This is the
  transcendental algorithm over the field k0, with every coefficient operation done
  modulo `Y^m − G`:
  - Hermite reduction over `k0[θ]`
  - Rothstein–Trager with `R(z) = Res_θ(a − z Dd, d)` reduced into k0
  - for an exponential θ, the Risch DE on the curve, `b' + j h' b = e_j`
    (`RDEAlgebraic.m`: [B] Part 3 bounds, then undetermined coefficients; a
    certified "no solution" is a proof)
  - for a logarithmic θ, limited integration over k0 through Trager.

  Bronstein's ISSAC'91 example closes:
  `∫ [((5x⁴+2x−2)/x²)(1 + 1/√(x³+1)) + x/√(x³+1)] E^(x√(x³+1)) dx =
  (2 + 2√(x³+1)) E^(x√(x³+1))/x`. `E^Sqrt[1+x^3]` and `Log[x + Sqrt[1+x^3]]`
  are certified non-elementary. Such a kernel over or under another monomial
  declines.

| Input | Output |
|---|---|
| `Integrate[D[Log[x] Sqrt[1 + x^3], x], x, Method -> "Bronstein"]` | `Sqrt[1 + x^3] Log[x]` |
| `Integrate[D[Log[Log[x] + Sqrt[1 + x^3]], x], x, Method -> "Bronstein"]` | logs over `k0` |
| `Integrate[E^x/Sqrt[1 + x^2], x, Method -> "Bronstein"]` | `Integrate::nonelem` (no solution of the coefficient Risch DE) |
| `Integrate[Log[x] Sqrt[1 + x^3], x, Method -> "Bronstein"]` | `Integrate::nonelem` |
| `Integrate[Log[x] Log[x + Sqrt[x^2 + 2]], x, Method -> "Bronstein"]` | closed after Euler's substitution |

**Declined by this route** (the general engine takes them, see above):
- nested radicals
- two radicands
- a monomial above θ that depends on it
- trigonometric kernels
- a kernel containing the radical over or under another monomial
- residues at special places on a curve of positive genus
- algebraic constants at special places beyond `κ^(1/m) u` (u ∈ k), except over `Q(x)`.

| Input | Output |
|---|---|
| `Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), x, Method -> "Bronstein"]` ([B] p.134) | `-2/Sqrt[x + Log[x]]` |
| `Integrate[(3 (x + E^x)^(1/3) + (2 x^2 + 3 x) E^x + 5 x^2)/(x (x + E^x)^(1/3)), x, Method -> "Bronstein"]` ([B] p.158) | `3 x (E^x + x)^(2/3) + 3 Log[x]` |
| `Integrate[1/(x Sqrt[Log[x]^2 + 1]), x, Method -> "Bronstein"]` | `-Log[Log[x] - Sqrt[1 + Log[x]^2]]` |
| `Integrate[E^x/Sqrt[E^(2 x) + 1], x, Method -> "Bronstein"]` | `-Log[-E^x + Sqrt[1 + E^(2 x)]]` |
| `Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x, Method -> "Bronstein"]` ([B] p.139) | `Integrate::nonelem` (resultant criterion) |
| `Integrate[Sqrt[Log[x]], x, Method -> "Bronstein"]` | `Integrate::nonelem` (no algebraic part) |
| `Integrate[5/(x (Log[x] - 3) Sqrt[Log[x]^3 - 2]), x, Method -> "Bronstein"]` | `Integrate::nonelem` (residue divisor of infinite order) |

**Tracing the algorithm: `Bronstein`$VerboseLevel` (unreleased: Bronstein/Risch verbose).**
Setting `Bronstein`$VerboseLevel` prints the run of Bronstein's algorithm stage by stage, as
`Method -> "Bronstein"`, `Integrate`Bronstein` or the Automatic cascade's Bronstein stage runs
it. Its levels, format and cost are those of `Trager`$VerboseLevel` (under `Integrate`Trager`):

- `False` or `0` (the default): nothing is printed and nothing is computed (the trace sites
  hold their arguments). Any value other than `True` or a positive integer is off.
- `True` or `1`: one header per stage with its key results and the CPU seconds since the
  previous line, indented by depth: the front end (the native tangent route, the
  trigonometric rewrite, the splits along radicals, reducible logarithms or signs, the kernel
  substitution), the tower (each monomial with its kind, its kernel and the derivation, the
  radical `y^n = b`, the shape and theta), the integration by shape, the canonical form over
  `k(theta)`, coordinate 0 by the Risch algorithm, each component's curve `Y^m = G` and its
  integral basis `{d, s, delta}`, Hermite reduction at the normal places, the reduction at the
  special places, the residue polynomial `R(z)` with the resultant criterion, the residues at
  the special places, the residue field and Q-basis, each residue divisor with its torsion
  order and principality, the log part, the algebraic part `D b + s b = r`, the parametric and
  limited-integration problems, the exact identity of each component, the verification, the
  presentation and the answer with the total CPU time. A value longer than 240 characters is
  cut to its first 200 and its leaf count.
- `2`: also the intermediate objects, every value in full: the front-end routes that do not
  apply, the generators of the principal divisors, Trager's level-2 objects (every good prime
  and order search), the Risch algorithm's level-2 lines.
- A failure prints its class, its reason (a `NonElementary` certificate) and the stage after
  which it was thrown.

**Nesting.** Bronstein builds on Trager's machinery and on the transcendental Risch algorithm.
It is built on the trace shared by the integration methods
(`src/internal/algebraic/MethodVerbose.m`, under the name `Bronstein`), and follows its nesting
rule: while a traced method runs, every method it calls inherits its level
(``MethodVerbose`$TraceActive``) and prints once, indented beneath it, under its own name. So the
torsion search, a nested `TragerIntegrate`, the presentation passes, coordinate 0, every `Integrate`RischTranscendental`
and every Risch differential equation (`Risch`RischDECertified`: its degree bound, the SPDE case,
the cancellation or non-cancellation case, the result) print beneath Bronstein's stages without
the other flags being set; no flag is raised. Every line is printed once, under the package
whose code ran: `Bronstein:`, `Trager:`, `Risch:` (the C trace reads the inherited level and the
enclosing depth, below). Setting `Trager`$VerboseLevel` as well adds nothing. The trace is `Print` output (an opt-in
diagnostic, not a message: `Quiet` does not silence it), and the answer is the same at every
level. The helpers are `brVerbose`, `brVerboseNest`, `brVerboseValue`, `brVerboseRoute`,
`brVerboseTrager`, `brVerboseCheck` and `brVerboseTower` in `src/internal/bronstein/Common.m`,
one-line call sites at the stage boundaries of `Pipeline.m`, `LogPart.m`, `Residues.m` and
`AlgebraicPart.m`. Shape B (the radical below the tower) prints its tower, the shape and its
answer, with its Risch DEs beneath; its component method has no trace sites of its own yet.

The level-1 trace of `Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), x, Method ->
"Bronstein"]` ([B] p.134; `brT1` is the run's monomial `Log[x]`, `Y` the curve generator):

A certificate, `Integrate`Bronstein[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x]` ([B] p.139),
ends with:

### Trager and Bronstein in the Automatic cascade

**Root objects and Surd at the Trager gate (v0.7311).** The cascade's Trager gate
(`Integrate\`CascadeGateQ["Trager", f, x]`) admits `Root[p(#, x) &, k]` with p a
polynomial over Q in the slot and x, and `Surd[u, n]` with u rational over Q in x and
n >= 2. These are algebraic functions of x that the Trager stage integrates: a Root
object on the curve p(x, y) = 0, a Surd by the principal radical mapped back. Before,
every such integrand declined under Automatic (`Integrate::incomplete`, or for a Surd
no message at all) while `Method -> "Trager"` answered it:
`Integrate[Root[#^5 - # - x &, 1], x]` is `(5 x r + 2 r^2)/6` and
`Integrate[D[CubeRoot[x^2 - 1] x, x], x]` is `x Surd[x^2 - 1, 3]`. The admission is the
Trager gate's only: Bertrand and GeneralisedGunther still require radicals.

**Bertrand first (stage "08a", v0.6983).** On an integrand whose radicals are all
square roots of one radicand (`Integrate\`CascadeGateQ["Bertrand", f, x]`: the Trager
gate plus that condition; no parameters), Bertrand's method runs just before Trager,
under `$BertrandCascadeBudget` (default 10 s), as `Integrate\`BertrandCascade[f, x]`.
That call declines at once a curve that needs a model over a number field (an
even-degree radicand with no rational root). On benchmark 269 such curves were slower
than Trager on 55% of cases (median 0.8x) and accounted for 13 of Bertrand's 15
failures, while odd-degree and rational-root models were 3.1x and 2.4x faster.
`Method -> "Bertrand"` still takes them. An answer or a certificate ends the
elementary search there. A decline (genus 0, out of scope) or an expired budget
leaves the integrand to Trager, as before.

**GeneralisedGunther next (stage "08a+", unreleased).** Between Bertrand and Trager,
on an integrand whose radicals of x all have ONE radicand — `f r^(-m/n)`, `r` a
polynomial or rational function of x (`Integrate\`CascadeGateQ["GeneralisedGunther",
f, x]`: the Trager gate plus that condition; symbolic parameters only when
`Integrate\`$CascadeParameters` names `"GeneralisedGunther"`) — Günther's method runs
under `$GuntherCascadeBudget` (default 2 CPU s; a found answer is then presented for up
to 2 s). The gate is structural, so the package is not even loaded for any other
integrand. Why here: on benchmark 265 the method answers, in about 0.1 s each, 78
cases Trager does not (77 of them Trager time-outs at 30 s), and its declines cost a
median 0.03 s, so the stage is cheap where it fails and saves Trager's budget where it
succeeds. A verified answer with no `RootSum` ends the search. **A real answer beats a
`RootSum`, whatever their sizes**, so an answer that keeps a `RootSum` is only held:
Trager runs as before, and its answer is taken when it has fewer `RootSum`s; when
Trager's budget runs out, the held answer waits until the later stages and the resumed
Trager have run and is weighed against whatever closed the integrand then. The held
answer is returned (after the rest of its presentation, up to 6 s) only when nothing
with fewer `RootSum`s came after it, so no answer is lost. The method never asserts
non-elementarity, so a decline or an expired budget leaves the integrand to Trager
exactly as before (and a Trager certificate is still the cascade's only proof on this
class). The stage is skipped inside another heavy method's region, as the Trager
symbol is.

Both decision procedures run in the Automatic cascade of `Integrate[f, x]`, as
profile stages "08b Trager" and "08c Bronstein" (since v0.6521). They come after
the cheap specialised stages (`BronsteinRational`, the linear, quadratic and
linear-ratio radical stages, `ChebychevAlgebraic`, Fresnel, GammaPower) and before
the general search stages (the early Risch probe, `Linearity`, `Weierstrass`,
`DerivativeDivides`, `RischTranscendental`), which on these shapes only grind.
(Profile stage "15b" is `SpecialByParts`, "15c" `ExpRewrite`.)

**Gates.** Each stage runs only when a cheap structural gate passes.
`Integrate\`CascadeGateQ["Trager" | "Bronstein" | "BronsteinGeneral", f, x]` exposes the gates
(BronsteinGeneral: a radical of x and a transcendental kernel, anywhere):
- Trager: an x-dependent radical, and nothing but rational operations and rational
  powers, with no algebraic constant
- Bronstein: only rational operations, rational powers, `Log` and `Exp`, no
  algebraic constant. Then either a radical whose radicand contains a `Log`/`Exp`
  kernel of x (Shape A), or, since v0.6529, a radical of x together with any
  `Log`/`Exp` kernel of x, in either nesting (Shape B: `Log[x] Sqrt[1 + x^3]`,
  `E^(x Sqrt[x^3 + 1])/x`).

**Nested radicals (stage "16a", v0.6945).** A radical inside another radical's base
fails the Trager gate above, so the cheap stages (`DerivativeDivides`,
`ChebychevAlgebraic`) keep closing the simple chains (`Sqrt[x + Sqrt[x]]`) in their own
forms. What they leave open reaches a second Trager stage, just before
ParallelMixedTower, through the unnesting pre-pass (`src/internal/algebraic/Unnest.m`).
Its gate is the Trager gate with the nesting allowed and radicals of rational numbers
(`Sqrt[2]`, `2^(1/3)`) admitted as constants. When Trager answers, ParallelMixedTower
gets 3 CPU seconds, and the smaller verified antiderivative (`LeafCount`) is returned.
When Trager declines, ParallelMixedTower runs as before. When its budget expires, the
decision is deferred as at "08b" (see **Budgets** below): ParallelMixedTower gets 10 CPU
seconds, Trager is resumed with no budget (with the general-curve engine on, as at this
stage), and ParallelMixedTower runs in full only if the resumed run declines too. A Trager
certificate is a proof for the integrand and ends the elementary stages, as at "08b".

**Algebraic constants (stage "18b").** An integrand of Trager's class with an algebraic
constant -- a radical of a rational number (`Sqrt[3]`, `2^(1/3)`) or a Gaussian rational
(`I`) -- and no nested radical fails every gate above (Trager's, Bertrand's and
GeneralisedGunther's engines in the cascade work over Q). Trager takes it through its
constant-field pre-pass (number fields and Q(i)) at a stage of its own, after every other
stage that answers -- GeneralisedGoursat, the resumed decision procedures, the deferred
ParallelMixedTower and ParallelMixedSpecial -- and before only the Meijer-G and table
look-ups. So it answers only what everything else left open:
`Integrate[Together[D[Log[1 - 2 Sqrt[x^3 - 2x^2]] + Sqrt[3]/2 Log[3 + x - 2 Sqrt[x^3 -
2x^2]], x]], x]` was returned unevaluated with no message. Under `$TragerCascadeBudget`; an
expiry is a decline (no unbudgeted resumption), and a certificate is announced as at
"08b". Placed at "16a" it took 78 of the first 82 constant-bearing integrands of benchmark
265 from GeneralisedGoursat (about twice the time, up to 26 times the size); just before
ParallelMixedSpecial, 3 of 20 two-log integrands over Q(`Sqrt[2]`, `Sqrt[3]`, `Sqrt[5]`, `I`),
in a form 8-17 times the size (Trager writes the combined constant field).

*Order of ParallelMixedTower and Trager (cascade order PMT).* ParallelMixedTower
already runs after both Trager stages on every integrand they admit; the only question
is what happens when Trager's budget runs out. The deferral above was measured on the
276 nested-radical algebraic integrands of the DDI Vol. 1 corpus, the general-curve
corpus and benchmarks 265/269, 60 s per case. In 33 of them (34 with the integrand
below) the nested stage's budget expired, and only those can change; 15 of the others
and a 62-case control (mixed transcendental–algebraic integrands from the DDI corpus
and the ParallelMixedTower tests, a FriCAS-corpus sample) gave the same answers in
both orders.

| On the 34 expiring cases | plain decline (before) | deferred (now) |
|---|---|---|
| answers, all verified | 4 | 15 |
| answers lost | — | 0 |
| total time | 1158 s | 1353 s |
| 60 s timeouts | 14 | 15 |

The 11 gains include `x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])` (Trager
needs 10.6 s, just over its 10 s budget; it took 45 s of ParallelMixedTower to decline
first and timed out at 40 s; now about 27 s quiet, up to 48 s under load, 760 leaves),
eight DDI integrals the resumed Trager decides in 10-40 s, and two (nested_11-i,
nested_17-ii-inst) that Trager answered just inside its budget on that run, which is
noise at the budget's edge. Several of these answers are large (up to 60800 leaves), but before
there was no answer at all. The cost is in declines. Three integrals that declined in
13-59 s now run to the 60 s limit in the resumed Trager, and four declines take 10-20 s
longer. A 3 s ParallelMixedTower probe, as at "08b", lost DDI chebychev_5-viii, which
ParallelMixedTower closes in 5 s, to a resumed Trager that ran to the limit. With 10 s
the probe keeps it.

Moving the full ParallelMixedTower run after an unbudgeted Trager on every expiry, with
no probe, would lose that answer. Running ParallelMixedTower in full first is what
timed out the integrand above. A structural gate (algebraic integrands to Trager first,
mixed ones to ParallelMixedTower first) is already the cascade's behaviour, because the
Trager gates admit algebraic integrands only.

*Bertrand first (v0.6985).* When the outer radicals (those whose base holds another
radical of x) are all square roots of one base, there are no parameters and no algebraic
constants (`Integrate\`CascadeGateQ["BertrandNested", f, x]`), the stage first runs
`Integrate\`BertrandCascade` under `$BertrandCascadeBudget`. A Bertrand answer takes
Trager's place, and ParallelMixedTower still gets its 3 CPU seconds to offer a smaller
form. A Bertrand certificate ends the elementary stages. A decline (genus-0 image, a model
over Q(theta), a nesting Unnest cannot flatten) or an expired budget hands over to
Trager. On the DDI nested probe the gate admits 72 cases. Bertrand answers 4 (0.01-0.03
s against Trager's 0.01-0.16 s) and certifies 1, and its 67 declines cost 0.15 s in all.
The time on slow nested integrals is elsewhere (DerivativeDivides, Linearity and the
ParallelMixedTower probe). On benchmark 269's B9 family this stage now takes about
0.05 s of Bertrand work plus the probe.

| Input | Before | Now |
|---|---|---|
| `Integrate[Sqrt[2 x^2 + Sqrt[4 x^4 + 3]], x]` | unevaluated | 169 leaves, 0.35 s |
| `Integrate[(Sqrt[2] x^3 - Sqrt[2 x^6 - 1])^(1/3), x]` | ParallelMixedTower grinds past 30 s | 3.9 s |
| `Integrate[1/(-2 x + Sqrt[4 x^2 + 3 x + 5])^(3/4), x]` | ParallelMixedTower grinds past 30 s | 0.2 s |
| `Integrate[Sqrt[1 + Sqrt[1 + x^2]], x]` | ParallelMixedTower, 66 leaves | the same 66 leaves (Trager's form: 262) |

**Budgets.** `$TragerCascadeBudget` and `$BronsteinCascadeBudget` hold the
CPU-time budget in seconds (default 10 each; `Infinity` removes it). The budget
only schedules the method; it never abandons it:
- When a budget expires, the cascade moves on to its later stages. GeneralisedGoursat,
  for one, closes in about a second pseudo-elliptic integrands that Trager needs
  minutes for.
- If none of the later elementary stages closes the integral, the method is resumed
  with no budget, before the special-function stages (`ParallelMixedSpecial`, Roach,
  the G&R table). Its elementary answer, or its certificate, is then the result.
- The resumed run happens only at the outermost `Integrate`. A speculative nested
  integration declines promptly, as before.
- After an expiry, ParallelMixedTower gets only 3 CPU seconds at its own stage
  (v0.6987). The method is then resumed, and ParallelMixedTower runs in full only if
  the resumed method also declines. Before, the full ParallelMixedTower run (about 45 s
  when it fails) came first and could use up the caller's time: on the 803-integral DDI
  corpus under a 60 s limit, `danger-d1-v-p`/`-m` (Trager answers in about 23 s) and
  `gg_13-ii` timed out and are now answered, none is lost, and the total time is 77 s
  lower. One answer is larger: `multmeth-m2-inst` comes back in 7 s instead of 29 s,
  but as Trager's 5171-leaf form instead of ParallelMixedTower's 348 leaves.
- The nested-radical stage "16a" defers its expiry the same way (cascade order PMT),
  with a 10 s ParallelMixedTower probe. Its resumed run keeps the general-curve engine
  on. Before, its expiry was a plain decline and the full ParallelMixedTower run came
  next (measurements under "Nested radicals" above).

Before v0.6744 an expiry was a plain decline. The cascade then returned unevaluated
what Trager or Bronstein decides in 10-40 s: 14 cases of benchmark 262 and 22 of 263.

**Certificates.** A certificate from either stage has two effects:
- the stages that can only answer elementarily (`ParallelMixedTower`, Goursat) are
  skipped
- the special-function stages still run, since an Erf or elliptic form may exist.

The certificate's `Integrate::nonelem` is held. It is printed only if no later stage
answers.

**Parameters.** `Integrate\`$CascadeParameters` names the stages that accept an
integrand with symbolic parameters (free symbols other than x):
- the default is `{"Trager", "BronsteinGeneral"}`
- `"Trager"`: the Trager stage, and Trager on the one-radical (Kummer) pieces inside
  `ParallelMixedTower`
- `"BronsteinGeneral"`: Bronstein's full algorithm, after the substitution methods.
  `ParallelMixedTower` runs first, for at most 8 s, and its answer is taken
- `"Bronstein"`: the early, single-radical Bronstein stage
- `True`: every stage; `False`: none.

Answers and certificates are generic in the parameters. An antiderivative holds
for every value outside a proper Zariski-closed set (the zeros of the denominators
and leading coefficients met). `Integrate::nonelem` holds for every value outside
a countable set, which need not be Zariski-closed: an elliptic curve point of
infinite order over Q(a) can be torsion at infinitely many specialisations.
No certificate is given when a branch of the integrand depends on the sign of a parameter:
`a x + Sqrt[a^2 x^2]` is `2 a x` for `a > 0` and 0 for `a < 0` (x > 0).
``Bronstein`ParameterBranchFreeQ[f, x]`` is the test; it is also False when the function field
of `f` could not be built within 5 s.

`"BronsteinGeneral"` joined the default in v0.7656: on the 987 cases of benchmark 258
with a logarithm or an exponential it adds 161 antiderivatives and 197 certificates, with
no wrong answer or false certificate found. An integrand it cannot decide costs up to the
10 s of `$BronsteinCascadeBudget`.

The earlier default, `{"Trager"}`, was set by benchmark 258 (`benchmarks/258-parametric-ab`), 1661
parametric cases with each arm run with the setting off and on. At the Trager
stage, 239 cases improve: 187 new `Integrate::nonelem` certificates, 28 new
antiderivatives, 2 wrong answers corrected, the rest smaller or faster. There
are no new wrong answers or false certificates. Three are worse, after a quiet
rerun of the flagged rows: two antiderivatives get larger
(`x/(Sqrt[1 + a + x^4] (1 + x^2 + x^4))`, 107 to 280 leaves, and
`E^x (E^x - 2)/(Sqrt[2 + a + E^x] (1 - E^x + 2 E^(2 x)))`, 78 to 179), and one
takes 10 s instead of 0.05 s. At the Bronstein stage, about 450 improve, but about 110 answers come
out 5 to 500 times larger than the ones later stages give, because the tower
presentation over Q(a) is much bigger. So the early Bronstein stage stays opt-in.
`ParallelMixedTower` offers a parametric Kummer piece to its own integrator for
3 seconds before Trager. Where that integrator answers quickly its answer is the
compact one, and where it does not, it usually hangs.

| Input | Output |
|---|---|
| `Integrate[1/(x Sqrt[1 - x^3]), x]` | Trager's `1/3 Log[(-2 + x^3 + 2 Sqrt[1 - x^3])/x^3]` |
| `Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), x]` | `-2/Sqrt[x + Log[x]]` |
| `Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x]` | unevaluated, `Integrate::nonelem` |

### Integrate`$LastCascadeStage

`Integrate\`$LastCascadeStage` names the stage that closed the last outermost
Automatic indefinite `Integrate[f, x]`. It is set only by the outermost frame (a
stage's sub-integrals do not change it), set to `None` when the pass starts (so a
run cut short leaves `None`), and left unchanged by a pinned `Method -> "..."`
call. When nothing answered and a stage proved the integrand non-elementary it is
`"<stage> (certificate)"`; `None` when neither.

The names are stable: unlike the profiler labels of
`MATHILDA_INTEGRATE_PROFILE` (`"08a Bertrand"`, ...), they carry no position
numbers. Most are the `Method -> "..."` name of the stage's algorithm.

| Stage | Name |
|-------|------|
| undefined-function integrand | `"Undefined"` |
| step factor `g(x) UnitStep[x - a]` | `"UnitStep"` |
| elliptic trig recogniser, inverse-trig sawtooth | `"EllipticTrig"`, `"InverseTrigSawtooth"` |
| rational functions | `"BronsteinRational"` |
| linear / quadratic / linear-ratio radicals | `"LinearRadicals"`, `"QuadraticRadicals"`, `"LinearRatioRadicals"` |
| Chebychev binomials (both slots) | `"ChebychevAlgebraic"` |
| Fresnel, Gaussian, Gamma power | `"Fresnel"`, `"Gaussian"`, `"GammaPower"` |
| Bertrand, GeneralisedGunther, early Trager, Bronstein | `"Bertrand"`, `"GeneralisedGunther"`, `"Trager"`, `"Bronstein"` |
| early Risch probe, recursive Risch | `"RischTranscendentalEarly"`, `"RischTranscendental"` |
| linearity, linear-argument substitution, Weierstrass | `"Linearity"`, `"LinearArgument"`, `"Weierstrass"` |
| derivative-divides | `"DerivativeDivides"` |
| CRC table, G&R table | `"CRCTable"`, `"GRTable"` |
| polylog ladders, holonomic, Bessel hypergeometric | `"PolyLogLadder"`, `"Holonomic"`, `"BesselHypergeometric"` |
| by parts (Log, special functions), exponential rewrite | `"LogByParts"`, `"SpecialByParts"`, `"ExpRewrite"` |
| Trager on nested radicals | `"TragerNested"` |
| Bronstein on algebraic functions at any level of the tower | `"BronsteinGeneral"` |
| ParallelMixedTower (probe or full) | `"ParallelMixedTower"` |
| Goursat | `"GeneralisedGoursat"` |
| resumed after an expired budget | `"TragerResumed"`, `"BronsteinResumed"`, `"TragerNestedResumed"`, `"TragerConstantsResumed"` |
| special functions (incl. the binomial 2F1) | `"ParallelMixedSpecial"` |
| Trager on algebraic constants | `"TragerConstants"` |
| Adamchik-Marichev Meijer G | `"Roach"` |

A held GeneralisedGunther answer that is finally returned reports
`"GeneralisedGunther"`. Tests: `tests/test_integrate_cascade_stage.c`.

### Integrate`GRTable

The Gradshteyn & Ryzhik table stage (`Method -> "GRTable"`, and the last
stage of the automatic indefinite and definite cascades) answers an integral from a table
of formulas from Gradshteyn & Ryzhik, *Table of Integrals, Series, and
Products*, 7th ed., chapters 2–7 and 17.  Every record is a book formula the
G&R oracle verified numerically (`tools/gr/verify.m`, two parameter
instantiations), that the Python cross-check (`tools/gr/pycheck.py`) does not
contradict, whose stated conditions survive the condition audit
(`tools/gr/condaudit.py`), and that `Integrate` did not already close.  The
table holds no formula `Integrate` already solves, so it never replaces a
general algorithm.  Called alone (v0.7402): `` Integrate`GRTable[f, x] `` and
`` Integrate`GRTable[f, {x, a, b}, Assumptions -> a] ``, which keep a
`ConditionalExpression` answer as the pinned method does (the cascade declines
one); unevaluated when no record matches.

- **Records** live in `src/internal/GRTables/` (`Indefinite.m`,
  `DefHalfLine.m`, `DefWholeLine.m`, `DefUnit.m`, `DefTrig.m`, `DefOther.m`),
  generated by `tools/gr/build_table.py`; the engine is
  `src/internal/GRTable.m`.  Nothing is read at startup: the engine loads on
  the first query and each file on the first query of its interval class.
  The engine's names live in `GRTable`Private``, the records' symbols (the
  book's parameter names) in `GRTable`R``, so no record parameter can
  collide with an engine variable.
- **Matching** is unification, not one rule per formula: each maximal
  `x`-free subterm of the record's integrand becomes a slot, optional inside
  `Times`, `Plus` and power exponents, so `x^(5/2)/((2 + x)^3 (5 + x)^3)`
  matches `x^(nu - 1)/((beta + x)^mu (gamma + x)^rho)`.  The record's
  parameters are solved from the slot equations; a power slot has several
  roots (`a^4` gives `±a, ±I a`), and the principal one (real and positive
  for positive query symbols) is tried first.  Every record in the bucket is
  tried, and the unconditional answer with the most principal solution wins.
  Records are filed under a
  dispatch key (the heads of the integrand's `x`-dependent subterms and the
  interval ends), so a query reads one bucket.
- **Conditions**: each book condition is settled by `Refine` under the
  caller's `Assumptions` (or found among them).  A condition proved false is
  a decline; one left open is returned in a `ConditionalExpression` (pinned
  method only).  Book conditions are audited: `tools/gr/condaudit.py` samples
  points the stated conditions admit and compares the book's value with
  `NIntegrate`; a formula wrong there is corrected from first principles
  (`tools/gr/cond_fixes.tsv`) or left out.
- **Convention**: `Integrate[1/x, x]` is `Log[x]`, so the book's antiderivative
  `Log[Abs[u]]` is stored as `Log[u]`, integrand and value alike
  (`tools/gr/logconv.py`).
- **Parameter-point validation** (`tools/gr/grvalidate.{m,py}`, 2026-12-30).
  Every definite record with parameters is evaluated at points that satisfy
  its conditions and compared with `NIntegrate`: real points, complex points,
  and points near the boundary of the condition. At points that violate a
  condition, the integral should diverge or differ; agreeing there is only
  reported. Unlike the condition audit, a quadrature that does not converge
  is tested for divergence (a non-integrable power and log at an end or a
  pole; no decay at infinity, measured against the phase growth of an
  oscillating factor). A real integrand with a complex value also counts
  as wrong.
  - It found G&R 3.462.12b, whose transcribed condition admitted the pole of
    `(a x − b)^m` on the path: `Integrate[E^-x/(x + a), {x, 0, Infinity},
    Assumptions -> a < 0]` returned `E^a Gamma[0, a]` for a divergent
    integral.
  - First pass over 3132 records: 2778 OK, 178 flagged, 171 timed out
    (unchecked) and 5 with no decidable point.
  - Of the 178, 161 were wrong:
    - 8 are corrected by hand in `cond_fixes.tsv`, each with its derivation
      (3.462.12b, 3.232, 3.245, 3.769.3, 3.423.4, 3.512.1, 4.299.4, 6.512.10)
    - 84 are restricted to where they were verified, in
      `audit/grvalidate.fix`: real parameters, a parameter nonzero, or one
      positive
    - 69 are left out, in `audit/grvalidate_wrong.tsv`.
  - The other 17 were false alarms of an early divergence test.
  - The table now holds 3676 records.
- **Self-check**: a definite answer is compared with `NIntegrate` (3 s
  budget). Since 2026-12-30 a symbolic answer is checked at a generic point
  of the assumptions and the open conditions; before, it was not checked.
  A real integrand on a real interval with a complex value is a decline.  An antiderivative is differentiated and compared
  with the integrand, at generic parameter values, at sample points on every
  real component of the integrand's real domain: both signs of `x` and several
  periods (`|x|` from 0.31 to 27.1), a point where the integrand is not real
  being outside that domain (`IntegralTableCheck`RealLineQ`,
  `src/internal/IntegralTableCheck.m`, shared with the CRC table and the
  verification tools).  A failed check is a decline.  Sampling `0 < x < 1.5`
  alone had admitted G&R 2.621.1, `Int dx/Sqrt[Sin[2 x]]`, right on
  `(0, Pi/2)` and wrong on `(Pi, 3 Pi/2)`.
- **Real-line audit** (`tools/gr/branchaudit.py`, 2026-11-28): every
  indefinite record, and every definite record with a parameter end (an
  antiderivative in that end, checked inside the record's own conditions),
  passes that check.  It found 102 indefinite records whose elliptic amplitude
  the book writes as `ArcSin[g]` of a radical whose sign was dropped (2.464,
  2.571–2.621, 5.132–5.133; right on one half-period only), 2.284 (`Sqrt[c^2 ..]`
  for `c Sqrt[..]`), 2.841.2 (`Log[x + Sqrt[x^2 - a^2]]`, right for `x > a`
  only), 3.166.10 (even in `u` where the integral is odd) and 3.165.7 (needs
  `a > 0`).  Each was corrected from first principles, with the derivation in
  `tools/gr/value_fixes.tsv` / `cond_fixes.tsv`; for example 2.621.1 is now
  `EllipticF[2 ArcTan[Sqrt[Tan[a x]]], 1/2]/(Sqrt[2] a)`.
- `GRTable`Count[]` is the number of records loaded so far.

The corpus, triage and the book errors found are in
[`docs/design/gr_integrate_triage.md`](https://github.com/stblake/mathilda/blob/main/docs/design/gr_integrate_triage.md).

### Integrate`CRCTable

`Integrate`CRCTable[f, x]` looks `f` up in the CRC Standard Mathematical
Tables (31st ed., 600+ formulas).  The rules live in
`src/internal/CRCMathTablesIntegrals.m`, internally on the head
`IntegrateTable`; `Integrate`CRCTable` is a thin wrapper around it.
The .m file is `Get`-loaded on the first invocation of the CRCTable
stage rather than at startup, so sessions that never call `Integrate`
pay nothing for the table.

Every recursive rule in the table carries an `IntegerQ[index] && index
> base` (or `< base`) guard sufficient to guarantee termination via
first-principles analysis of the reduction direction.  Without these
guards rules such as Formula 67 (the `1/(a + b x^2)^m` reduction, guarded
`IntegerQ[m] && m > 1`) would diverge on negative or non-integer `m`.  As
defence in depth, every recursive call a rule makes goes through
`Integrate`CRCRec`, which counts the nesting depth of `IntegrateTable`
itself (a `Block`, so the count unwinds with the evaluation) and, past 256
levels, emits `Integrate`CRCTable::depth` and abandons the lookup (a
decline) rather than running into `$RecursionLimit`.  (Until 2026-11-28 the
cap counted re-entries into the C stage only, which the table's own
recursion never makes, so it bounded nothing.)

Every answer is checked before it is returned: its derivative must equal the
integrand at sample points on every real component of the integrand's real
domain, both signs of `x` and several periods (`IntegralTableCheck`, the
check the G&R table runs too).  A disagreement is a decline.  The audit that
introduced the check (`tools/gr/branchaudit.py crc`, every case of
`tests/CRCIntegralsCorpus.m`) corrected, from first principles, the rules
right for `x > 0` only: `ArcSec[x/c]` for the `x^2 - c^2` forms (Formulas
171, 172, 178, 181, ...; now `ArcTan[Sqrt[x^2 - c^2]/c]`), the `ArcSec`/`ArcCsc`
integrals (now in `w = Sqrt[1 - 1/(a^2 x^2)]`, with a reduction rule for
`x^k/w`), Formula 141 (`2 Sqrt[u v]/(k u)`), `1/(x Sqrt[a + b x + c x^2])`
for `a < 0` (an `ArcTan`), and Formula 422 (`1/Sqrt[a + b Tan[c x]^2]`, wrong
on every other period).

The table covers the inverse-trig and inverse-hyperbolic families
(Formulas 427–464 and their `427h`–`464h` analogs) among many others.
Rules whose denominator carries a *squared* coefficient
(`Sqrt[1 ∓ a^2 x^2]`, `(1 ± a^2 x^2)`) bind that coefficient linearly as
`a_` via `c_ + a_. x_^2` and recover the linear coefficient as `Sqrt[±a]`
on the RHS (with a `Condition` linking it to the numerator coefficient) —
the matcher does not invert a square, so `a_^2` in a pattern will not
bind. Some more elaborate multi-argument `/;`-guarded rules still do not
fire; this is a separate issue tracked under the matcher work.

### Integrate`Undefined

`Integrate`Undefined[f, x]` integrates expressions that are rational in
**undefined functions** `u[x]` and their derivatives, following Kelly
Roach, "Indefinite and Definite Integration" (1992), §1.7 ("Undefined
Functions").  Each undefined function value `u[g]` and its derivative
tower `u'[g], u''[g], …` is treated as a differential-field generator
the integrand is reduced by recognising integration-by-parts /
total-derivative structure in the top generator.  A single inner call to
the rational integrator over a substituted generator symbol subsumes
Roach's polynomial, fraction, and log parts (so `1/u -> Log[u]`,
`1/u^2 -> -1/u`, and `a/(a^2+u'^2) -> ArcTan` all fall out).  Composite
arguments are handled via the chain rule (`g' = D[g, x]`).  A logarithm of
an unknown-function expression, `Log[eta]`, is itself recognised as a
transcendental generator and reduced by parts
(`Integrate[C L + D, x] = G L - Integrate[G L' - D, x]` with
`G = Integrate[C, x]`, `L' = eta'/eta`), with self-referential resolution
for perfect powers (`Integrate[Log[f] f'/f, x] = Log[f]^2/2`).  The stage
is gated to only run when `f` contains an undefined-function derivative or
such a logarithm; genuinely non-elementary integrands (e.g. `f'[x] g'[x]`,
`f'[x]^2`) are left unevaluated, with a cycle guard preventing the by-parts
recursion from looping.  `Protected`.

Known limitations: transcendental generators other than `Log` (e.g.
`ArcTan[eta]`, `Exp[eta]` with `eta` containing an unknown function) are
not yet recognised; nested unknown arguments `f[g[x]]` (with `g` itself
undefined) are deferred.

### Integrate`DerivativeDivides

`Integrate`DerivativeDivides[f, x]` integrates **by substitution** — the
classical "derivative-divides" method (Moses' SIN, Maxima's `diffdiv`).  It
recognises an integrand of the shape `f(x) = c · h(u(x)) · u'(x)`, reduces the
problem to `Integrate[h[u], u]`, and back-substitutes `u -> u(x)`.
Implemented in `src/calculus/integrate_derivdivides.c`.

Candidate kernels `u(x)` are every distinct subexpression of `f` that depends
on `x`, except `x` and `f` themselves (the C analogue of
`Cases[Union[Level[f, {0, Infinity}]], e_ /; !FreeQ[e, x]]`).  The one exception
is an exponential `f = E^(c x + d)`, which is its own kernel (quotient `1/c`), so
`E^x` closes as `c E^x` does.  Two
complementary strategies are tried per kernel, each followed by a
**verification gate** `PossibleZeroQ[D[result, x] - f] === True` (numeric
sampling; as of 2026-06-09 the former rigorous `Simplify` confirm was dropped —
it cost ~1.1 s of `trigrat` normalization on the radical-trig cases for no gain
over the sampler):

1. **Direct quotient** — `q = Cancel[Together[f / D[u(x), x]]]`, then
   `q /. u(x) -> u`; accepted when free of `x`.  Cheap, emits no diagnostics,
   handles transcendental compositions (`x Exp[x^2]`), and **selects the
   correct radical branch inherently** (no squaring).  Tried first.
   `Cancel[Together[...]]` can merge a sum kernel into a larger sum (with
   `u(x) = 1 + (1 + x) Log[x]^2`, the quotient is
   `1/(1 + (1 + x) Log[x]^2 + u(x)^(2/3))`), so when `q /. u(x) -> u` leaves
   `x`, the substitution is made first, `(f //. u(x) -> u)/(u'(x) //. u(x) -> u)`,
   and then cancelled.  Before v0.6760 whether a substitution was found could
   depend on a constant factor: the same integrand closed with a factor `1/3`
   (whose quotient kept `u(x)` inside a product) and not without it.

2. **Eliminate / Solve** — builds the differential relation
   `Eliminate[{Dt[y] == f Dt[x], u == u(x), Dt[u == u(x)]}, {x, Dt[x]}]`,
   solves for `Dt[y]`, and reduces each branch with `Factor //@ `,
   `PowerExpand` and `Cancel[. / Dt[u]]`.  It closes integrands the direct
   strategy cannot — including **radical substitutions** like
   `u = Sqrt[Tan[x]]` (reducing `Integrate[Sqrt[Tan[x]], x]` to the rational
   integral `2 u^2/(1 + u^4)`), and cases where `Cancel` canonicalises
   `1/Cos[x]` to `Sec[x]`, breaking the syntactic substitution.  Because the
   algebraisation can square radicals and invert functions, `Solve` returns
   several branches; the verification gate is what **selects the branch that
   differentiates back to `f`**.  This strategy runs in the Automatic cascade as
   well as under the explicit method (its Eliminate `::ifun` / `::alg`
   diagnostics are muted while the integrator drives it).  Because it is
   heavyweight (~0.1–1 s per kernel), as of 2026-06-09 it runs **only on the
   outermost integrand** — reduced sub-integrals are finished by the direct
   strategy and the rest of the cascade.

   **Degree gate.** When `f` and `u(x)` are algebraic in `x` (rational
   operations and rational powers only), a kernel is declined before its
   relation is computed if the reduced integrand `g = f/u'` has a higher
   algebraic degree over `Q(u)` than `f` has over `Q(x)`. The degree of `f` is
   bounded by `D`, the product of its radical indices. The degree of `g` is the
   degree in `G` of the squarefree eliminant of `{G == g, 17/11 == u(x)}`,
   which is a zero-dimensional elimination on one fibre and costs a few ms.
   That substitution would make the integral harder, and its full relation is
   the expensive part. On
   `x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])` (`D = 4`), eight of
   the eleven kernels have degree 8–16. Their Eliminate calls ran for minutes
   at more than 1 GB, or their `Solve` + `Cancel` steps took 13–16 s each. The
   explicit method now declines in about 2 s. Transcendental integrands are not
   gated.

The reduced integral re-enters the full `Integrate`, so substitutions compose.
`Integrate` takes a **`TimeConstraint`** option (default **3**, `Infinity` for no
budget; `Options[Integrate]`). It gives this stage a CPU-time deadline, armed
once per top-level evaluation (`integrate_arm_budget` hands it to the stage) and
shared by every nested descent, which bounds the kernel and branch loops and the
`Eliminate`/`Solve` calls; the cascade itself also keeps its own per-candidate
(0.5 s) and per-stage (3 s) CPU budgets. It is **not yet a hard bound** — a single
long-running evaluation inside another stage can overrun it — and it is deliberately
**not** allowed to abandon the rest of the cascade: doing so was measured to cost
eight closes in 125, because the stages after the expensive one are cheap
(ParallelMixedTower 0.27 s, ParallelMixedSpecial 0.34 s mean) and are often the
ones that actually close the integrand. An explicit `Method -> name` is a
deliberate request for the full search and carries no budget unless you pass
`TimeConstraint` yourself.

Where the time actually goes, measured from inside the cascade with
`MATHILDA_INTEGRATE_PROFILE=1` over 25 integrands `Integrate` cannot close: the
eight cheap exact stages ahead of this one cost **0.0%** (0.14 s in total), while
the linearity split is **43.5%** and this stage **47.3%** — 90.8% in two stages,
both because they recurse speculatively into the whole cascade (per `Plus` term and
per candidate kernel respectively, and the cascade runs at every depth). So the
cascade is ordered correctly; the cost is the fan-out.

Three guards keep the recursion finite and cheap: an **integrand memo** that
short-circuits any integrand (canonicalised by renaming the integration variable
to a fixed sentinel) already attempted in the current top-level descent — this
breaks circular substitution chains and collapses overlapping subproblems that
would otherwise fan out exponentially (e.g. `Integrate[x Sin[x^2], x]`); the
**outermost-only** restriction on the Eliminate/Solve search above; and a hard
depth backstop (8) with per-call fresh substitution symbols.  Strict: returns
unevaluated when no substitution closes the integral.  `Protected`.

Known limitations: kernels must appear **literally** in `f` (so `Tan[x]`,
which Mathilda keeps atomic rather than `Sin[x]/Cos[x]`, exposes no `Cos[x]`
kernel — such integrands are handled by the transcendental Risch stage instead); the reduced
integral must itself close under the other methods.

### Integrate`LinearRadicals

`Integrate`LinearRadicals[f, x]` integrates a **rational function of `x` and
radicals `(a x + b)^(m/n)` that share one linear argument** by the classical
rationalising substitution `u = (a x + b)^(1/n)`, where `n = LCM` of the radical
denominators.  Implemented in `src/calculus/integrate_linrad.c`.

It first scans `f` for every `Power[base, p/q]` with `q > 1`: each `base` must be
a degree-1 polynomial in `x` and all must be the **same** linear form `a x + b`
(distinct bases — e.g. `Sqrt[x] + Sqrt[x+1]` — are rejected, as are radicals of a
non-linear argument such as `Sqrt[x^2+1]`).  With `x = (u^n - b)/a` and
`dx = (n/a) u^(n-1) du` the integrand becomes

a **rational function of `u`** that `Integrate`BronsteinRational` closes exactly.
The radical substitution reuses `poly_subst_radical_to_gen` (shared with the
algebraic-factoring path); after the substituted integrand is confirmed rational
in `{x, u}`, the reduced integral re-enters the full `Integrate` and the result
is back-substituted `u -> (a x + b)^(1/n)`.  Unlike the heuristic methods, the
result is **not** put through a `Simplify[D[result, x] - f] === 0` gate: the
substitution is an exact bijection that introduces no branch issues, so the
antiderivative is correct by construction once the rational sub-integral closes.
(Skipping the gate also avoids a prohibitively expensive — and on integrands with
symbolic parameters, non-terminating — `PossibleZeroQ`/`Simplify` over the
symbolic-radical residue.)  A depth guard (8) and per-call fresh substitution
symbols keep the recursion finite and collision-free.  Strict: returns
unevaluated when `f` is not of this form or the reduced integral does not close.
`Protected`.

### Integrate`QuadraticRadicals

`Integrate`QuadraticRadicals[f, x]` integrates a **rational function of `x` and
square roots `(a x^2 + b x + c)^(m/2)` that share one quadratic argument** by a
classical **Euler substitution**.  Implemented in
`src/calculus/integrate_quadrad.c`.

It scans `f` for every `Power[base, p/q]` whose `x`-dependent `base` is a
degree-2 polynomial: each must be a **square root** (`q == 2`) and all must be
the **same** radicand `rad = a x^2 + b x + c` (a cube root such as
`(x^2+1)^(1/3)`, a radical of a cubic such as `Sqrt[x^3+1]`, or distinct
radicands are rejected; a purely linear radical belongs to
`Integrate`LinearRadicals`).  Substituting the radicals to a fresh symbol `y`
(`rad^(p/2) -> y^p`, via `poly_subst_radical_to_gen`) must leave a rational
function of `{x, y}`.

To keep the antiderivative **real-valued**, exactly **one** substitution is
chosen by the sign of the leading coefficient `a` (and, when `a < 0`, of the
discriminant `b^2 - 4 a c`) — the routine does *not* try all three Euler forms:

| Condition | Euler substitution | Image `y = Sqrt[rad]` |
|-----------|--------------------|-----------------------|
| `a > 0` | first | `Sqrt[a] x + u` |
| `a < 0` and `b^2 - 4 a c > 0` | third | `(x - alpha) u`, with `alpha` a real root |
| `a` symbolic | first (best-effort `a > 0` branch) | `s x + u`, `s` an opaque stand-in for `Sqrt[a]` |

For numeric `a < 0` a real radicand requires real roots, so the third
substitution subsumes the second (the `c > 0` form).  Each branch yields
`x = X(u)`, `dx = X'(u) du` and the radical image above; the rationalised
integrand `f dx /. {y -> ..., x -> X}` re-enters the full `Integrate` and the
result is back-substituted `u -> U(x)`.  As with `Integrate`LinearRadicals`, the
Euler substitution is an exact bijection on the relevant domain, so the result
is **not** put through a `Simplify[D[result, x] - f] === 0` gate — it is correct
by construction once the rational sub-integral closes.  A depth guard (8) and
fresh per-call substitution symbols keep the recursion finite.  Strict: returns
unevaluated when `f` is not of this form or the reduced integral does not close.
`Protected`.

**Symbolic leading coefficient (v0.6159).**
- *Closed form first.* A polynomial-over-`Sqrt[rad]` integrand with a symbolic
  `a` takes the closed-form path `qr_direct`. The result is collected over
  `Sqrt[rad]` and its `Log`:
  `Integrate[Sqrt[a x^2 + b x + c], x] == ((b + 2 a x) Sqrt[rad])/(4 a) +
  ((4 a c - b^2) Log[b + 2 a x + 2 Sqrt[a] Sqrt[rad]])/(8 a^(3/2))`.
  A cancelled `Log` vanishes, so `(k x + c)/Sqrt[1 - (k x + c)^2]` gives
  `-Sqrt[1 - (c + k x)^2]/k`. This case used to decline to the Euler form, whose
  second quadrature does not close.
  `MATHILDA_QR_SYMBOLIC_EULER` restores that decline for A/B testing.
- *Opaque stand-in in the Euler substitution.* When the Euler substitution does
  run with a symbolic `a`, it uses an opaque symbol `s` for `Sqrt[a]`. The
  `u`-integral is exact for every `s`, so the result is back-substituted with
  `s -> PowerExpand[Sqrt[Factor[a]]]`, any square root of `a`.
  - Before: `Sqrt[a^2]`, `(a^2)^(3/2)` and `a^3` were mixed together, which hid
    a repeated factor from the rational integrator.
  - Consequence: `Integrate[Sqrt[(a x + c)^2 - 1], x]` silently **lost its `Log`
    term**, and a `b`-scaled radicand gave a bogus `RootSum`.
- *Degree test on the expanded radicand.* The radicand's degree is read after
  expansion, so `1 - (c + k x)^2` is recognised as quadratic. Before, it scored
  degree 0, and the later stages spent 110 s failing on it.
- *A generic `s` is not every `s` (unreleased).* The `u`-integral is exact for
  a generic `s`, not at `s^2 = a`: the antiderivative of
  `(-1 - 2 x - r)/(-1 + 2 x + 2 x^2 - r + x r)`, `r = Sqrt[-1 + 2 x + 2 x^2]`,
  divides by `Sqrt[-128 + 96 s^4 - 32 s^6]`, which is 0 at `s = Sqrt[2]`. The
  stage answered `Indeterminate` (with `Power::infy`), and so did Automatic.
  The specialisation `s -> Sqrt[a]` is now made quietly (hidden from `Check[]`
  too), and an `Indeterminate` or infinite value declines the stage; the
  cascade's differentiation check drops any other wrong specialisation.

### Integrate`LinearRatioRadicals

`Integrate`LinearRatioRadicals[f, x]` integrates a **rational function of `x`
and radicals `((a x + b)/(c x + d))^(m/n)` that share one linear-fractional
(Möbius) argument** by a rationalising substitution.  Implemented in
`src/calculus/integrate_linratiorad.c`.

It scans `f` for every `Power[base, p/q]` (`|q| > 1`) whose `base` depends on
`x`; all such bases must be **structurally identical** and `n = LCM` of the
radical denominators (distinct bases are rejected).  Unlike
`Integrate`LinearRadicals` / `Integrate`QuadraticRadicals`, the base is **not**
required to be a polynomial — it is the ratio
`Times[a x + b, Power[c x + d, -1]]`, which is exactly what partitions this
method from those two (their scans demand a polynomial base, so a ratio radical
falls through to here).  The shared base is canonicalised with
`Cancel[Together[.]]` and the Möbius coefficients read off its numerator
(`a, b`) and denominator (`c, d`); the denominator must be genuinely linear
(degree 1 — a constant denominator is `Integrate`LinearRadicals`' job) and the
map non-degenerate (`a d - b c != 0`).

With `m = n` the substitution `u = ((a x + b)/(c x + d))^(1/m)` inverts the
Möbius map,

and the radicals rewrite to `u` (`r^(p/q) -> u^(p m/q)`, via
`poly_subst_radical_to_gen`).  The result must be rational in `{x, u}`; the
rationalised integrand re-enters the full `Integrate` and the antiderivative is
back-substituted `u -> ((a x + b)/(c x + d))^(1/m)`.  As with the other radical
stages, the Möbius substitution is an exact bijection on the relevant domain, so
the result is **not** put through a `Simplify[D[result, x] - f] === 0` gate — it
is correct by construction once the rational sub-integral closes.  A depth guard
(8) and fresh per-call substitution symbols keep the recursion finite.  Strict:
returns unevaluated when `f` is not of this form or the reduced integral does
not close.  `Protected`.

### Integrate`Weierstrass

`Integrate`Weierstrass[f, x]` integrates a **rational function of the
trigonometric kernels** `Sin/Cos/Tan/Cot/Sec/Csc[x]` — or the **hyperbolic
kernels** `Sinh/Cosh/Tanh/Coth/Sech/Csch[x]` — by the continuous Weierstrass
substitution of Jeffrey & Rich (*The Evaluation of Trigonometric Integrals
Avoiding Spurious Discontinuities*, ACM TOMS 20(1), 1994).  Added 2026-06-09.

Algorithm: substitute `u = Tan[x/2]` (`u = Tanh[x/2]` for hyperbolic), turning
`f` into a rational function of `u`; integrate that (recursing through
`Integrate`BronsteinRational`); back-substitute; and — for the trigonometric
case — add the secular correction `K Floor[(x - b)/p]` (`b = Pi`, `p = 2 Pi`)
that removes the spurious jump discontinuities the classical substitution
introduces at the poles of `Tan[x/2]` (odd multiples of `Pi`).  The jump `K` is
the difference of the one-sided limits of the `u`-antiderivative at `±Infinity`
if that limit diverges (a *genuine* singularity of the integrand) no correction
is applied.  A `TrigExpand` pre-pass reduces multiple/sum-angle arguments
(`Cos[2 x]`, `Cosh[x] Cosh[2 x]`, ...) to kernels of the bare variable.

The limits are taken term by term from the leading behaviour of each `ArcTan`
and `Log` argument (rational in `u`): `ArcTan[L |u|^d]` tends to
`(Pi/2) sigma(L)` and `Log[L |u|^d]` is `Log[L] + d Log[|u|]`.  So (since
2026-11-28) logarithms that diverge separately but whose `Log[|u|]`
coefficients cancel give a finite limit -- `Integrate[Tan[x]/(1 + Tan[x]), x]`
no longer keeps a jump of `-Pi` at `x = Pi` -- and symbolic coefficients give a
symbolic correction: `sigma(L) = Sign[L]/Sqrt[Sign[L^2]]` is the sign of a real
`L` and the sign of `Im[L]` for an imaginary one, so
`Integrate[1/(a + b Cos[x]), x]` carries a `Floor` term and is continuous at the
poles of `Tan[x/2]` for every real `a`, `b` (`a^2 > b^2` and `a^2 < b^2` alike).

The correction is shared (`integrate_jeffrey_backsub_correction`): any
back-substitution `u = Tan[a x + c]` or `u = Cot[a x + c]` wraps at the poles of
its kernel the same way, and `DerivativeDivides` applies it to such a kernel
(`Integrate[Sec[x]^2/(2 + Tan[x]^2), x, Method -> "DerivativeDivides"]` gains
`Pi Floor[(x - Pi/2)/Pi]/Sqrt[2]`).  The cascade's post-pass that unwinds
`ArcTan[Tan[w]] -> w` in a `DerivativeDivides` answer keeps a corrected answer
continuous: when the answer carries `Floor` terms it uses the exact identity
`ArcTan[Tan[w]] = w - Pi Floor[w/Pi + 1/2]` and merges that `Floor` with the
correction's (arguments differing by an integer), so
`Integrate[Sin[x]^2/(1 + Sin[x]^2), x]` reached through a `u = 2 x` substitution
is `x - ArcTan[Sqrt[2] Tan[x]]/Sqrt[2] - Pi Floor[(2 x - Pi)/(2 Pi)]/Sqrt[2]`,
not the form with an extra `Pi Floor[...]` that jumped by `Pi` at `x = Pi/2`.

### Hyperbolic case needs no `Floor` correction

`Tanh[x/2]` is a smooth,
strictly monotone bijection `R -> (-1, 1)` with no poles, so the substitution
introduces no spurious discontinuity — the back-substituted antiderivative is
already continuous (genuine singularities such as `Cosh[x] = 2` are real poles
and are correctly left in place).

The substitution is an exact identity, the rational sub-integral is closed by a
verified integrator, and `Floor' = 0` almost everywhere, so the result is
**correct by construction** — no differentiate-back gate is applied (and the
`Floor` term would defeat symbolic `D` anyway).  In the Automatic cascade only
genuine rational integrands (a kernel in a denominator) are intercepted, so
polynomial trig such as `Integrate[Sin[x], x]` keeps its cleaner table form; the
explicit `Method -> "Weierstrass"` has no such gate.  Strict: returns unevaluated
when `f` is not a rational function of the trig/hyperbolic kernels of `x` (e.g.
`x` outside a kernel, a kernel of a nonlinear argument, mixed trig + hyperbolic,
or a radical of a kernel).  `Protected`.

### Integrate`Elliptic

`Integrate`Elliptic[f, {x, a, b}]` (optionally `Assumptions -> ...`) evaluates
the definite integral of `R(x, Sqrt[P(x)])` -- `R` rational, `P` a squarefree
cubic or quartic with exact coefficients -- over a real interval (`a`, `b` may
be `±Infinity`; a reversed interval is negated) in closed form with
`EllipticF`, `EllipticE`, `EllipticPi`, `EllipticK` (parameter `m = k^2`) plus
elementary terms (`ArcTan`, `ArcTanh`, `Log`, radicals).  Returns unevaluated
when it cannot.  `Protected`.  Source: `src/calculus/integrate_elliptic.c`.

Accepted integrands:
- every half-integer power `g^(k/2)` of a rational function `g` of `x`, as
  long as all of them share ONE squarefree kernel `P` (so `Sqrt[(z^2-1)/(9-z^2)]`
  is `(z^2-1)/Sqrt[(z^2-1)(9-z^2)]`, and `Sqrt[(5-z)(z-2)(z-3) z^3]` is
  `z Sqrt[(5-z)(z-2)(z-3) z]` on the interval); a radical in a denominator
  (`(1 + y)/(2 x + y)`) is rationalised, and a purely rational part is passed
  to `Integrate`
- `P` with four real roots, two real roots and a complex pair, two complex
  pairs, or a cubic (three real roots or one); `P` must factor over `Q` into
  pieces of degree <= 2, or have its irreducible cubic/quartic roots in
  radicals (`x^4 + 1`, `x^3 - 2`)
- `P` of one sign on the interval (a negative `P` gives an `I` factor); poles
  of `R` real and off the closed interval, of any order.

Method:
1. **Normalise** to `A(x) + W(x)/Sqrt[P(x)]` with `P > 0` on the interval.
2. **Even form.**  `P = pi Q1 Q2` with real quadratic forms whose root pairs
   do not interlace (a cubic's fourth root is `Infinity`); the real Moebius map
   `x = (al t + be)/(ga t + de)` sending `0`, `Infinity` to the common harmonic
   pair of `Q1`, `Q2` (the roots of their Jacobian) makes both even in `t`:
   `dx/Sqrt[P] = (al de - be ga) dt/Sqrt[pi (A1 + B1 t^2)(A2 + B2 t^2)]`.  Of
   the two non-interlacing pairings of four real roots, both are tried and the
   simpler result kept (a rational harmonic pair gives rational parameters).
3. **Hermite reduction** in `t` leaves `Int dt/Sqrt`, `Int t dt/Sqrt`,
   `Int t^2 dt/Sqrt`, `Int dt/((t - tau) Sqrt)` and an algebraic part.
4. **Carlson.**  `s = t^2` turns the even parts into a cubic with three real
   linear factors `s, A1 + B1 s, A2 + B2 s` (DLMF 19.29.4, 19.29.7, 19.29.8)
   and the odd parts into a quadratic radical (`R_C` or an explicit
   logarithm); where the even/odd split puts a removable pole inside the
   range, both parts are Cauchy principal values.
5. **Legendre form** exactly (DLMF 19.25.5-19.25.14 for `R_F`, `R_D` with its
   special argument largest/middle/smallest, `R_J`; 19.20.14 for a negative
   `R_J` parameter; 19.2.17-19.2.20 for `R_C`).
6. **Verification.**  The 30-digit value of the closed form must agree to a
   relative `10^-20` with a 90-digit double-exponential quadrature of `f`
   (step sizes 1/32 and 1/64 must agree first); otherwise the stage declines.
   Internal probes are muted (no messages leak, `Check[]` is not tripped).

Declines: a root of `P` or a pole inside the interval, a pole at an endpoint,
`deg P` not 3 or 4, two radicals with different kernels, symbolic
parameters, complex poles, irreducible factors whose roots need `Root`
objects (casus irreducibilis), a divergent integral.  When the harmonic pair
of `Q1`, `Q2` is irrational the output carries nested radicals (correct, but
not denested).

### Trig radicals of a sign-changing radicand (v0.6540)

`Integrate[(A + B Cos[k x])^(+-1/2), x]` and `(A + B Sin[k x]^2)^(+-1/2)`
factor the radicand as `S (1 - m Sin[phi]^2)`. `Sqrt[S]` comes out only when
`S > 0` is provable; otherwise the antiderivative carries the locally constant
ratio `Sqrt[base]/Sqrt[base/S]`, so it differentiates back on every interval
where the radicand keeps its sign. `Cos[u] (A + B Cos[u])^(-1/2)` reduces to the
two kernel forms. A degenerate base with `S == 0` (`A + B == 0` for the cosine
form, `A == 0` for `Sin^2`) has no elliptic kernel -- `Sqrt[1 - Cos[x]]` is
`Sqrt[2] Abs[Sin[x/2]]` -- and the recogniser declines it (it had divided by
`S` and returned `Indeterminate`, pre-empting the cascade):
`Integrate[Sqrt[1 - Cos[x]], x] = -2 Sqrt[1 - Cos[x]] Cot[x/2]`.

The special-function stage (ParallelMixedSpecial) verifies an answer at its
samples and also at spread points where the integrand is defined. When the
answer and the integrand differ by a locally constant factor (one whose
derivative vanishes, e.g. `Sqrt[x] Sqrt[x^2 - 1]` against `Sqrt[x^3 - x]`), the
answer is multiplied by that factor:
`Integrate[1/Sqrt[x^3 - x], x]` is
`2 Sqrt[1 - x] Sqrt[x] Sqrt[1 + x] EllipticF[ArcSin[Sqrt[x]], -1]/Sqrt[x^3 - x]`,
valid on all four intervals.

### DiffUnderInt: exact readers, boundary limits, numeric confirmation (v0.6543)

- The inner families read an exponent or a partial-fraction base by
  `Coefficient[e, v, k]`, which silently drops a term of another degree. Each
  reader now requires `e` to be a polynomial of the expected degree
  (`-2 nu x^2 - mu x^4` is not a Gaussian; `-a/x^2 - mu x^2` is not
  `-mu x^2`), and a partial-fraction denominator's `v`-free cofactor is split
  off before its base is read (`(-1 + p q)(1 + p q)(p^2 + x^2)^2` is a constant
  times `(p^2 + x^2)^2`, not a quartic base).
- Repeated quadrature pins `I^(j)(p0)`, `j >= 1`, as the one-sided limit (from
  the side of the region) of `J_j(p)`, not as the integral of the derivative at
  `p0`: differentiation under the integral sign fails at a boundary point where
  the convergence is not uniform. When `J_j(p)` is out of reach the value at
  `p0` is used and the final result must agree with a quadrature at a generic
  interior point.
- A base point must lie in the closure of the assumed region for every assumed
  point (`a = 0` is no anchor under `0 < xi < 2 a`).

A definite result that carries `ComplexInfinity` or `Indeterminate` is no value:
a closed form valid off a set of parameter values (`Csc[nu Pi]` at integer `nu`)
leaves the integral unevaluated.

### InterpolatingFunction integrands

`Integrate[InterpolatingFunction[...][x], x]` returns the antiderivative as a
fresh applied `InterpolatingFunction[...][x]`, mirroring how
`D[InterpolatingFunction[...][x], x]` differentiates such objects.
Differentiation only bumps the object's derivative-order annotation; the
per-window evaluation kernels evaluate derivatives of order `>= 0` only and
cannot produce an antiderivative, so integration instead builds a genuinely new
interpolant (`src/calculus/integrate_interp.c`):

1. Read the grid x-coordinates from the object's stored table.
2. Sample the original function values `y_i = ifun[x_i]`.
3. Accumulate the antiderivative node values `F_0 = 0`,
   `F_i = F_{i-1} + Integrate_{x_{i-1}}^{x_i} ifun` by 5-point Gauss-Legendre
   quadrature (exact through degree 9 — i.e. the default/Spline/Hermite
   piecewise-cubic interpolants; very high explicit `InterpolationOrder` panels
   incur a small quadrature error).
4. Build a Hermite `InterpolatingFunction` through `{{x_i}, F_i, y_i}` — because
   the antiderivative's exact derivative is the original function, supplying
   `F'(x_i) = y_i` makes `D[Integrate[ifun[x], x], x]` round-trip to `ifun[x]`.

Only the 1-D, direct case (the applied argument is the integration variable
itself) is reduced; `Integrate[ifun[g[x]], x]` is not generally expressible as
an `InterpolatingFunction` and is left to the cascade above. The construction
also handles the derivative-annotated objects produced by `D` (integrating the
sampled derivative recovers the lower-order antiderivative). Computations use
machine doubles.

### Soundness gates on symbolic and tower stages (v0.458)

- **Symbolic-parameter residue families.** A pole's half-plane is classified at a sample point of the assumed region. The closed form is then re-derived with the poles classified at up to three further generic points of the same region, and it is withdrawn when they disagree. Radical root expressions can swap identities inside the region: `1/(1 + 2 a x^2 + b x^4)` across `a^2 = b`. A withdrawn value leaves the integral to the later stages.
- **ParallelMixedTower** (cascade and `Method -> "ParallelMixedTower"`) declines an integrand in which a kernel outside its elementary class (anything other than `Plus`, `Times`, `Power`, `Exp`, `Log`, trig, hyperbolic, their inverses and radicals) is applied to an x-dependent argument. Both it and the ParallelMixedSpecial cascade stage reject a result that mentions a symbol absent from the integrand. ParallelMixedSpecial also rejects `$Aborted`.
- **Trig towers (v0.6038).** BuildTower rewrites the trig functions of one argument through `t = Tan[a]` only when the reduction modulo `r^2 = 1/(1 + t^2)` leaves no `r` behind. A transcendental occurrence such as `E^Sin[x]` takes the half-angle `t = Tan[a/2]`; it used to give the tower `E^(r Tan[x])` with `r` free. TowerSpecialPlaces skips factors that carry no generator. `Integrate[E^Sin[x], x]` declines in 0.66 s, down from 10.2 s.

Regression coverage: `tests/test_mathar_regressions.c`; corpus: `tests/MatharDefiniteIntegralsCorpus.m`, `tests/MatharIndefiniteIntegralsCorpus.m`.

**v0.6033.**
- The exp-kernel rational reduction requires an integrand rational in its kernel.
- Differentiation under the integral sign carries the inner integral's ConditionalExpression condition to the answer (`Integrate[(x^a - 1)/Log[x], {x, 0, 1}]` is `ConditionalExpression[Log[1 + a], Re[1 + a] > 0]`).

- **Essential singularities in the exponent** (v0.6490). The contour-residue
  Gaussian and affine-exponent families and the Ramanujan Gaussian family now
  require the exponent to be a polynomial in x (`Exponent` reads only the top
  power, so `-x^2 - x^-2` had been read as `-x^2`):
  `Integrate[E^(-x^2 - 1/x^2), {x, 0, Infinity}]` was `Sqrt[Pi]/2`, now
  `BesselK[1/2, 2]` = √π/(2e²). A definite integral that every stage declines is
  retried once with its exponentials' exponents expanded and their x-free part moved
  into a constant factor: `Integrate[E^(-(x - 1/x)^2), {x, 0, Infinity}]` is
  `E^2 BesselK[1/2, 2]` = √π/2 (Cauchy–Schlömilch; previously `Sqrt[Pi] E^2/2`).

**Incomplete elliptic integrals and real branches (v0.6492).**
- ∫ c (A + B Sin[k x]²)^(±1/2) dx = c EllipticF/E[k x, −B/A]/(k √A) (or √A).
- ∫ c (A + B Cos[k x])^(±1/2) dx via Cos u = 1 − 2 Sin²(u/2).
- ArcTanh is put on its real branch (ArcTanh[1/g] for |g| > 1) by probing
  inside and outside (0, 1), with parameters sampled.
- ∫ dx/√Q with a negative leading coefficient and a discriminant of unknown
  sign uses the real ArcTan form.

**Wave 5 (2026-11).** Definite integrals of `Floor`, `Ceiling`, `IntegerPart`, `FractionalPart` and `Round` of an argument linear in `x` over a finite numeric range are split at the jumps (`Integrate[Floor[x], {x, 0, 3}]` is 3). A divergent even integrand over the whole line reports one `Integrate::idiv`, naming the user's interval.

### review_2 calculus fixes (unreleased: c-c2, c-c5, c-c6, c-c7)

- Piecewise definite integrals find transcendental breakpoints: a Solve root family spelled
  with `I` (`Log[3] + 2 I Pi C[1]`) contributes its real members; an undecided realness
  leaves the integral unevaluated. `Integrate[Abs[Exp[x] - 3], {x, 0, 2}] = -11 + E^2 + 6 Log[3]`.
- A convergence condition is reduced over the reals with each `Re[u]`, `Im[u]` an independent
  real variable, and an undecided phase class converges under decay or pure oscillation:
  `Integrate[Cos[a x]/(1 + x^2), {x, -Infinity, Infinity}]` carries `Im[a] == 0`.
- The King reflection looks for a simpler reflected sum in its exponential normal form
  Simplify only for an integrand with an opaque kernel.
- `ArcSin[Sin[u]]`, `ArcCsc[Csc[u]]`, `ArcCos[Cos[u]]`, `ArcSec[Sec[u]]`, `ArcTan[Tan[u]]`,
  `ArcCot[Cot[u]]` (u linear in x) integrate to their continuous real antiderivatives, e.g.
  `Integrate[ArcSin[Sin[x]], x] = Sign[Cos[x]] ArcSin[Sin[x]]^2/2 + Pi^2 (1 - Sign[Cos[x]])/8`.
- The transcendental Risch stage declines an integrand whose exponential form exceeds 200000
  leaves (a deep trig nest: `Nest[Sin, x, 30]`).

- Indefinite: over a real variable (Assumptions / `$Assumptions` prove `Element[x, Reals]`),
  `Abs`, `Sign`, `Max`, `Min` of linear arguments integrate through `UnitStep` to the
  continuous real antiderivative (`Integrate[Abs[x], x, Assumptions -> Element[x, Reals]] =
  -x^2/2 + x^2 UnitStep[x]`); over a complex variable they stay unevaluated. (unreleased: c-c9)

## Implementation notes

**Algorithm.** `builtin_integrate` (src/calculus/integrate.c) first threads over a `List`
integrand, then splits on the second argument. A range or contour spec goes to
`integrate_definite`; a symbol goes to the indefinite cascade. Before that cascade runs, an
applied `InterpolatingFunction` gives a new antiderivative `InterpolatingFunction`, and a
`SeriesData` is integrated term by term (`series_integrate`).

*Indefinite cascade.* Under `Method -> Automatic` each stage runs only if every earlier stage
declined (`IP_STAGE`). The order is:

1. Undefined-function integrands (`try_undefined`, Roach §1.7).
2. `BronsteinRational`: Hermite reduction, then the Lazard–Rioboo–Trager log part with
   Rioboo's `LogToReal`.
3. Radical substitutions: `LinearRadicals`, `QuadraticRadicals` (Euler), `LinearRatioRadicals`
   (Möbius), and `ChebychevAlgebraic` (binomial differentials).
4. Recognisers: `Fresnel` (Sin/Cos of a quadratic) and `GammaPower` (`x^p E^(a x^m)` with a
   symbolic `p`, giving an incomplete Gamma).
5. Linearity over a `Plus`, then linear-argument substitution.
6. `Weierstrass`: the Jeffrey–Rich continuous half-angle form, with a secular
   `K Floor[(x-b)/p]` term.
7. `DerivativeDivides`.
8. `RischTranscendental`: recursive transcendental Risch with Cherry's special-function
   extensions (`Erf`, `ExpIntegralEi`, `LogIntegral`, `PolyLog`).
9. `CRCTable`, loaded lazily.
10. `PolyLogLadder`, loaded lazily from src/internal/PolyLogLadder.m. It covers `R(x) Log[a x + b]^k`
    over partial fractions, and a polynomial times a trig rational via `TrigToExp`.
11. `LogByParts`: `Log[g]` times a trig kernel, integrated by parts once.
12. `ParallelMixedTower`: the parallel Risch–Norman method over a mixed radical tower, from
    src/internal/mixed/ParallelMixed.m. It is skipped for pseudo-elliptic `F/R^p`.
13. `GeneralisedGoursat`: pseudo-elliptic reductions, and their cube- and fourth-root versions,
    to genus-0 curves.
14. `ParallelMixedSpecial`: the only stage allowed to answer with non-elementary kernels
    (`Erf`, `Gamma[s, z]`, `SinIntegral`/`CosIntegral`, `EllipticF`/`E`/`Pi`). It runs last
    because an elementary answer is always preferred.

The heuristic stages are accepted only after a differentiate-back check.
`Integrate::nonelem` is held until the cascade ends, and is emitted only if no later stage
answers.

*Definite driver.* `integrate_definite` folds the specs from the innermost outward. A complex
or polyline spec goes to `integrate_line_from_spec`. A real interval runs the following chain;
apart from step 1, every step is limited to `Automatic` or its own pinned method:

1. Exact identities: an empty interval gives 0, and `DiracDelta` sifting gives a point value.
2. Whole-line `Log[Abs[affine]]/quadratic`.
3. `Piecewise`: split at the breakpoints of `Abs`, `Sign`, `UnitStep`, `Min`/`Max` and
   `Piecewise`. Each branch's sign is proved.
4. `Residue`: upper half-plane, unit circle and Fourier/Jordan families. A pole on the axis
   gives `Integrate::idiv`.
5. `Symmetry`: odd integrands give 0, and even ones halve the interval.
6. The Mellin `Log`-power family, then `RationalLog` on [0, 1], `SeriesExpansion` (term by
   term, resummed to Catalan / `DirichletBeta` / `Zeta`) and `FeynmanParameter` (Frullani-type
   `(Σ c_i x^e_i)/Log[x]`).
7. `Beta`: Euler Beta, Beta·₂F₁ and half-Beta.
8. `TrigPower`, log-sine and Poisson log integrals.
9. King reflection: `x g(x)`, and the general `f(x) + f(a+b-x) = const` case.
10. Raabe's integral.
11. `Mellin`: the Ramanujan Master Theorem table, with each convergence strip proved under
    `Assumptions`.
12. The principal-value `x^(c-1)/(1-x^d)` case.
13. `IntegralRepresentation`: Laplace–Bessel, Bessel-K and Airy.
    `MeijerConvolution` follows it: `C x^alpha K1(x) K2(x)` on (0, ∞) for two kernels from
    `BesselJ`/`Y`/`K`, `E^(-p x)`, `E^(-p x^2)`, `Cos`, `Sin` and `(a^2 + x^2)^-r`. Each is written
    as a Meijer G of x², and the convolution theorem (PBM 2.24.1.1) gives one `MeijerG`.
    Convergence is proved under the assumptions; an unproved condition returns a
    `ConditionalExpression` (`src/internal/MeijerConvolution.m`, v0.460).
14. `NewtonLeibniz`: an indefinite antiderivative, split at the interior poles, with the
    endpoints and poles evaluated by one-sided `Limit`. With `PrincipalValue -> True`, interior
    poles are combined symmetrically.
15. `DiffUnderInt`: differentiation under the integral sign as a first-order ODE in the
    parameter. It is skipped under `PrincipalValue`.

A result that still contains the integration variable is discarded. With an explicit
`Assumptions`, the folded value is `Refine`d, and the refinement is rejected if it makes a
real value complex.

**Data structures.** Everything is an `Expr*` tree. Stages talk to each other through
context-qualified heads (`call_stage` evaluating ``Integrate`Stage[f, x]``): a stage that returns its
own head unevaluated, or `$Failed`, has declined. `IntegrateMethod` holds the parsed
`Method`: `parse_method_option` handles the indefinite form, including
`{"DerivativeDivides", "Substitution" -> u}`, and `definite_parse_method` handles the
definite form. There are two kinds of per-evaluation state, both keyed on
`eval_toplevel_id()` so they reset with each user command:
- a 32-slot fail memo (`intg_fail_*`), so a fixed-point re-entry does not search the cascade
  a second time;
- one absolute `TimeConstraint` deadline, checked between stages at every depth.

Inexact integrands are rationalised by `common_rationalize_input`, integrated exactly, and
numericalised back at the input's minimum precision. Large `.m` stages (the CRC table,
PolyLogLadder, ParallelMixed*) load on first use.

**Complexity / limits.**
- The rational stage is complete: Hermite reduction plus LRT.
- Transcendental coverage is a decision procedure for the towers that
  `RischTranscendental` models, and a heuristic beyond them.
- The automatic indefinite cascade is bounded by `TimeConstraint` (default 3 s).
  `DerivativeDivides` is measured as nearly all of the cost on integrands that fail. An
  explicit `Method` is unbounded unless a `TimeConstraint` is given.
- Definite stages are narrow, shape-gated recognisers. They either hold by construction (the
  residue theorem, Beta and Mellin strips) or are checked with `NIntegrate` (King,
  series, Feynman). Anything undecidable is left unevaluated.
- `Integrate` is symbolic only. It has no packed, NDArray or `Compile[]` surface; the
  numerical counterpart is `NIntegrate`.
- Multivariate integration is supported only as iterated definite integrals.

- `Protected`, `Listable`.
- Eleven-stage dispatch cascade (`DerivativeDivides`, `LinearRadicals`,
  `QuadraticRadicals` and `LinearRatioRadicals` added 2026-06-06; `Weierstrass`
  added 2026-06-09; `ChebychevAlgebraic` and `GoursatAlgebraic` added 2026-06-29; `GoursatAlgebraic`
  replaced by `GeneralisedGoursat` 2026-11-28):
  `Integrate[f, x]` (Method -> Automatic, default) tries each subroutine in
  order and returns the first non-`NULL` result:

  **Execution order (as of v0.191):** the Goursat stage (item 7
  below; `GeneralisedGoursat` since 2026-11-28) now runs **last**, after `ParallelMixedTower` (item 13) — Goursat is
  the deterministic specialist for pseudo-elliptic `F/R^p`, so every general
  method is given first crack at any integrand it also handles.  To keep that
  reorder cheap, the three *search* stages that otherwise grind for tens of
  seconds on such an integrand before declining — `try_linearity`'s
  product-over-sum split, `DerivativeDivides`'s Eliminate/Solve branch-search,
  and `ParallelMixedTower`'s tower search — are skipped when `f` carries a
  fractional power of a degree-≥3 polynomial in `x` (the pseudo-elliptic shape),
  so it reaches the Goursat stage promptly (e.g.
  `(x-1)/((x+2) Sqrt[x^3-1])` and `(x^4+2x^3-4)/(x^2 Sqrt[(x^2-1)(x^2-4)])` went
  from an effective hang / 45 s to ~0.07 s).  Only the outermost radicals
  count, and only a flat one (its radicand free of radicals in `x`): the inner
  radicand of a nested radical is not the integrand's curve, so
  `(x^3 + Sqrt[x^6 - 1])^(1/3)` (the conic `y^2 = X^2 - 1` in `X = x^3`) is not
  gated and reaches `ParallelMixedTower`, which closes it (twelve DDI nested
  integrands were left unevaluated before).  Derivative-divides still runs its
  cheap **direct-quotient** fold on those (so `x^2/(x^3-1)^(1/3)` is unaffected),
  and the explicit `Method -> "ParallelMixedTower"` is not gated.  The item
  numbers below group methods by kind and are unchanged.
  `DerivativeDivides` also runs only its direct-quotient pass when the
  square-root radicals together define an elliptic (or higher-genus) curve
  although no single radicand is a cubic: the product of the radicands'
  numerators and denominators has an odd-multiplicity part of degree ≥ 3.
  On `Sqrt[z/((z - 1)(z - 2))]` the Eliminate/Solve pass tried the shift
  kernels `z − 1`, `z − 2`, `1/(z − 1)`, `1/(z − 2)`; each only rewrote the
  same elliptic integrand in `u`, and each Solve branch paid a full cascade
  descent, 13–16 s in all that `TimeConstraint` did not bound. The indefinite
  integral now declines in about 0.3 s, and the definite Roach 2008 #29,
  `Integrate[Sqrt[z/((z - 1)(z - 2))], {z, 2, 3}]`, closes in about 1 s
  (18 s before, 55–90 s under load) through the elliptic stage. The other
  two gated stages (linearity's split, ParallelMixedTower) keep the polynomial
  test.

  **Symbolic-exponent power times an exponential (as of v0.253).** A dedicated
  recogniser sits just after the Fresnel row, ahead of every general stage:

      Integrate[x^p E^(a x^m), x]  ==  -(1/m) x^(p+1) w^(-s) Gamma[s, w],  w = -a x^m,  s = (p+1)/m

  gated to a **symbolic** exponent `p` (`m` a positive integer, `a` free of `x`) and
  emitted only behind an exact differentiate-back certificate.  It exists because the
  general stages do not merely decline on this shape, they *search*:
  `Integrate[x^n E^(-x), x]` cost a measured 12.9 s to come back unevaluated, and
  `Integrate[x^n E^(-x^2), x]` 12.4 s; both are now ~0.03 s, and
  `DSolve[y'' - y == x^n, y, x]` — whose variation-of-parameters particular is exactly
  that pair of integrals — went from an 8 s abort to a closed form in 0.09 s.  A
  **numeric** exponent is deliberately left to the stages below, which give the
  elementary answer for a non-negative integer `p` and the cleaner `Erf` form
  otherwise.  The form is branch-exact (v0.6956): the prefactor `x^(p+1) w^(-s)` has
  derivative exactly 0 and `w^(-s) w^(s-1) == w^(-1)` for every `w`, so it
  differentiates back on every branch, certified by `Simplify` and then
  `PossibleZeroQ`.  Until v0.6956 the prefactor was `(-a)^(-s)`, which is correct only
  under `(-a x^m)^k == (-a)^k x^(m k)`, false for principal powers, and a
  `PowerExpand` certificate pass accepted it: `Integrate[x^k E^(-a x), x]` was
  `-a^(-1-k) Gamma[1+k, a x]`, whose derivative at `a = -1, x = -2, k = 1/2` is
  `-Sqrt[2] I` against `Sqrt[2] I`.  It is now `-x^(1+k) (a x)^(-1-k) Gamma[1+k, a x]`.

  **Symbolic powers of transcendental functions skip the ParallelMixed stages
  (v0.6956).** In the Automatic cascade, `ParallelMixedTower` and
  `ParallelMixedSpecial` decline at once on an integrand containing `g(x)^p` with `p`
  symbolic (free of `x`, not a number) and `g` transcendental in `x` (`Sin[l x]^n`,
  `Log[l x]^k`, `ArcSin[b x]^-k`). Such a power lies in no finitely generated
  differential field the stages search, so they could only exhaust their budgets:
  10 s on `Sin[l x]^n`, 45 s on `ArcSin[b x]^-k`, each a decline. Now 0.04–0.2 s.
  The elementary closes of such powers (`Sin[x]^n Cos[x]`, `Log[x]^n/x`) are
  `DerivativeDivides'`, earlier in the cascade. An explicit `Method ->` still runs
  the stage.

  **A power times `Exp`/`Sin`/`Cos`/`Sinh`/`Cosh` of `c x^q` (v0.6588).** The same
  stage now covers `K x^p T(c x^q)` for any exact nonzero rational `q` and `p` exact or
  symbolic, through

      Integrate[x^p E^(a x^q), x]  ==  -(1/q) x^(p+1) w^(-s) Gamma[s, w],  w = -a x^q,  s = (p+1)/q

  with `Sin`, `Cos`, `Sinh` and `Cosh` written as the two exponentials `E^(±I c x^q)` or
  `E^(±c x^q)`. This form holds on **every** branch, so no `PowerExpand` pass is
  needed: the prefactor `x^(p+1) w^(-s)` has derivative zero (`w' = q w/x`), and the two
  powers of the same `w` cancel. The diff-back is `Simplify`, then `PossibleZeroQ`. The
  stage declines when `2s` is an integer, where the answer is elementary, an
  exponential integral, or an `Erf`/`Fresnel` form that the later stages spell as
  expected. `Integrate[Sin[x^(3/2)], x]` used to go through the Meijer G tail (3.6–4.4
  s, a `HypergeometricPFQ`, close to that stage's 5 s budget). It is now
  `-I/2 (-2 x Gamma[2/3, -I x^(3/2)]/(3 (-I x^(3/2))^(2/3)) + 2 x Gamma[2/3, I x^(3/2)]/(3 (I x^(3/2))^(2/3)))`
  in 0.07 s, FriCAS's form. The same applies to `Sin[x^3]` (0.06 s, was 3.6 s),
  `Cos[x^(5/2)]`, `E^(-2 x^(5/3))`, `Sin[x]/x^(1/3)` and `x^n Sin[x^3]`.

  **A special-function factor by parts (v0.6650).** A `SpecialByParts` stage runs right
  after `LogByParts`. It handles `c S K` with exactly one factor `S` in `ExpIntegralEi`,
  `Erf`, `Erfi`, `Erfc`, `LogIntegral` (an x-dependent argument) and `K` free of special
  functions:

      Integrate[S K, x]  ==  S V - Integrate[V S', x],   V = Integrate[K, x] elementary

  `S'` is elementary, so `V S'` is too, and the cascade often closes it with another special
  function: `Integrate[E^x ExpIntegralEi[x], x] = E^x ExpIntegralEi[x] - ExpIntegralEi[2 x]`,
  `Integrate[Log[x] LogIntegral[x], x] = (x Log[x] - x) LogIntegral[x] - x^2/2 +
  ExpIntegralEi[2 Log[x]]`. Both sub-integrals run with the heavy tail stages suppressed;
  the answer is accepted only on `PossibleZeroQ[D[F, x] - f]`.

  **Exponential spelling and `Log` by parts with `V = x` (v0.6691).** Stage "15c
  ExpRewrite" runs after `SpecialByParts` and has two routes:
  - A hyperbolic integrand is integrated once as `Expand[Together[TrigToExp[f]]]`.
    `x^2 Tanh[x^2]/(1 + Tanh[x^2])` is `x^2/2 - x^2 E^(-2 x^2)/2`, which gives an `Erf`
    answer, and `Log[1 + x]/(1 + Coth[x])` gives an `ExpIntegralEi` answer.
  - `c Log[g]`, with g carrying a trig or hyperbolic kernel, is integrated by parts as
    `c (x Log[g] - Integrate[x g'/g, x])`. `Log[Tan[x]/x]` leaves `x Csc[x] Sec[x] - 1`,
    which the polylogarithm ladder closes.

  Each inner integral has a budget (`Integrate`$ExpRewriteBudget`, 1 s), and the answer is
  accepted only once it is verified against `f`.

  **Linearity and special answers (v0.6691).** When `Linearity`'s term-by-term sum brings in
  a special function the integrand lacks, the pieces were non-elementary, but their sum may
  still be elementary. `D[-x E^(2 x + x^2)]` came back with four Erf/Erfi terms. The whole
  integrand then goes once to the Risch decision: `RischTranscendental`, or `Bronstein` when
  there is a radical. A verified answer with no special head replaces the special one.
  The stages that answer only the user's own integrand (the exponential-tower
  polylogarithm engines, `PolyLogLadder`'s exponential route) treat a `Linearity`
  summand as the user's integrand: they gate on the user's variable
  (`integrate_in_user_variable`), not on the nesting depth, so a sum of special and
  elementary pieces closes term by term (`x E^x/(E^x-1) + 1/x`, `+ E^(-x^2)`,
  `+ Sin[x]`, `E^x/x + x E^x/(E^x-1)`, `x^2/(E^x-1) + 1/x`).

  **`Log` times a trig/hyperbolic kernel (as of v0.343).** A `LogByParts` stage sits
  after the cheap elementary stages (`DerivativeDivides` / `RischTranscendental` /
  `CRCTable`) and before the `ParallelMixedTower` / `ParallelMixedSpecial` tail:

      Integrate[Log[g] K, x]  ==  Log[g] V - Integrate[V (g'/g), x],   V = Integrate[K, x]

  for an integrand `c Log[g(x)] K(x)` with exactly one `Log` factor, `K` free of `Log`
  and carrying a trig/hyperbolic kernel of `x`.  On this family `V` is an elementary trig
  antiderivative and `V (g'/g) = (trig)/x` closes to `SinIntegral`/`CosIntegral`.  It
  exists because a `Log·trig` integrand is outside every cheap stage and the special
  stage *searches*: `Integrate[Log[x] Sin[x], x]` cost ~4.7 s to close (the sibling
  `x^3 Sin[x] Log[x]^2` ~12 s), so `DSolve[y'' + 4y == Log[x], y, x]` — whose VoP
  particular is exactly `Integrate[Log[x] Sin[2x], x]` and `Integrate[Log[x] Cos[2x], x]`
  — took ~9.4 s; both integrals are now ~0.09 s and the ODE 0.35 s, the answer unchanged.
  The cascade's "first non-`NULL` wins" rule means the stage only ever sees integrands the
  cheap stages declined (nothing already-fast is perturbed), and its recursive
  sub-integrals suppress the heavy tail (`g_integrate_no_special`) so a `Log·trig` case
  whose by-parts residual is itself non-elementary declines promptly rather than searching
  `ParallelMixedSpecial` twice.  Emitted only behind an exact `Simplify` differentiate-back
  certificate (`Sinc[z]` from `D[SinIntegral[z]]` rewritten to `Sin[z]/z` first).

  **Execution order (as of v0.238):** `ParallelMixedSpecial` (item 14) is now the
  **last** stage, after Goursat.  It is the only stage that may answer with a
  *non-elementary* function — `ExpIntegralEi`, `Erf`, the elliptic family — and an
  elementary antiderivative is always the better answer, so every stage that can
  produce one (Goursat's pseudo-elliptic reductions included) is given first
  crack.  Being a general search, it also costs least where it is reached only by
  integrands nothing cheaper could close.  Unlike `ParallelMixedTower` it is
  **not** gated off the pseudo-elliptic shape: that gate keeps the
  elementary-only stage away from a genus>0 `F/R^p` curve, on which it grinds and
  closes nothing, and an elliptic pencil is exactly what this stage *does* close
  (`1/Sqrt[x^3-x]` → `-Sqrt[2] EllipticF[ArcSin[Sqrt[2]/Sqrt[1+x]], 1/2]`).  The
  cascade calls only its complete-answer surface, so plain `Integrate[f, x]` can
  never return a partial `answer + Inactive[Integrate][remainder, x]`.
  **Cubic Legendre form (v0.6526).** On a cubic `y^2 = lc (g - e1)(g - e2)(g - e3)`,
  the stage writes `∫ dg/y = -2/(Sqrt[e1 - e3] Sqrt[lc]) F(phi | m)` with
  `Sin[phi]^2 = (e1 - e3)/(g - e3)`; `EllipticE` and `EllipticPi` share the same
  `phi` and `m`. Which root plays `e3` decides whether the principal branches
  combine to `+f` everywhere. With the real root of `1 + x^3` as `e1`, the
  derivative was `-f` for `x < 1/2`, and the verification samples all lay beyond
  that point. `CubicData` now tries the root orderings and keeps the first whose
  sign is one constant at every real probe, preferring a constant on the whole
  line and otherwise on `q > 0`. That constant `±1` multiplies every elliptic term.
  With no such ordering the stage leaves the integral unevaluated. So
  `Integrate[1/Sqrt[1 + x^3], x]` is
  `-2 EllipticF[ArcSin[Sqrt[(1 - (-1)^(2/3))/(1 + x)]], (1 + I Sqrt[3])/2]/Sqrt[1 - (-1)^(2/3)]`,
  an antiderivative on the whole of `x > -1`.
  **Real modulus for one real root (2026-12-21).** A real cubic with one real
  root `e` and a complex pair now takes the classical real reduction first
  (`RealCubicData`). Write `q = lc (g - e) Q2(g)`, `s = Sign[lc]`,
  `u = s (g - e)`, `A = Sqrt[Q2(e)]`, and `b'` for `s` times the real part of the
  pair minus `e`. Then `∫ dg/Sqrt[q] = s F(2 ArcTan[Sqrt[u/A]] | (A + b')/(2 A))/(Sqrt[|lc|] Sqrt[A])`
  (`cos phi = (A - u)/(A + u)`), and `∫ g dg/Sqrt[q]` adds `EllipticE` of the
  same `phi | m` and `2 Sqrt[q]/(|lc| (A + u))`. The modulus lies in `(0, 1)`,
  and `phi` runs continuously from 0 to `Pi` over the whole real domain. The
  branch factor `Sqrt[|lc|] Sqrt[u] (A + u) Sqrt[Q2/(A + u)^2]/Sqrt[q]` is 1 on
  the real domain. It is dropped when it is one constant at every probe, and
  otherwise kept so the form stays an antiderivative on the whole plane. The
  form is used only when it differentiates back to `g^i/Sqrt[q]` (`x` complex).
  `Integrate[1/Sqrt[1 + x^3], x, Method -> "ParallelMixedSpecial"]` is now
  `3^(-1/4) Sqrt[1 + x] (1 + Sqrt[3] + x) Sqrt[(1 - x + x^2)/(1 + Sqrt[3] + x)^2] EllipticF[2 ArcTan[Sqrt[(1 + x)/Sqrt[3]]], (2 + Sqrt[3])/4]/Sqrt[1 + x^3]`
  (81 leaves, previously 120 with modulus `(1 - I Sqrt[3])/2`). The terms of a
  special answer are then collected by elliptic integral (`EllCollect`).
  `ThirdInt` (Legendre Pi) and three real roots keep the Legendre form above.
  **Presentation of `ParallelMixedTower` answers (2026-12-21).** A verified
  answer with one square root `Sqrt[q]` and no transcendental function other
  than `Log`/`ArcTan`/`ArcTanh` is rewritten in `x` and `y = Sqrt[q]`
  (`pmtRadicalPresent`). The algebraic part is reduced modulo `y^2 = q`. Each log
  argument is reduced the same way and its `y`-free denominator split off. A pair
  `c Log[u] - c Log[v]` with `u conj(v)` of norm a constant times `N(v)^2` becomes
  `c ArcTanh[D y/C]`, halved to the undoubled argument when the constant is a
  square. `Trager`RealArcTanhForm` then orients it. The rewrite is kept only when it
  verifies (`x` complex), is real at every real sample where the old form was,
  and is smaller or real at more samples. The conic route's rational functions of
  `w = (-1 + Sqrt[1 + x^2])/x` are gone: `(x^2 - 2)/(x^2 + 1)^(5/2)` gives
  `-x (2 + x^2)/(1 + x^2)^(3/2)`, and `1/(Sqrt[1 + x^2] (2 + x^2))` gives
  `ArcTanh[x/(Sqrt[2] Sqrt[1 + x^2])]/Sqrt[2]`.
  `(x^4 - 1)/((x^4 + 1) Sqrt[x^4 + x^2 + 1])` gives
  `-ArcTanh[x/Sqrt[1 + x^2 + x^4]]`, where the old answer had imaginary part
  `-Pi/2` on the whole real line. The logarithmic part of the pair form is merged
  `PowerExpand`-free (`pmtLogMerge`). A `c Log[k P1^n1 ...]` (positive rational
  `k`) whose factors all occur as standalone `Log[Pi]` becomes `c Σ ni Log[Pi]`,
  so `-1/3 Log[x] - 1/6 Log[1/3 x^2]` is `-2/3 Log[x]`.
  The pair form does the same for the conic route itself (`pmtConicPresent`), so
  answers with other generators over the conic, which the surface rewrite skips,
  are also free of `w`. Every rational piece is reduced modulo `y^2 = q`, and the
  `Log`/`ArcTan`/`ArcTanh` terms with the same coefficient are merged when that
  is smaller. A unit-like logarithm (`a^2 - b^2 q = k d^2`) becomes an `ArcTanh`,
  so `(1 + x E^y)/y` gives `E^Sqrt[1 + x^2] + Log[x + Sqrt[1 + x^2]]`. The result
  is kept only when it differs from the `w` form by a constant in every generator.
  1. `Integrate\`Undefined[f, x]` — when `f` contains an undefined-function
     derivative (e.g. `f'[x]`); see below.
  2. `Integrate\`BronsteinRational[f, x]` — when `PolynomialQ[f, x] ||
     rationalQ[f, x]`.
  3. `Integrate\`LinearRadicals[f, x]` — rational functions of `x` and radicals
     `(a x + b)^(m/n)` of one shared linear argument; rationalised by
     `u = (a x + b)^(1/n)`.
  4. `Integrate\`QuadraticRadicals[f, x]` — rational functions of `x` and square
     roots `(a x^2 + b x + c)^(m/2)` of one shared quadratic argument;
     rationalised by a single real-valued Euler substitution.
  5. `Integrate\`LinearRatioRadicals[f, x]` — rational functions of `x` and
     radicals `((a x + b)/(c x + d))^(m/n)` of one shared linear-fractional
     argument; rationalised by `u = ((a x + b)/(c x + d))^(1/n)`.
  6. `Integrate\`ChebychevAlgebraic[f, x]` — Chebychev binomial differentials
     `x^p (a x^r + b)^q` (`p, q, r` rational, `a, b` free of `x`).  Elementary
     iff one of `q`, `(p+1)/r`, `q+(p+1)/r` is an integer (Chebychev's theorem),
     with substitutions `x = u^N` (Type I), `u^s = a x^r + b` (Type II), or
     `u = x^r` then `t^s = (a u + b)/u` (Type III) that rationalise `f`.
     For `r > 0`, Type III integrates in `w = 1/t = x^(r/s) (a x^r + b)^(-1/s)`
     instead: `t` has a pole at `x = 0`, so `ArcTan[t]` jumped there where `f` is
     smooth (`(x^4 + 1)^(-1/4)` gave `-ArcTan[(1 + x^4)^(1/4)/x]/2 + ...`), while
     `w` is finite at 0 and has its poles only at the branch points, so the answer
     is continuous where `f` is real: `Integrate[(x^4 + 1)^(-1/4), x]` is
     `ArcTan[x/(1 + x^4)^(1/4)]/2 + ArcTanh[x/(1 + x^4)^(1/4)]/2` (unreleased).
     Recognition is a single structural scan, so it runs ahead of
     `DerivativeDivides`'s Eliminate/Solve search.  A base that is a binomial
     only after expansion -- `x^s (a x^r + b)`, a monomial shared by both terms
     (`Sqrt[2 c x^(5/2) + 4 d x^3]`) or constants times `x^s` times a binomial
     -- is normalised to `x^(p + s q) (a x^r + b)^q` times the locally constant
     `base^q/(x^(s q) (a x^r + b)^q)` (kept, so the answer is right for `x < 0`
     and off the real line too).  In the Automatic cascade this generalised
     recognition runs in a second slot after `DerivativeDivides`.  Non-elementary binomials
     return `NULL` from this method.  In the Automatic cascade (v0.6763) they skip
     `DerivativeDivides`, and `ParallelMixedSpecial` gets 0.3 s on them instead of 10 s:
     neither closes a pure binomial, and the elliptic pencils the special stage does
     close take under 0.2 s.  In the Roach stage's slot they get their antiderivative
     directly,
     `x^(p+1)/(p+1) (a x^r + b)^q (1 + a x^r/b)^(-q) 2F1(-q, mu; mu + 1; -a x^r/b)`
     with `mu = (p+1)/r`.  The middle factor is locally constant and is written
     `b^q` when `b > 0`.  The answer is valid on every branch.  `FunctionExpand`
     is tried on the 2F1, at most 3 s and once, not from inside its own probes.
     It supplies a named form when one exists (`EllipticF` for `1/Sqrt[1 + x^4]`).
     `Integrate[x^3/Sqrt[2 + x^6], x]` is
     `x^4 Hypergeometric2F1[1/2, 2/3, 5/3, -x^6/2]/(4 Sqrt[2])` in 0.1 s.
     Both candidates are computed in the special-function slot, and the
     smaller (`LeafCount`; the 2F1 on a tie) is the answer, so the choice does
     not depend on whether `ParallelMixedSpecial` finishes inside its 0.3 s
     budget: `1/Sqrt[1 - x^4]` gives `EllipticF[ArcSin[x], -1]`, and
     `1/Sqrt[1 + x^3]` gives `x Hypergeometric2F1[1/2, 1/3, 4/3, -x^3]` rather
     than the 120-leaf `EllipticF` form with `(-1)^(1/3)` moduli.  Before, the
     first candidate to arrive won, and the cubic pencils took 0.26-0.45 CPU s
     against that budget, so the answer changed with machine load.
  7. Pseudo-elliptic `F(x) R(x)^q` (`q` of reduced denominator 2, 3 or 4): from
     2026-06-29 to 2026-11-28 the C `Integrate\`GoursatAlgebraic`
     (`src/calculus/integrate_goursat.c`, Mobius eigendescent over the roots of
     `R`), deleted once `GeneralisedGoursat` (item 7b) closed every integrand it
     closed. `Method -> "GoursatAlgebraic"` is no longer accepted. Its test
     suite, `tests/test_integrate_goursat.c` (with the graded ladder of
     [`GOURSAT_EXERCISES.md`](../../../GOURSAT_EXERCISES.md)), now runs against
     `GeneralisedGoursat` and the cascade.
  7b. `Integrate\`GeneralisedGoursat[f, x]` (`Method -> "GeneralisedGoursat"`, added
     2026-11-27) — the root-free rewrite of item 7, written in Mathilda in
     `src/internal/goursat/` as a function-for-function port of the sympy
     reference `goursat.py` of the cube-root Goursat paper (2026-11-26). Since
     2026-11-28 it is also the Automatic cascade's pseudo-elliptic stage (item 14):
     gated on a radical `R^(k/n)`, `n in {2, 3, 4}`, of a polynomial of degree at
     least 3 (`n = 2`) or 2, bounded by `Integrate\`$GeneralisedGoursatCascadeBudget`
     (default 10 s), and taking an elementary answer only (a non-elementary
     certificate is a decline there, so `ParallelMixedSpecial` may still give the
     elliptic answer).
     `f` must lie in `Q(x, R^(1/n))` (coefficients may be algebraic numbers) for one
     squarefree radicand `R` of genus 1: `n = 2` with `deg R in {3, 4}`, `n = 3`
     with `deg R in {2, 3}`, or `n = 4` with `R = a (x - e)^4 + b`. The integrand is
     split into eigencomponents `G0 + Sum Gj y^j` (`y = R^(1/n)`), and each
     `F dt/y^k` is reduced:
     1. **Hermite reduction** on `y^n = R`: `F = A'R + (1 - k/n) A R' + P + N/D`,
        one linear solve; the reduced form is unique, so it vanishes iff the
        differential is exact.
     2. **Symmetry reduction**, never computing the roots of `R`:
        - `p = 1/2`: Goursat's order-3 substitution when `I(R) = 0`, then the three
          involutions `S_theta`, indexed by the roots of the resolvent cubic (for
          a cubic `R`, by its roots), each anti-invariant part descending to a
          conic `v^2 = Q(X)`, `X = t + S(t)`, integrated through a rational
          parameter that is a rational function of `t` and `y`. Goursat's
          criterion `F0 = (F + Sum F o S)/4` is a trace over the cubic
          (companion matrix). Over an **irreducible** resolvent cubic (which
          `goursat.py` leaves unevaluated) the criterion is still decided over `Q`
          by the trace, and the explicit reduction is attempted over the cubic
          field: the piece over `Q(Root[res, 1])` by the generic RootSum route,
          returned as `RootSum[res, piece(#)/2 &]` (or as the three conjugate
          pieces) only when it verifies exactly and numerically, within 10 s.
          Otherwise the elementary part stays an unevaluated integral, as in
          `goursat.py`, and Integrate declines. (The rational integrator's
          closed forms over `Q(Root[f, k])` are not used: they can hold for one
          embedding of the root only, which `PossibleZeroQ` does not detect.)
          Every rational integrand `rho(m)` of a reduction (`ratInt`) has two
          verified routes, the rational integrator (explicit residues) and the
          RootSum over the rational norm of the denominator (residues kept
          over the coefficient field `K`).  The order is decided by the field,
          not by which finishes inside the 4 s budget: the integrator first
          only when every irreducible factor of the denominator over `K` has
          degree at most 2 (explicit logarithms in `K(Sqrt[delta])`) and no
          `Root` generator is present; otherwise the RootSum first, since a
          degree-`d` factor's explicit residues need its splitting field, in
          which the back-substitution, the normal forms of the log arguments
          and the verifier then all compute (stress_11 cbrt-second-level #14:
          120 s TIMEOUT or 10 s depending on machine load, now 1 s).
        - `p = 1/3, 2/3`: the decomposition over `Q(x0)`, `x0 = G/R`, through the
          Hessian `H` and Jacobian `G`: the two components along the roots of
          `H` (in `Q(Sqrt[-3 disc])`) through `u = y/(t - gamma)`, the odd part
          of the obstruction through `w = H/y^2`.
        - `p = 1/4, 3/4`: two of the four components of `F = Sum phi_j(z^4) z^j`
          through `u = y` and `u = y/z`.
     3. Hermite reduction of the residual and its **kind**: zero (elementary);
        no residues (second kind: a proof of non-elementarity); residues (third
        kind: undecided).
     4. **Second level** for a third-kind residual: for `p = 1/2` it is a
        function of `H/R` and again a square-root integral (multiplication by 2,
        at most two levels); for `p = 1/3, 2/3` it is `Phi(w) dw/Sqrt[4 w^3 -
        27 disc]`, a square-root integral on a `j = 0` curve.
     The answer is written in `t` and the single radical `y`, and is **verified
     exactly** before it is returned (`goursat/Verify.m`): formal differentiation
     with `y' = R'/(n y^(n-1))`, every term reduced to its coefficient vector in
     `Q(t)[y]/(y^n - R)`, a RootSum differentiated by Newton power sums (and a
     nested one by a companion-matrix trace) rather than collapsed.
     **Presentation (v0.7061).** The verified answer (and
     the partial answer of a certificate) then goes through a verified
     presentation pass (`goursat/Present.m`). A `RootSum` whose polynomial, or an
     irreducible factor of it over `Q`, has degree at most 2 in `#^k` with numeric
     coefficients (quadratics, binomials `a #^n + b`, biquadratics, trinomials
     `a #^(2k) + b #^k + c`) and roots in `#^k` that are real or purely imaginary
     is written as the explicit sum over its roots (`rho^(1/k)` times a root of
     unity in radicals, constants denested). The complex logarithms are then put in
     real form and the logarithms combined, with conjugate pairs written as
     `ArcTanh`, by the radical engine's own pass (`Trager\`Private\`realForm`,
     `presentLogsRaw`, `trager/LogToArcTan.m`). A candidate replaces the answer
     only when the package's verifier accepts it again (the formal derivative on
     `y^n = R`, decided by `PossibleZeroQ`). It must also be fully real (no
     `RootSum`, no `I`) at no more than three times the `LeafCount`, or have
     fewer `RootSum`s and no new complex constant at no more than twice, or else
     be strictly smaller. A root that stays a large nested radical keeps its
     family a `RootSum`, and an integrand with `I` is left as it is.
     **Parameters and Trager (v0.7067).** The explicit
     roots and the ranking now live in `algebraic/RootSumPresent.m`, shared with the
     radical engine (`presentLogs`, so `Method -> "Trager"` answers too). Over
     `Q(params)` a binomial `#^k - C` or a quadratic is expanded with ONE formal
     radical of `C` (or of the discriminant): `{C^(1/k) zeta^j}` is the root set for
     every value of the parameters, so no sign is assumed and there is no case split
     (a parametric biquadratic or trinomial still needs one and stays a `RootSum`).
     When writing the radical roots out gives no fully real form, each is taken
     as a real symbol `s` (`s^d = rho^(d/k)`, its powers reduced) through the real
     form and the combination pass, and written back at the end (a parametric root
     is always such a symbol); half angles give the roots of unity of order 16 (`Cos[Pi/8]` in
     radicals). A fully real form may be `d/2 + 1` times the `LeafCount`
     of a degree-`d` family when `d >= 8` (3 times otherwise). So
     `Integrate[1/((x^4 + b)^2 (x^4 + a)^(1/4)), x]` is
     `(x (a + x^4)^(3/4))/((4 a b - 4 b^2)(b + x^4)) - (3 a - 4 b) (b - a)^(3/4)
     (ArcTan[c x/(a + x^4)^(1/4)] + ArcTanh[c x/(a + x^4)^(1/4)])/(8 (a - b)^2 b^(7/4))`,
     `c = (b - a)^(1/4)/b^(1/4)`. The pass runs after
     the reduction's budget, under 4 CPU seconds of its own
     (`src/calculus/integrate.c`, `gg_run`), so it can never cost an answer. So
     `Integrate\`GeneralisedGoursat[x/((x^2 - 3) Sqrt[x^3 + 3 x]), x]` is
     `(ArcTan[c x/Sqrt[3 x + x^3]] - ArcTanh[c x/Sqrt[3 x + x^3]])/(2 Sqrt[2] 3^(3/4))`,
     `c = Sqrt[2] 3^(1/4) = 12^(1/4)`, where it was
     `RootSum[-12 + #1^4 &, #1 Log[Sqrt[3 x + x^3]/x - #1]/24 &]`.
     `GeneralisedGoursat\`Private\`presentQ[] := False` restores the former form.
     **Real and continuous (unreleased).** The user's rule: a larger result is fine
     if it avoids a root sum and is real and continuous. A verified fully real form
     now replaces a `RootSum` whatever its size (only time and memory bound the
     candidates), and the `ArcTan`s of every presented answer (Trager's and
     GeneralisedGoursat's) go through a continuity repair on the real domain of the
     integrand: `ArcTan[P/Q]` jumps by `Pi` where `Q` changes sign, so each such
     summand is replaced by the form of the same derivative with the fewest jumps
     (Rioboo's sum of `ArcTan`s of polynomials and the half angle on a uniformising
     parameter `t` -- `t = b^(1/n)` for a linear radicand, `t = x/b^(1/n)` or
     `b^(1/n)/x` for `b = c x^n + d` -- which cannot jump where `t` is real
     (fix C04, unreleased); rotations `ArcTan[(P - k Q)/(Q + k P)]`, Rioboo in `x`
     or a radical, half angles over the radical tower; the two-argument
     `ArcTan[q, p]`, which jumps only where `p` changes sign with `q < 0`; two
     summands merged by the addition formula), the jumps located on a sample of the
     real line (a diagnostic only; the repair is verified again by `PossibleZeroQ`).
     The repair is bounded (3 CPU seconds per answer), so not every jump is
     repaired: a summand whose curve `Q + I P` winds around `0` on the real domain
     has no continuous form among these. **Pinned cuts (unreleased).** For such a
     summand `c ArcTan[P/Q]` the last resort unwraps `theta = Arg[Q + I P]` on the
     sample (exact between neighbouring critical points, where `Q + I P` stays in one
     quadrant) and either rotates the cut into a direction `theta` never takes
     (`c ArcTan[A Q - B P, B Q + A P]`, `A`, `B` rational), or, when every direction
     is taken, places the cut at a rational point `q` whose level `theta(q)` is
     taken once: `c ArcTan[Re[rho h], Im[rho h]] - 2 Pi c UnitStep[q - x]` (or
     `UnitStep[x - q]`), `rho = -Conjugate[h(q)]`, a Jeffrey–Rich piecewise-constant
     correction at a rational point rather than at an algebraic crossing point. So
     `Integrate[(x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4), x, Method -> "Trager"]` (genus 1;
     its logand is anti-invariant under `y -> -y` and `x -> -x`, so it lies in no
     genus-0 subfield and no parameter-Rioboo applies) is continuous on `|x| >= 1`
     with steps at `x = -7, 2`, where it jumped at eight points, and
     `1/((3 x^4 - 4) (x^2 + 1)^(1/4))` and its family with steps at `0, +-3/4`, where
     they jumped at twelve. The rewrite is kept only when it verifies
     (`PossibleZeroQ`), `RealJumps` finds no jump left, and its steps carry their
     **step certificate** (`RootSumPresent\`StepCertificate`; unreleased, review R3
     D03). `PossibleZeroQ[D[F, x] - f]` cannot see a step -- `D[UnitStep[x - q]]` is
     0 off `q`, so it passes every coefficient and either side of every step -- so
     each step is proved on its own: at its point `q` the jumps of all the summands
     of `F` are computed exactly (`2 Pi s` for an `ArcTan[u, v]` on its cut, `u(q) < 0`
     and `v(q) = 0` proved and `s` the sign of the first odd-order derivative of `v`
     at `q`; `Sign[a]` for `UnitStep[a x + b]`; `0` for every other summand, proved
     continuous at `q`), and their sum with the `x`-free coefficients must be exactly
     `0` (`Internal\`CertifiedSign`: ball arithmetic, an algebraic zero by its minimal
     polynomial). Trager's own verifier (`antiderivativeQ`) requires it of every
     answer with a step. The certificate is local to the step points; that the cut
     is crossed nowhere else stays the numeric `RealJumps`
     (`RootSumPresent\`Private\`$PinnedCuts = False` skips the pinned cuts). An answer still left
     with jumps says so in
     the trace (`Trager\`$VerboseLevel = 1`: `JUMPS LEFT UNREPAIRED: n ... at x = ...`;
     until fix C04 it read "no jump to repair"). So
     `Integrate[x^(1/3)/(1 + x), x, Method -> "Trager"]` is
     `3 x^(1/3) - Sqrt[3] ArcTan[(2 x^(1/3) - 1)/Sqrt[3]] - Log[...]/2`, continuous
     for `x > 0`, where the half angle `Sqrt[3]/2 ArcTan[Sqrt[3] (2 x^(1/3) - 1)/(2 x^(2/3) - 2 x^(1/3) - 1)]`
     jumped by `Pi Sqrt[3]/2` at `x = 2.549` (the repair had run Rioboo over
     `x^(1/3)`, `x^(2/3)` and `x` as three independent symbols, and every piece kept a
     pole). The sample
     is refined at each argument's exact critical points -- the real roots of the
     norms of its numerator and denominator over its radicals, and of its radicands,
     each bracketed by sample points -- so a pole and a zero between two grid points
     no longer cancel (`ArcTan[(1 - 10^4 x^2)/(x Sqrt[1 + x^4])]` at `x = 0`), and a
     jump is found where `Re` of the argument changes sign and is measured, so an
     argument evaluated with an imaginary rounding error near its pole (principal
     cube roots of negatives, `1/(x^(1/3) (1 + x)^(2/3))` on `x < -1`) is no longer
     skipped (adversarial fixes B, unreleased). Roots also
     come from quartics in `#^k` (k <= 2) that split over a real quadratic field.
     So `Integrate[(x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4), x, Method -> "Trager"]` is
     real over `(2 Sqrt[3] - 3)^(1/4)` and `(2 Sqrt[3] + 3)^(1/4)` (leaf 952; a
     `RootSum` over `#^8 + 216 #^4 - 3888` before) -- real but not continuous: it
     jumps by `0.080` at `x = +-1.0066, +-1.946, +-8.750` and by `0.059` at
     `+-1.0008`. Its arguments lie in no subfield `Q(x^i y^j)`, one of its three
     `ArcTan`s winds around `0` on `x > 1.075`, and the repair, which given more
     than its budget reaches 2 jumps, leaves all 8 within it (open; the trace
     reports them). And
     `Integrate[(3 - x^2)/((1 - x^2) (x^4 - 6 x^2 + 1)^(1/4)), x, Method -> "Trager"]`
     is `ArcTan[4 x y/(y^4 + (1 + x^2) y^2)] + Log[...]/2` (`y` the radical),
     continuous where the former `ArcTan[8 x y/(...)]/2` jumped at `x = +-0.330, +-2.478`.
     A summand `I k Log[u]` (`k` real) whose argument `u = A + I B` has constant
     modulus (`A^2 + B^2` constant, the radicals real atoms; on a plane curve,
     modulo the curve) is real, and is written `-k ArcTan[B/A]`, then repaired like
     any other (fix C13, unreleased): the general-curve and orbit constructions never
     pass through the real form, so `Integrate[Together[D[ArcTan[Sqrt[x^2 + 1] Sqrt[x^2 + 2]], x]], x, Method -> "Trager"]`
     was `(-I/2) Log[(1 + 3 x^2 + x^4 - 2 I Sqrt[1 + x^2] Sqrt[2 + x^2])/(3 + 3 x^2 + x^4)]`
     and is now `-ArcTan[2 Sqrt[1 + x^2] Sqrt[2 + x^2]/(1 + 3 x^2 + x^4)]/2`, and
     `Trager\`TragerIntegrateCurve[Together[-D[c, x]/D[c, y]/(1 + y^2)], {c, y}, x]`
     (`D[ArcTan[y], x]` on `c = 0`) is an `ArcTan` on `y^2 = x^3 + 1`,
     `y^3 = x^2 + 1`, `y^3 + x y = x^2 + 1`, `y^3 + y = x`.
     **Logarithms over an imaginary quadratic field (unreleased).** An involution
     or uniformiser over `Q(I Sqrt[2])` or `Q(I Sqrt[3])` makes the reduction write
     `c Log[A + I B]` outside any `RootSum`. The presentation put in real form only
     what it expanded out of a `RootSum`, so such an answer stayed complex:
     `Integrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x, Method -> "GeneralisedGoursat"]`
     (two of its three involutions are over `Q(I Sqrt[2])`) had 596 leaves with `I`
     and `Sqrt[2]`. `goursat/Present.m` now adds two candidates, verified like the
     others:
     - **C**, the formal real part of the summands outside the `RootSum`s
       (`Trager\`Private\`realForm`), then combined as before (`presentLogsRaw`);
     - **D**, each family of `Log` and `ArcTanh` terms with coefficients that are
       rational multiples of one another merged into one logarithm, the product of
       the arguments formed in `Q[x][y]/(y^n - R)` (`ggMergeLogFamilies`; the
       polynomial content of each partial product moved to a pool of rational
       logarithms, a negative power of `a + b y` written with its conjugate), then
       written canonically (`Trager\`Private\`canonicalLogands`, which finds the
       square `r h^2`). D is kept only when the imaginary part of the answer has no
       more jumps on the real domain of `f` than before (`clImJumps`).
     - **Canonical logands without gcd arithmetic (2026-12-29).** The tower normal
       form of a logand or an `ArcTan`/`ArcTanh` argument (`clTowerReduce`, behind
       `clReduce`) no longer runs Together and `PolynomialExtendedGCD` over
       `Q(x, atoms, y)`, with each constant atom (`2^(1/3)`, `7^(1/6)`, `Sqrt[3]`) an
       independent variable. The element is written `N/D` by fraction arithmetic
       alone. Its denominator is inverted by the adjugate of its multiplication
       matrix in `1, y, ..., y^(n-1)`: `D adj(D) = det M`, using polynomial products
       and reductions by monic relations only, with the atoms kept free. The
       content shared with the norm is then a common factor of polynomials,
       cancelled when a specialisation of the atoms shows one can exist. Only
       after that is the result reduced by the atom relations. Content that
       exists only modulo them is found by Euclid in `K[x]` (`clKContent`). The
       constant of `K` common to both is cancelled by making the denominator's
       leading coefficient rational. An ArcTan argument keeps its spelling when no
       candidate is smaller and it is canonical or a quotient of two elements of
       the function field (`clQuotientArgQ`). The rationalisation over the
       atoms (`clAtomRationalise`) is an adjugate too, capped at a field of degree 8.
       On the cube-root answer of `(3 + 4 x)/((-1 + x - 2 x^2)^(1/3) (-5 - 2 x +
       4 x^2))` the pass took 11.7 s, more than its 10 s budget, so every such
       answer paid the full budget for nothing. It now takes 1.2 s, and the
       GeneralisedGoursat integral went from 10.1 s to 3.3 s.
     - **Jump counts at machine-independent cost (2026-12-29).** `clImJumps`
       evaluated `F` exactly at each sample point, so the arithmetic of the
       radical constants was redone at every point. That took 3.6 s on a
       square-root answer. Now `F`'s constants are made numeric once and each point
       is evaluated at 40 and at 80 digits, with two safeguards that keep the exact
       count. First, the argument of every branch function (`Log`, `ArcTan`,
       `ArcTanh`, `ArcCoth`, a non-integer power of an `x`-term) is chopped when its
       imaginary part is below `10^-30` of its size (`clChopBranch`). An argument
       that is exactly real therefore stays on the side of its cut it takes
       exactly. Second, a point where the two precisions disagree (cancellation
       has used up the digits) is evaluated exactly. The count is that of the
       exact evaluation, and the cost dropped to 0.57 s.
     The x/Sqrt example is now `Log[10001 + 3124 x^2 - 1408 x^3 + 54 x^4 - 128 x^5 +
     20 x^6 + x^8 + y (781 - 528 x + 27 x^2 - 80 x^3 + 15 x^4 + x^6)]/8` (76 leaves,
     `y` the radical), the answer of `Method -> "Trager"`. The four `ArcTanh` of its
     involutions, with coefficients 1/2, 1/4, 1/8 and 1/8, are one logarithm of a unit.
     The combination pass merged `ArcTanh` terms only at equal coefficients, and it
     multiplied logands with the radical as a free symbol, so the product never
     reduced. The second-level cube root `(x^6 - 2 x^3 + 4)/((x^3 - 4) (x^3 - 2)^(2/3)
     (x^3 - 1))` is real (254 leaves: one `ArcTan`, two `ArcTanh`), where it had 397
     leaves and complex logands. An answer whose complex constants sit inside a
     `RootSum` body (a residue field of degree 6 to 18 over `Q(I Sqrt[3])`, the
     second-level and symmetric cube roots of the stress corpora) stays complex.
     Returns:
     - an antiderivative, when the integral is elementary;
     - `partial + Inactive[Integrate][residual, x]` when the remaining integral is
       certified non-elementary (the method symbol returns
       `{"not elementary", partial, residual}`). The residual is not handed to the
       rest of the cascade: an explicit Method runs that method alone, so
       `Integrate[1/(x^3 Sqrt[x^3 - 1]), x, Method -> "GeneralisedGoursat"]` is
       `Sqrt[-1 + x^3]/(2 x^2) + Inactive[Integrate][1/(4 Sqrt[-1 + x^3]), x]` in
       10 ms (until 2026-11-28 the residual went back through the cascade and came
       back as an `EllipticF` term, 0.37 s);
     - unevaluated when undecided, out of shape, or with no elementary part.
     **Parity with GoursatAlgebraic (2026-11-27).** The reduction runs over
     `Q(params)` (the third-kind family `(2 - (k+1) t)/((1 - (k+1) t) (t (1 -
     t)(1 - k t))^(1/3))` closes for symbolic `k` and verifies by
     `PossibleZeroQ` with `k` symbolic, as do the order-3, Klein and
     pseudo-elliptic shapes with parameters). The Integrate stage **defers** the
     rational integrations: a piece is recorded and stands as a placeholder
     until the verdict is known, so an undecided reduction integrates nothing
     (`(2 + x)/((1 + x + x^2) (2 + x^3)^(1/3))`: 24-28 s -> 0.5 s; `(1 -
     x^3)^(1/3)/(2 + x)`: 7-9 s -> 0.1 s, both `$Failed`). A decided answer is
     verified **before** the pieces are integrated, by the chain rule: each
     piece's derivative is `rho(m) m'(t)` (its antiderivative is returned only
     once `P'(m) = rho(m)` is verified), so the derivative of the answer is an
     algebraic function of `(t, y)` put to `PossibleZeroQ`; a piece whose
     integrand is the Galois conjugate of one already integrated (the two
     Hessian-root components) takes the conjugate antiderivative, checked. Over
     `Q(params)` the second level is first run at two parameter values, and when
     both are undecided the parametric chain (whose integrands grow at every
     level) is not attempted: the reduction ends undecided.
     `Integrate\`$GeneralisedGoursatBudget` (default 30 s, `Infinity` for none)
     bounds the method symbol; `GeneralisedGoursat\`$GoursatDebug = True` prints
     each stage's wall time. The package also exports its building blocks
     (`GoursatReduce`, `GoursatIntegrateAlgebraic`, `GoursatVerify`,
     `GoursatHermite`, `GoursatClassify`, `GoursatF0`, `GoursatInvolutions`,
     `GoursatCubicCovariants`, `GoursatQuarticCovariants`, `GoursatDescend`,
     `GoursatCoords`, `GoursatNormalize`, `GoursatRationalIntegrate`).
     `GoursatReduce`'s `"Log"` records write each reduced rational integrand
     `"rho"` in a public symbol (`GeneralisedGoursat\`m` for a conic, `\`u` or
     `\`w` for the cube and fourth roots). When the second level ran the result
     also has `"Level2" -> <|"X", "Y", "R2", "Variables", "Integrand",
     "Reduction"|>`: for a square root `X = H/R`, `Y = T/(R y)` with
     `Y^2 = R2(X)` (variables `GeneralisedGoursat\`X1`, `\`Y1`; `\`X2`, `\`Y2` one
     level deeper), for a cube root `w = H y/R`, `Y = G/R` on
     `Y^2 = 4 w^3 - 27 disc(R)` (`\`W`, `\`V`); `"Reduction"` is the reduction of
     `Integrand dX/Y` on that curve. No symbol of a `Private` context appears in
     the result (`tests/test_goursat_reduce_data.c`).
     Tests: `tests/test_integrate_generalised_goursat.c` (unit) and the nightly
     `tests/test_generalised_goursat_stress.c`, which runs the 1,183 integrals of
     `tests/data/generalised_goursat/` (exported from the research directory by
     `tools/goursat/export_corpora.py`). `tools/goursat/compare.py` writes
     `tests/data/generalised_goursat/REPORT.md`, the comparison with the sympy
     reference and with item 7.
     - **Fresnel stage** (Automatic cascade, after the algebraic-radical
       stages — where Goursat sat before its v0.191 move to the end): a
       Gaussian-phase trig integrand `K Sin[a x^2 + b x + c]` or `K Cos[...]`
       (`a != 0`, `K` free of `x`) closes to `FresnelS`/`FresnelC` by completing
       the square — the trigonometric sibling of the `K E^(a x^2+b x+c) -> Erf`
       recognizer, deterministic and diff-back verified
       (`src/calculus/integrate_fresnel.c`): `Integrate[Sin[x^2],x] =
       Sqrt[Pi/2] FresnelS[Sqrt[2/Pi] x]`, `Integrate[Cos[x^2],x] =
       Sqrt[Pi/2] FresnelC[Sqrt[2/Pi] x]`, and completing-square cases like
       `Sin[x^2+x+1]`.
       Since v0.6662 the stage works in any variable: its answer template
       spelled the variable as the literal symbol `x`, so it declined everything
       else (`Integrate[Cos[t^2], t]` was `Integrate::nonelem`). It also
       reduces two power shapes to that kernel by parts:
       - `K x^p Trig[a x + c]` with half-integer `p`, through `x = u^2`
         (`Sqrt[t] Sin[t]`, `t^(3/2) Cos[3 t]`, `Sin[t]/Sqrt[t]`,
         `Cos[2 t + 1]/t^(3/2)`);
       - `K x^(2m) Trig[a x^2 + c]` (`t^4 Cos[3 t^2 + 1]`, `Sin[t^2]/t^2`).

       These used to fall through to ParallelMixedSpecial, which spent ~11 s
       declining each one before a later stage closed it in an `Erfi` form. They
       now close in milliseconds, diff-back verified.
  8. `Integrate\`Weierstrass[f, x]` — rational functions of the trig kernels
     `Sin/Cos/Tan/Cot/Sec/Csc[x]` (or hyperbolic `Sinh/Cosh/.../Csch[x]`) with a
     kernel in a denominator; continuous `Tan[x/2]` / `Tanh[x/2]` substitution
     (Jeffrey & Rich 1994).  Its entry first applies the **reduction formula** to a
     pure power `c Sec[x]^n` / `c Csc[x]^n` (`n ≥ 3`):
     `∫Secⁿ = Secⁿ⁻² Tan/(n−1) + (n−2)/(n−1) ∫Secⁿ⁻²` (Csc analogue) — the one
     trig-power family that previously spun past any budget in `DerivativeDivides`
     (`Integrate[Sec[x]^4, x] → 2/3 Tan[x] + 1/3 Sec[x]^2 Tan[x]`, instant).  Runs ahead of `DerivativeDivides`: it is
     domain-specific, deterministic, correct by construction, and yields a real,
     continuous antiderivative rather than a complex-logarithm form.
  9. `Integrate\`DerivativeDivides[f, x]` — substitution `u(x)`; in the
     cascade the quiet, branch-correct **direct quotient** strategy only.
  10. *(Removed in v0.163.)* `Integrate\`RischNorman` (Bronstein's parallel-Risch
     pmint heuristic) and `Integrate\`RischNormanBlake` (its generalisation to a
     **simple radical extension** `L = K(y)`, `y^m = q(x)`, after S. Blake,
     *Parallel Integration over Simple Radical Extensions*) were removed;
     `Integrate\`ParallelMixedTower` below subsumes both — the transcendental case
     and the simple radical, in a mixed tower (Blake, *Part II*).
  11. `Integrate\`RischTranscendental[f, x]` — the **recursive** transcendental
     Risch algorithm; adds
     closed forms the earlier stages missed.  Correct by construction (no
     differentiation check).  Handles logarithmic polynomials and the
     special-function cases below (Erf, ExpIntegralEi, LogIntegral, PolyLog).
     Its single-extension cases (fractional Rothstein-Trager log-part, Hermite,
     hyperexponential) are decision procedures over the field `C(x)(t)` for the
     kernel `t = Log[u]` or `E^u`, so each first checks — via `rt_is_ratl_in_xt`
     — that the kernelized integrand is genuinely rational in x and t; an
     integrand with a transcendental coefficient of x (`Sin[x]/Log[x]`,
     `Sin[x]/(1+E^x)`, `Gamma[x]/Log[x]`) lies outside that field and is
     **declined**, never mis-certified (this previously produced a wrong `0`).
     Its Risch differential equation is solved by Bronstein's rational one-step
     (SPDE) reduction (polynomial-gcd time, no undetermined-coefficient
     blow-up), closing high-degree `R(x) e^x` forms and — via the
     exponential special-denominator Laurent ansatz and an exact
     tower-variable verification — nested exp/log towers such as
     `∫((e^x−x²+2x)/(x²(x+e^x)²)) e^((x²−1)/x + 1/(x+e^x)) dx = e^(−x+1/(e^x+x)+(x²−1)/x)`
     and `∫(1/(x log(1+e^x)) − …) dx = log(x)/log(1+e^x)`.  Also closes
     polynomial × `Log` with an irreducible-quadratic argument (a new `ArcTan`
     in the answer, e.g. `∫(x⁵−1) log(x²−x+1) dx`), Q-linearly **dependent**
     logarithms (`∫(log(x/(1+x))+log(1+x))/x = log(x)²/2`), mixed **tangent + log**
     towers (`∫12x⁴+5x⁴ log(x¹²cos x)−x⁵ tan x = x⁵ log(x¹²cos x)`), and deeper
     nested exponentials — including a constant-plus-rational inner exponent
     (`∫… = x e^(x e^(1+1/x))`) and a nested exp inside a circular kernel
     (`∫e^(e^x)(1+x e^x) cos(x e^(e^x)) = sin(x e^(e^x))`).  A **single-kernel**
     integrand that the flat single-extension cases decline is then integrated by
     the same one-extension field recursion that serves deeper towers, verified
     exactly in the tower variables. This covers a proper part in `t` plus a
     `k`-part whose integral is a **new logarithm over k**, which used to stay
     unevaluated although `Risch\`ElementaryIntegralQ` said `True`:
     `∫ 1/(1+x) + 1/(x(1+log x)) dx = log(1+x) + log(1+log x)`, and
     `∫ 1/(1+x) + e^x/(1+e^x) dx`. An exponential one also surfaces its partial
     log part: `∫ (1+x+2e^x)/((1+e^x)(x+e^x)) dx = x − log(1+e^x) + ∫ dx/(x+e^x)`.  Arithmetic warnings
     from transient internal singular expressions are muted (as in Mathematica).
     When the integrand carries an inverse-trig factor it is exponentialised to
     complex logs; the real reconstruction renders the arctangent part in the
     clean **one-argument** `ArcTan` (not the two-argument `Arg`/`atan2` form
     `ArcTan[1, u]`), so `∫x^(5/2) ArcTan[√x] = (−6x+3x²−2x³+6 log(1+x)+12 x^(7/2) ArcTan[√x])/42`
     and `∫ArcTan[x] = x ArcTan[x] − ½ log(1+x²)`.
  12. `Integrate\`CRCTable[f, x]` — CRC integral table lookup (lazy-loaded
     from `src/internal/CRCMathTablesIntegrals.m` on first call).  Integer-power
     reduction rules cover all six circular and six hyperbolic functions
     (`Sin/Cos/Tan/Cot/Sec/Csc` and `Sinh/…/Csch`, argument `a x`), their
     products (`Sinh^m Cosh^n`), canonical-head reciprocal products
     (`Csc^m Sec^n`, `Csch^m Sech^n`), mixed tangent/secant powers
     (`Tan^m Sec^n`, `Cot^m Csc^n` and hyperbolic analogues — the canonical form
     of `Sin^m/Cos^n` quotients), `E^(a x)` times circular or hyperbolic
     powers (the hyperbolic case guards the `a = n b` resonance), and
     polynomial × hyperbolic (`x^n Sinh/Cosh`, `x Sinh^m`, `x/Sinh^n = x Csch^n`).
  13. `Integrate\`ParallelMixedTower[f, x]` — the parallel
     (Risch-Norman) integrator over a **simple radical in a mixed transcendental
     tower** (S. Blake, *Parallel Integration over Simple Radical Extensions II:
     Mixed Towers*), a Wolfram-language package
     (`src/internal/mixed/ParallelMixed.m`, lazy-loaded on first use).  Integrands
     built from rational operations, one square root `y^m = q`, pure roots that
     flatten (Lemma 3.2), and `Log`/`Exp`/`Tan` of field elements — the radical may
     sit anywhere in the tower (the "mixed" case), and generators above it may
     differentiate through `y`.  A special denominator prime is split into its
     linear factors over the algebraic closure when a single logand does not
     close the integral (SplitSpecials, Theorem 6.1) — e.g. `Sqrt[Tan[x]]`, whose
     `1 + u^4` (with `u = Sqrt[Tan[x]]`) needs distinct coefficients on its four
     factors over `Q(i, Sqrt[2])`.  Every returned antiderivative passes a hard
     verify-or-decline gate — `PossibleZeroQ[D[F, x] - u f, Assumptions -> x ∈
     Complexes]` for a global unit `u ∈ {1, -1, I, -I}` (described below), so x
     is sampled off the real line too — and a mis-realised result declines
     rather than escaping as a wrong answer.  The package's public functions
     and its introspection (`ParallelMixed`ParallelMixedData`) are described in
     [The ParallelMixed` library](#the-parallelmixed-library) below.  As of v0.192 a nested radical whose
     radicand is a genus-0 conic in the tower generators (e.g. `Sqrt[x + Sqrt[x]]`,
     whose radicand is `Sqrt[x]·(1 + Sqrt[x])`) is kept **fused** as the simple
     radical rather than split into a product of independent radicals
     (`Sqrt[a b] = Sqrt[a] Sqrt[b]` holds only for `a, b > 0`), so the
     antiderivative is faithful at negative and complex arguments too, not merely
     on the integrand's real domain; the branch-unsafe split is still used where it
     is genuinely needed to lower the genus of a higher-degree radicand.  A root
     nested on the tower's conic `y^2 = q` (v0.6097: `Sqrt[x^2 + x Sqrt[x^2 - 1]]`,
     `Sqrt[Sqrt[a^2 x^2 + b] + a x]`) parametrises the conic **first** (Euler's
     substitution), so the nested root becomes the single radical over `Q(w)`;
     splitting a generator factor off its base first had flattened `x = u^2` and
     turned the conic into a quartic.  The Euler step takes the square root of a
     parametric leading or constant coefficient (`Sqrt[a^2] -> a`,
     `Sqrt[(a + b)^2] -> a + b`; only `alpha^2 = a2` matters, not a sign).
     Several flat radicands the tower cannot fold into one radical (v0.6099) are
     split into Kummer pieces `g M` (`M` a radical monomial, one per class modulo
     `C(x)^*`), each integrated through one radical `P` with `M = kappa P`
     (`kappa` a locally constant root of unity) and written back through `M`; a
     piece proven non-elementary certifies the whole integrand.  Since v0.6103
     the split lives in `src/internal/mixed/KummerRadicals.m`, shared with
     `Method -> "Trager"` (which integrated one radical only and declined a
     compositum): each piece goes to Trager first -- complete for one radical over
     Q, it certifies m >= 3 pieces this method cannot -- and the split runs before
     the tower (Euler towers over a compositum could reach a genus-3 curve where
     the split leaves `(x^2 - 1) Sqrt[1 + x^2]`); the pieces return to this method
     when the tower cannot be built.  Two different monomials in one Kummer class
     are separate pieces, and a non-elementary piece there is no certificate.
     **Conics over Q(params)** (v0.6106): a conic radicand with parameters in
     its coefficients (`Sqrt[a x^2 + b x + c]`) is parametrised before any
     analysis over the curve, through a point `{g0, Sqrt[q(g0)]}` over
     `Q(params)(Sqrt[q(g0)])` when no rational point exists; the single
     generator `w` is rescaled to `d/dw` (Lemma 3.4, now also with no curve), so
     the integral is a rational one in `w`, done with the radicals of the
     parameters as indeterminates (quadratic pole primes only are solved for
     their roots, radicands factored; higher-degree primes and residue values
     like `Sqrt[-b c^2]/(2 b c^2)` go through the residue field, with the gcd
     over `K(s)`, `s^2 = v`, taken by `ExtGCD`).  Only an answer verified by
     `PossibleZeroQ` is returned; no certificate is issued over `Q(params)`.
     **Norm-search logands over Q(params)** (v0.6110): the units u = a + b y
     with N(u) = c p^k may have coefficients and norm constant in
     `Q(params)` (before, only a numeric c was kept). Every radical of a
     parameter is written in one convention, `PowerExpand` on the factored
     radicand (the one the y-values of places already used):
     `Sqrt[-2 a b] -> I Sqrt[2] Sqrt[a] Sqrt[b]`. Then constants that come out
     of separate `Solve` calls lie in one field `Q(params)(Sqrt[a], Sqrt[b], ...)`,
     and a relation between them is an identity there rather than true in only
     part of parameter space. The vanishing order of a unit at an unramified
     place is read from its norm, without the sheet sign against the principal
     root. Shapes (k, db) are searched lazily, stopping at the first unit that
     realises the residues. `(a x^2 - b)/((a x^2 + b) Sqrt[a^2 x^4 + b^2])` is
     answered in 1 s:
     `I/(2 Sqrt[2] Sqrt[a] Sqrt[b]) (Log[-I Sqrt[2] Sqrt[a] Sqrt[b] x - y] - Log[-I Sqrt[2] Sqrt[a] Sqrt[b] x + y])`.
     When one radical of the integrand normalises to several
     (`Sqrt[x (a^2 x^2 + b^2)] -> Sqrt[x] Sqrt[a^2 x^2 + b^2]`), each gets its own
     own-radical candidate with the others principal. The keys are taken on
     radicands in the original variables, so a radicand that a later flattening
     rewrites still finds its own root:
     `(a x - b)/((a x + b) Sqrt[a^2 x^3 + b^2 x])` comes back through
     `Sqrt[a^2 x^3 + b^2 x]/Sqrt[x]`.
     **Monomial and two-point Kummer substitutions** (v0.6112), for a root of
     degree >= 3 with rational radicands; each is literal both ways, so no
     branch is chosen:
     - x = u^k when a power x^(p/k) sits inside a radicand (x^(p/k) -> u^p is
       exact for principal powers);
     - the two-point Kummer parameter. When f = R(x) P with
       P^q = c (x - al)^n1 (x - be)^n2 prod (x - ga)^(q m), n1 + n2 = q r and
       gcd(n1, q) = 1 (two branch points, genus 0), psi = Q^u M^v (Bezout
       u n1 + v q = 1) satisfies psi^q = c^u M exactly, so x and P are
       rational in psi. One finite branch point is the same with the other at
       infinity (M = x - al): 1/(u^5 (a + b u)^(2/3)) is rational in psi. An
       image that u = w^j reduces is reduced and offered this parameter before
       it is handed on. The rational image goes to `BronsteinRational` first;
     - x = 1/w, then u = w^k. A radicand B(1/w) = w^s B0(w) is written
       w^(s e) B0^e, and the back map reads B0^(1/q) as the literal radical
       times w^(-s/q).

     Answers come back through the integrand's own radicals. Examples:
     `(a/x + b)^(1/3) (c/x + d)^(2/3)`, `x^(4/5) (a/x^(4/5) + b)^(5/4)`,
     `(a Sqrt[x] + b)^(2/3)/(c Sqrt[x] + d)^(2/3)`, `(a x^4 + b x^3)^(1/4)`,
     `x^4/(a x^4 + b)^(5/4)`, `x^(4/3)/(a Sqrt[x] + b)^(2/3)`.
     **Substitution pre-pass** (v0.6105): a radical of a transcendental kernel
     changes the variable -- `u = Sin x` with `y = Cos x` as the algebraic
     generator (`Sqrt[Sin[x]] -> Sqrt[u]/Sqrt[1 - u^2]`), `u = E^x` for
     hyperbolic and exponential radicals, `x = u^k` for `Tan[Sqrt[x]]`, `x = E^u`
     for radicals of `Log[x]`, `x = Tan[u]` (exponential form) for radicals of
     `ArcTan[x]` -- and a root nested over a conic in `X = x^k`
     (`(x^3 + Sqrt[x^6 - 1])^(1/3)`) is parametrised by that conic's Euler
     parameter `w`, with `x = X(w)^(1/k)` a flat radical over `Q(w)`.  Each
     substitution is a differential-field isomorphism, so a certificate for the
     image (Trager first when it is algebraic) certifies the integrand; an answer
     maps back (`y -> Cos[x]`, never `Sqrt[1 - Sin[x]^2]`) and is verified in `x`.  When the
     principal surface fails the gate, the surface written through the
     integrand's **own radicals** is tried (v0.6102: every back rule -- the
     simple radical, each flattened root, a conic's radical behind an Euler
     step -- whose radicand came from one integrand radical `c = A b^(1/k)` is
     read as `c/A`, which is `b^(1/k)` on the integrand's branch everywhere; a
     radical behind an Euler step is recorded in its original form, since its
     image `Sqrt[R(w)]` can sit exactly on the cut over a real interval).  A
     non-elementary case or a
     not-yet-ported case declines cleanly (never a wrong answer).  Time budgets
     (v0.6087): in the Automatic cascade three wall-clock backstops apply --
     `ParallelMixed`$ParallelMixedTimeBudget` (45 s, the solve; past it
     `{"failed", "time budget exceeded"}`), `$ParallelMixedVerifyBudget` (15 s,
     the `PossibleZeroQ` verification; past it the answer is declined) and `$RewriteBudget` (30 s, the real-form rewrite
     of the logarithms) -- so the stage can never hang an interactive
     `Integrate`.  An explicit `Method -> "ParallelMixedTower"` (or
     `Integrate\`ParallelMixedTower[f, x]`) Blocks all three to `Infinity`: the
     method runs until it decides, and any limit is the caller's own
     `TimeConstrained`.  Every explicit answer is therefore verified to completion
     (an exhausted verify budget used to accept the antiderivative as the
     principal branch unverified).  **Every answer is an antiderivative for
     all complex x** (v0.6093), decided by `PossibleZeroQ[D[F, x] - u f]` alone
     for one global unit `u ∈ {1, -1, I, -I}` (the other root of `y^2 = q`, or
     `Sqrt[q] = I Sqrt[-q]`); a surface whose sign flips between regions is
     declined (it used to be accepted, after numeric sampling, as "the
     principal-branch answer, valid on each real component"), and so is a
     verification that exhausts its budget.  There is no option to skip or weaken
     the check (`ParallelIntegrateMixed` no longer declares the never-read
     `"Verify"` option).  Acceptance is on positive evidence only
     (v0.6089): a verified unit factor, dependence on x, no `Hold`, and no escaped
     Module local (a `Temporary` symbol other than a `Function`'s bound variable or
     the integration variable, which the u = x^k pre-pass names with `Unique`; v0.6098).
     A `$RecursionLimit` overflow inside the method, which does not abort but
     degrades evaluation, gives `{"failed", "internal error: $RecursionLimit
     exceeded"}` -- never an answer or a certificate.
     Cascade-gated to skip pure rational functions (BronsteinRational's job)
     and, as of v0.191, pseudo-elliptic `F/R^p` integrands (a fractional power
     of a degree-≥3 polynomial), which are the following Goursat stage's
     exclusive domain and on which the tower search only grinds before declining.
  14. `Integrate\`GeneralisedGoursat[f, x]` (`GoursatAlgebraic` until
     2026-11-28) — runs **last** (moved here in v0.191; described as item 7b
     above), the deterministic pseudo-elliptic
     specialist that closes the `F/R^p` integrands the general stages leave.
  15. `GRTable` (v0.6493) — the Gradshteyn & Ryzhik table (see
     [Integrate`GRTable](#integrategrtable) below), after every other stage,
     the ParallelMixedSpecial and Roach Meijer G tails included: a reference
     table is the fallback, so an integrand any algorithm closes keeps that
     algorithm's form.
  If every stage gives up the call bubbles back unevaluated.
- `Method -> "<name>"` option (3rd argument) bypasses the cascade and
  dispatches strictly to a single subroutine, with no fallback. For
  `"Trager"`, `"TragerKauers"`, `"Groebner"`, `"Bertrand"`, `"Bronstein"`,
  `"GeneralisedGoursat"` and `"Roach"` the method also stays inside its own
  algorithm (v0.7023): a rational part is integrated by `"BronsteinRational"`
  alone, a polynomial part term by term, Bronstein's kernel substitutions skip
  their shortcut through the cascade, and Roach's integration by parts finds
  its antiderivative by Roach's indefinite method. The packages read
  ``Integrate`PinnedMethodQ[]`` (True while the innermost `Integrate` call was
  pinned); ``Integrate`PinnedCascadeCount[]`` counts the Automatic `Integrate`
  calls a pinned method makes. ``Integrate`InsideQ[]`` is True while any
  `Integrate` call (indefinite or definite) is being evaluated: a method's own
  entry point called outside it (`Trager`TragerIntegrate` at the prompt) is a
  pinned request of the method (attributes `Protected`). Other methods still hand sub-integrals to the
  Automatic cascade (DerivativeDivides' substituted integrand, the
  radical substitutions' rational integrand, Newton-Leibniz' antiderivative):
  - `"Automatic"` — default cascade above.
  - `"BronsteinRational"` — `Integrate\`BronsteinRational[f, x]`.  The list
    form selects the algorithms of Bronstein, *Symbolic Integration I*, ch. 2:
    `Method -> {"BronsteinRational", "Hermite" -> h, "LogPart" -> l, "RealForm" -> r}`
    (each sub-option optional, `Automatic` by default; the same rules are
    accepted as trailing options of `Integrate\`BronsteinRational`):
    - `"Hermite"`: `"Linear"` (Mack's linear version, §2.2), `"Quadratic"`
      (the original quadratic version, §2.2) or `"HorowitzOstrogradsky"`
      (§2.3, one linear system).  Native FLINT (`fmpq_poly`, `fmpq_mat`) for
      rational coefficients; parameters and algebraic numbers use the Expr
      implementation of the linear version whatever is chosen.
    - `"LogPart"`: `"LazardRiobooTrager"` (§2.5, subresultants),
      `"RothsteinTrager"` (§2.4: the resultant factored over Q, then
      gcd(D, A - a D') over each Q(a)) or `"Czichowski"` (§2.6: the reduced
      lex Gröbner basis of (D, A - t D'), x > t, on the in-tree FLINT
      engine).  RothsteinTrager is native for rational coefficients and falls
      back to LazardRiobooTrager otherwise.  Czichowski does not fall back: its
      theorem is stated over Q here, so a piece with a coefficient outside Q
      (a parameter, `Sqrt[2]`, `I`) emits `Integrate::czdec`, naming the piece
      and the reason, and the integral stays unevaluated.  The basis and the
      `{Q_i, S_i}` pairs themselves are `Integrate\`CzichowskiLogPart`.
    - `"RealForm"`: `"Rioboo"` (the real form for quadratic residue factors and
      the sparse/biquadratic/palindromic shapes, else a RootSum), `"LogToReal"`
      (Bronstein's general LogToReal, §2.8: the exact roots of every residue
      factor (FLINT `qqbar`), `a Log[S(a, x)]` for a real root and
      `u Log[A^2 + B^2] + v LogToAtan(A, B)` for `u + I v`, by Rioboo's
      continuous LogToAtan; a coefficient past a quadratic surd is written as a
      `Root` object) or `None` (no real form: `Sum RootSum[Q_i, # Log[S_i] &]`,
      every residue factor of degree >= 2 kept as a RootSum, a rational
      residue written `c Log[S(c, x)]`, and no pair of Logs folded into an
      `ArcTanh`).  `Automatic` is `"Rioboo"`: on benchmark 266 the
      general LogToReal (in radicals, kept only when smaller) never produced a
      smaller answer than the shape dispatch or the RootSum the reference
      keeps, and only cost time.  A real form exists only over a real
      coefficient field (residues closed under conjugation): with a non-real
      coefficient (`I`) every `"RealForm"` gives the complex log sum over the
      residues, written out when each residue factor has degree at most 2
      (a factor of higher degree keeps the RootSum over the denominator's
      roots, closed in radicals only for the quadratic/biquadratic shapes).
      The algebraic-constant pass writes a residue back in radicals only as a
      square-root tower: never by the cubic or quartic formulas (a constant
      already carrying such a root excepted), whose casus-irreducibilis forms
      are large and sit on branch cuts through cancelling imaginary parts.
    The `Automatic` choices were measured on all 36 combinations over
    benchmark 266 (`benchmarks/266-rational-integration/REPORT.md`,
    "Algorithm grid"): `"Hermite" -> "Linear"` (the three variants are within
    noise of each other); `"LogPart"`: RothsteinTrager over Q while every
    irreducible residue factor has degree at most 8, else Czichowski (4-5x
    faster than either alternative on the high-degree irreducible families),
    else LazardRiobooTrager (parameters, radicals, Root coefficients);
    `"RealForm" -> "Rioboo"`.  The explicit `"LogToReal"`
    declines (to `"Rioboo"`) for a residue factor of degree above 6 or with
    coefficients past 256 bits, where exact root arithmetic cannot be
    interrupted; Automatic's radical form is tried only up to degree 4.
    **Smallest field.** Under `"Rioboo"` / Automatic the residue pairs
    `(Q_i, S_i)` of a piece are closed one at a time: the shape dispatch, the
    linear closer, then Bronstein's LogToReal when every coefficient of the
    real form is rational or a quadratic surd (the roots of Q_i in radicals of
    degree at most 2: `(4 - 4 x + 4 x^2 - 4 x^3)/(x^4 - 2 x^3 + 6 x^2 + 10 x +
    5)`, a quartic split over Q(Sqrt[5]) with no dispatch shape, comes out in
    `Sqrt[5]` ArcTans and Logs), and otherwise the
    pair's own `RootSum[Q_i, # Log[S_i] &]`.  Cubic and quartic formulas
    (Cardano, Ferrari) and the trigonometric forms of cyclotomic roots are
    not used: `1/(x^3 + x + 1)` in Cardano radicals is 320 leaves against the
    RootSum's 29.  One pair left as a RootSum no longer sends
    the whole piece to the RootSum over the roots of its denominator:
    `Integrate[1/(x^7 + 1), x]` is `1/7 Log[1 + x] + 1/7 RootSum[1 + #1 + ... +
    #1^6 &, Log[x + #1] #1 &]`, and `(x^3 + 2)/(x^6 - 3 x^4 + 3 x^2 + 7)` keeps
    its `ArcTan[x]` beside a RootSum over its quartic residue factor (73
    leaves; 1065 of complex radicals before).  When the piece is one residue
    factor of the denominator's own degree the two fields coincide, and the
    shorter spelling is kept (`1/(x^3 + x + 1)` stays `RootSum[1 + #1 + #1^3 &,
    Log[x - #1]/(1 + 3 #1^2) &]`); a real elementary form of the denominator's
    RootSum (the palindromic quartic) is asked for first and preferred to a
    RootSum, at the cost that fallback always had.
    **Field-degree bound (Automatic).** The real form of a pair `(Q, S)`,
    `d = deg Q`, has its coefficients in `K(a, conj a, I)` (a real subfield),
    of degree at most `N = 2 d (d - 1)` over the coefficient field `K`, so in
    reduced radicals it is at most about `N` times the spelling of the pair's
    RootSum (measured: 3-9x on the explicit forms the dispatch is meant for,
    under `N = 24` for a quartic).  Under `"RealForm" -> Automatic` an explicit
    form of a pair (shape dispatch, LogToReal in radicals, or the
    denominator-root form for the whole piece) past that bound is nested-radical
    swell, not the answer in its field, and the pair keeps its RootSum: the D4
    residue factor `1 - 539136 z^2 + 74386833408 z^4` with a log argument cubic
    in the variable was written out at 142 733 characters (450x the RootSum)
    and then reduced by RootReduce in the splitting field for 65 s, to 757
    leaves; it is now its 54-leaf RootSum in 1.7 s.  Each pair is dispatched
    once.  An explicit `"RealForm" -> "Rioboo"` still writes the form out.
    An invalid sub-option value (`"Hermite" -> "Bogus"`) emits
    `Integrate::bdmtdopt`, naming the accepted values, and leaves the call
    unevaluated, in the `Method` list and as a trailing option of
    `Integrate\`BronsteinRational` alike.
    `Integrate[(x^4 - 3 x^2 + 6)/(x^6 - 5 x^4 + 5 x^2 + 4), x, Method ->
    {"BronsteinRational", "LogPart" -> "Czichowski", "RealForm" -> None}]` is
    `RootSum[1 + 4 #1^2 &, Log[-3 x + x^3 - 4 #1 + 2 x^2 #1] #1 &]`
    (Bronstein's example 2.6.1); with `"RealForm" -> "LogToReal"` it is
    Rioboo's continuous `ArcTan[x] + ArcTan[x^3] + ArcTan[(x - 3 x^3 + x^5)/2]`.
  - `"DerivativeDivides"` — `Integrate\`DerivativeDivides[f, x]` (direct **and**
    the more thorough Eliminate/Solve branch search).  The list form
    `Method -> {"DerivativeDivides", "Substitution" -> u}` **pins** the kernel
    `u(x)`: instead of collecting and trialing every `x`-dependent subexpression,
    only that one substitution is attempted (still both strategies, still strict
    — no fallback to other kernels if `u` does not close the integral). E.g.
    `Integrate[Sqrt[x]/(1 + Sqrt[x]), x, Method -> {"DerivativeDivides", "Substitution" -> Sqrt[x]}]`.
    For an exponential kernel `u = E^(c x + d)` the explicit method also
    substitutes `x = (Log[u] - d)/c` into what the direct quotient leaves, so
    the other powers of the same exponential become powers of `u`:
    `E^x Log[E^(2 x) - E^x - 1]` reduces to `Log[u^2 - u - 1]` and closes.  Only
    the explicit method does this; in the Automatic cascade the later stages
    already close those integrands, with smaller answers.  The inverse has to
    eliminate `x`, not rename it: a reduced integrand that still contains
    `Log[u]` (a bare `x` left over) declines the kernel, and so does an
    Eliminate branch that is the inverse of a `Log[c x + d]` kernel (`E^u` left
    over).  `x -> Log[u]` alone applies to every exponential integrand and
    simplifies none of them; `(1 + 5 x^2 + E^x (1 + 4 x + x^2))/(2 Sqrt[E^x + x])`
    stays unevaluated under the method.
    A power kernel `x^n` also offers its root kernels `x^d` (`d | n`), under
    which `x^n` is read exactly as `u^(n/d)`: `x/Sqrt[1 - x^4]` is the `u = x^2`
    substitution, `ArcSin[x^2]/2` (over `u = x^4` it came back as
    `ArcSin[Sqrt[x^4]]/2`, right only where `Re[x^2] >= 0`), and
    `x^3/(1 + x^8)` gives `ArcTan[x^4]/4`. A kernel that is not a subexpression
    is not searched: `Sin[x]^3` over `u = Cos[x]` needs the pinned
    `"Substitution" -> Cos[x]`.
  - `"LinearRadicals"` — `Integrate\`LinearRadicals[f, x]`.
  - `"QuadraticRadicals"` — `Integrate\`QuadraticRadicals[f, x]`.
  - `"LinearRatioRadicals"` — `Integrate\`LinearRatioRadicals[f, x]`.
  - `"ChebychevAlgebraic"` — `Integrate\`ChebychevAlgebraic[f, x]` (Chebychev
    binomial differential `x^p (a x^r + b)^q`).
  - `"GeneralisedGoursat"` — `Integrate\`GeneralisedGoursat[f, x]` (the root-free
    `.m` rewrite: Hermite reduction, covariant symmetry reductions, second level,
    exact verification, and a certified non-elementary partial answer with an
    inactive remainder; item 7b). It replaced `"GoursatAlgebraic"` on 2026-11-28.
    Its domain is `Q(x, R^(1/n))`: an integrand with any other function of `x`
    (`f[x]/(1 + x^2)`, `Sin[x]/Sqrt[x^3 + 1]`, `x^a/Sqrt[x^3 + 1]`) declines, as
    the structural `ratFunQ` gate in `goursat/Common.m` requires. Before the
    gate, `f[x]/(1 + x^2)` was integrated with `f` treated as a constant. An
    `x`-free call (`g[a]`) is a constant of the field.
  - `"GeneralisedGunther"` — `Integrate\`GeneralisedGunther[f, x]` (added
    2026-12-11, unreleased): Günther's method as an algorithm (S. Blake,
    *Günther's Method as an Algorithm: Integrating Superelliptic Differentials
    by Pullback from the Projective Line*, 2026), a `.m` port of its SymPy
    reference `gunther.py` in `src/internal/gunther/`
    (design notes: `docs/notes/GUNTHER_PLAN.md`). The domain is
    `K(x, R^(1/n))`: one radicand `R`, a polynomial or a rational function of
    `x` (`(P/Q)^(1/n) = (P Q^(n-1))^(1/n)/Q`), any `n >= 2`, over `Q`,
    `Q(params)`, or `Q(theta)` for one radical of a rational or `I`. Each
    eigencomponent `f R^(-m/n)` is integrated as a *reduced sum of Günther
    pullbacks* `u = A/(B y^j)`, `y^n = R`:
    1. a Hermite step (one linear system) leaves simple poles away from the
       branch places (a pole at infinity is moved by `x = c + 1/w`);
    2. the residues `lambda = (n p1)^n/(q1'^n r^m)`, computed modulo each
       factor of the denominator, group the poles into fibre candidates and fix
       `deg u = N d0` up to one integer `N`;
    3. the substitution is reconstructed with no nonlinear system: a Newton
       lift of `W0 = (n p1/(eps q1'))^mu r^nu` to `W^n = beta r` modulo
       `E = prod q^(N eps)` and one extended Euclidean (Padé) scheme of
       `(E, W/r_Z)`, for every set `Z` of roots of `r` where `u` vanishes;
    4. `N`: for `n >= 3` the Riemann–Hurwitz bound
       `N d0 <= (2 gamma - 2 + n s)/(n - 2)`; for `n = 2` the order of
       `[D - sigma D]`, read off as the least `N_p` realised over `GF(p)` at two
       good primes;
    5. the remainder `p1/q1 - Sum c_F` (traces over a residue field by a norm)
       must vanish; the answer is
       `G y^-m + Sum b/(n beta) Sum_{alpha^n = beta} alpha^m Log[g/y - alpha]`,
       written as one `RootSum[rho(#^n) &, ...]` per fibre.
    Polynomial arithmetic over `Q`, `Q[t]/(mu)` and `GF(p)` is FLINT's
    (`FLINT\`PolynomialQuotientRemainder`/`PolynomialFieldGCD`/
    `PolynomialExtendedGCD`, `FLINT\`Resultant`). Every answer is verified
    exactly, `PossibleZeroQ[D[F, x] - f]` with `x` complex, before it is
    returned, and then presented by the radical engine's shared pipeline
    (`GeneralisedGunther\`GuntherPresent` -> `Trager\`Private\`presentable` ->
    `RootSumPresent\``: real `ArcTan`/`ArcTanh`/`Log` terms, ArcTan jumps
    repaired, each rewrite verified again), under a CPU budget of its own (6 s)
    after the method's (`Integrate\`$GeneralisedGuntherBudget`, default 30 s,
    `Infinity` for none):
    `Integrate[(x - 1)/((x + 2) Sqrt[x^3 - 1]), x, Method -> "GeneralisedGunther"]`
    is `-2/3 ArcTan[(3 Sqrt[-1 + x^3])/(-1 + x)^2]` (Günther's own example,
    `u = (x - 1)^2/(2 Sqrt[x^3 - 1])`, `N = 3`). A failure to find a pullback
    is a decline (`Integrate` unevaluated, the method symbol `$Failed`): the
    method decides Günther-integrability, a proper subclass of the elementary
    integrals, and never reports non-elementarity
    (`Integrate[-(x^2 + 1)/((x^3 + 2) (x^3 + 1)^(1/3)), x, Method -> "GeneralisedGunther"]`,
    a sum of two pullbacks with shared poles, declines; GeneralisedGoursat
    integrates it). Also stage "08a+" of the Automatic cascade, just before Trager (see **GeneralisedGunther next** under "Trager and Bronstein in the Automatic cascade").
    The package entry points (load with `LoadModule["gunther/GeneralisedGunther.m"]`,
    or through the method symbol):
    - `GeneralisedGunther\`GuntherIntegrate[f, x]` — the verified antiderivative
      or `$Failed` (unpresented);
    - `GeneralisedGunther\`GuntherReduce[f, r, n, m, x]` (v0.7397: its variable is the
      public `GeneralisedGunther\`z`, and each fibre carries `"OrdersModP" -> {{p, N_p}, ...}`,
      the orders at the primes used) — Algorithm G on
      `f r^(-m/n)` as data: `"Status"` (`"pullback"`/`"no"`), `"Reason"`, the
      Hermite part `"G"`, the `"Fibres"` (`"g"`, `"beta"`, `"b"`, `"N"`, `"d"`,
      `"Z"`, `"MinimalPolynomial"` — over a residue field in the generator
      `GeneralisedGunther\`Private\`gz`), `"Mobius"`, `"Certified"` (the
      `N`-search was certified), `"j"`, the normalised `"r"`, `"m"` and the
      `"Antiderivative"`;
    - `GeneralisedGunther\`GuntherElliptic[f, r, x]` — genus one (`n = 2`, `r`
      a squarefree cubic over `Q`; Section 7): logarithms for the torsion
      fibres, `CarlsonRF` for a first-kind part, and the second- and third-kind
      parts as one `Inactive[Integrate]` term (the core has no `R_D`/`R_J`, and
      no derivative rule for `CarlsonRF`: the verifier uses
      `d/dx R_F(x - e1, x - e2, x - e3) = -1/(2 Prod Sqrt[x - e_i])`); an
      elementary integrand comes back with no special function;
    - `GeneralisedGunther\`GuntherPresent[f, F, x]`, `GuntherVerify[f, F, x]`,
      and `$GuntherDebug` (stage timings to stderr).
    Tests: `tests/test_integrate_generalised_gunther.c` (two suites, `GU_SUITE`);
    the 333-problem stress corpus of the paper's appendix,
    `tests/data/gunther_stress.jsonl` (`tools/gunther/export_corpus.py`), runs
    with `tools/gunther/gunther_stress.py`; benchmark 265 with
    `tools/gunther/bench265.py`.
  - `"LaurentPolynomialReduction"` — `Integrate\`LaurentPolynomialReduction[f, x]`
    (v0.7399): the Laurent polynomial substitution method as an algorithm
    (S. Blake, *The Laurent Polynomial Substitution Method as an Algorithm*,
    Algorithm L), a `.m` port of its
    SymPy reference `laurent_subst.py` in `src/internal/laurent/` (one file per
    section of the paper). The domain is `K(x, R^(1/k))`: one radicand `R`, a
    polynomial or a rational function of `x`, over `Q`, `Q(params)` or with
    algebraic constants. Each eigencomponent is normalised to `f r^(n/m)` (`r`
    an `m`-th-power-free polynomial; the radical is carried in the user's own
    `Power[R, 1/k]`, so every rewrite is an identity on every branch) and
    reduced to `Integral A(u) Q(u)^(n/m) du`, `deg Q` in `{1, 2}`, by a
    substitution `u = S(z)/z^k` that is a Laurent polynomial in a Moebius frame
    `z`. Nothing is searched for:
    1. the pole orders `(k, l)` of `u` at `z = 0, oo` are read off the orders
       `o_0, o_oo` of the integrand, `(o_0 + 1) : (o_oo + 1) = k : l`, or, when
       both are `-1`, off the ratio of two residues (Theorem 3.1); integrality
       tests reject almost every integrand with no reduction before any
       polynomial work;
    2. the substitution is `u = r/z^(wm)` for a linear `Q`, and for a
       quadratic one `S` is the polynomial part of one square root of `r`
       (at `oo` for `k < l`, of the reversal for `k > l`, the constant term
       separately for `k = l`, with the two solutions `+-Sqrt[beta]` of the
       exceptional case over `Q(Sqrt[beta])`; Theorem 4.2);
    3. `A` comes from two remainders modulo `N(X) - U E(X)` (Proposition 5.1),
       polynomials in `U` since `deg N > deg E`;
    4. the reduced integral is rational for `q = 1` (`u = v^m`) and for
       `m = 2` (an Euler substitution, at most one square root of a constant
       adjoined); for `m >= 3` and `q = 2` the odd part of `A` integrates
       through `u^2 = delta + v^m/c` and the even part is a residual on a curve
       of positive genus;
    5. the frames are `x`, `1/x`, `x - c`, `1/(x - c)` and
       `(x - c1)/(x - c2)` for `c` among the rational zeros and poles of the
       integrand (at most five centres, `0` included; Section 7), and the
       radicand as given is tried too when it has repeated factors
       (Remark 2.4).
    The rational integrals are BronsteinRational's. Every answer is verified
    exactly, `PossibleZeroQ[D[F, x] - f]`, and then presented by the radical
    engine's shared pipeline (`LaurentReduction\`LaurentPresent` ->
    `Trager\`Private\`presentable`) under its own CPU budget,
    `Integrate\`$LaurentPolynomialReductionPresentBudget` (default 1 s; `0`
    returns the answer as computed, `Infinity` removes the bound); the method's
    own budget is `Integrate\`$LaurentPolynomialReductionBudget` (default 30 s).
    `Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x, Method -> "LaurentPolynomialReduction"]`
    is `-ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]` (`u = x^2 + 1/x^2`,
    `A = 1/(2 u + 4)`); Günther's `(x - 1)/((x + 2) Sqrt[x^3 - 1])` reduces in
    the frame `1/(x - 1)`. When only the odd part integrates, the answer is
    `F + Inactive[Integrate][g, x]` with `f = D[F, x] + g` verified, and `g`
    the even part as a rational function times the radical (the
    GeneralisedGoursat convention: inactive, so the remainder is not handed to
    the Automatic cascade); with no odd part the method declines. A decline
    (`Integrate` unevaluated, the method symbol `$Failed`) says only that no
    tight Laurent reduction exists in the frames tried, never that the
    integral is non-elementary. Method only: not a stage of the Automatic
    cascade. On the two suites of arXiv:2004.04910 it integrates the same 190
    of 191 and 327 of 384 integrals as the reference. With verification
    included, its median times are 0.012 s and 0.008 s, against the
    reference's 0.154 s and 0.082 s on the same machine. Through `Integrate`,
    with the presentation as well, the medians are 0.12 s and 0.064 s, and no
    integral takes more than 1.2 s (the reference's maximum: 11.8 s and 1.7 s).
    The package entry points (load with `LoadModule["laurent/LaurentReduction.m"]`,
    or through the method symbol):
    - `LaurentReduction\`LaurentIntegrate[f, x]` — the verified antiderivative,
      `{"reduced", F, g}`, or `$Failed` (unpresented);
    - `LaurentReduction\`LaurentReduce[f, x, u]` — per eigencomponent, the
      reduction as data: `"Status"` (`"elementary"`, `"reduced"`, `"none"`),
      `"Frame"`, `"q"`, `"k"`, `"l"`, `"w"`, `"m"`, `"n"`, `"u"` and `"v"` (in
      `x` and the radical, `v^m = Q(u)`), `"Q"` and `"A"` (in the symbol `u`),
      `"Residual"`;
    - `LaurentReduction\`LaurentPresent[f, F, x]` and
      `LaurentReduction\`$VerboseLevel` (the stage trace).
    Tests: `tests/test_integrate_laurent.c`, which also runs both suites
    (`tests/data/laurent/`). The benchmark against the reference is
    `tools/laurent/run_suites.m` (`LR_MODE=integrate` for the full `Integrate`
    path) with `tools/laurent/compare.py`.
  - `"Weierstrass"` — `Integrate\`Weierstrass[f, x]` (no denominator gate: applies
    to any rational function of the trig/hyperbolic kernels of `x`, including
    polynomial trig).
    - *Automatic cascade only (no pinnable name):* immediately before Weierstrass,
      a **linear-argument substitution** stage (`src/calculus/integrate_linarg.c`)
      reduces a rational trig/hyperbolic integrand whose kernels all share one
      non-trivial linear argument `a·x + b` (`a` a non-zero number, `a ≠ 1` or
      `b ≠ 0`, with a kernel in a denominator) via `u = a·x + b` to the bare
      integral `(1/a)·(Integrate[f(u), u] /. u -> a·x+b)`. Since Weierstrass always
      substitutes `Tan[x/2]`, a scaled argument would otherwise be multiple-angle
      expanded into a high-degree `Tan[x/2]` rational; this keeps `Integrate[Sec[3x]^2,
      x] = Tan[3x]/3` clean. Declines on bare arguments and on polynomial trig (no
      denominator kernel), so other integrands are untouched.  "A kernel in a
      denominator" is the Weierstrass gate: a negative power of any base that
      depends on `x`, a bare kernel or a sum of kernels (`1/(5 - 3 Cos[2 x + 1])`,
      which before 2026-11-28 fell through to Weierstrass's `TrigExpand` retry
      and its `Cos[1]`, `Sin[1]` coefficients).
  - `"RischTranscendental"` — `Integrate\`RischTranscendental[f, x]`, the recursive
    transcendental Risch algorithm (`src/calculus/integrate_risch_transcendental.c`).
    A decision procedure over a differential transcendental tower.  (The parallel-Risch
    heuristics `"RischNorman"` and `"RischNormanBlake"` were removed in v0.163 —
    `"ParallelMixedTower"` subsumes both.)  Every answer is checked by
    differentiation (`PossibleZeroQ[D[F, x] - f]`) before the cascade accepts it, and
    `Risch`ElementaryIntegralQ` says `True` only for a verified antiderivative (v0.6589).
    It was believed correct by construction, but the 2026-11-16 review found the
    single-extension ansatz solving for the user's parameters. With parameters present,
    the ansatz identities are now solved as linear systems over Q(params)
    (`rt_solve_ansatz`, v0.6591/v0.6592): the coefficients in the tower variables, then
    `Solve` for the unknowns only. Each site names its unknowns, and every other symbol
    is a constant, including a parameter that appears only inside a tower kernel, such
    as `Log[a + u]`. The unknowns may therefore depend on the parameters, a `{}` means
    inconsistent for generic parameter values, and a solution that binds anything but an
    unknown is rejected. In decide mode a lower integral's new logarithm that equals a
    higher monomial is treated as foreign to the lower field (v0.6592), so
    `Log[u] Log[1 + u]`, `Log[a + u]/u` and `Log[a + u] Log[b + u]` are certified not
    elementary. A log part with algebraic residues of degree ≥ 3 is a RootSum,
    verified by `PossibleZeroQ` (v0.6593): `1/(u (1 + Log[u] + Log[u]^3))` takes
    0.01 s (it was a 27–68 s decline). `Risch`ElementaryIntegralQ` skips the Cherry
    special-function stage, whose answers are never elementary evidence. The flat
    ansatz fallbacks are skipped when the field decision proves the integrand not
    elementary (v0.6599): `TrigToExp[u^5 ArcTan[u]^3]` takes 0.1 s (it was 16–18 s).
    `Risch`RationalSpan` decides Q-linear relations over algebraic constants: a
    unique non-rational solution, `RootReduce`d, is a proof (v0.6599), so
    `E^(Sqrt[2] u) + E^(2 u)/u` and `E^u u^Sqrt[2]/(1 + u)` are certified.
    Since v0.7478 (issue #288) the decision is exact over every constant field the
    known transcendence theorems reach. Algebraic constants are split over a
    primitive element θ (`ToNumberField`): the identity's numerator, reduced modulo
    the minimal polynomial of θ, must vanish coordinate-wise, a system over Q (the
    `iota` split of Q(i) is the case θ = i). A set of transcendental constants that
    is algebraically independent becomes a set of indeterminates: `Pi`, `E^a` and
    `Log[a]` for algebraic `a` on their own, `E^a1, ..., E^ak` with Q-independent
    `a_j` (Lindemann-Weierstrass), and `Pi` with `E^(q Pi Sqrt[d])` (Nesterenko).
    Anything else is undecided (`Pi` with `E` is an open problem). The field
    decision takes the same route: an integrand's independent transcendental
    constants become generic parameters, unless it has a logarithmic kernel or a
    non-`E` exponential, which could make the same constant inside the tower. The
    tower Risch DE runs an exact mode over Q(i)(θ): every canonical form is the
    unique reduced fraction `Sum c_j(vars) θ^j / D(vars)`, written back in a basis
    of products of the atoms, with exact Euclidean division and gcd, and
    `FactorList` over Q(i)(θ). So `E^-Sin[x] Cos[Pi x]^2`, `Sin[x^2] E^-Cos[x]`,
    `E^-Sin[x] Cos[Sqrt[2] x]`, `E^-Sin[x] Cos[Sqrt[2] x] Cos[Sqrt[3] x]` and
    `E^-Sin[x] Cos[2^(1/3) x]` are certified not elementary, and their elementary
    neighbours (`D[E^-Sin[x] Cos[Sqrt[2] x], x]`) are decided `True`.  Cases:
      - rational: delegated to `Integrate\`BronsteinRational`;
      - logarithmic polynomial `P(x, Log[u])`: the recursive primitive-
        polynomial coefficient matching, with a limited-integration oracle that
        folds a would-be new logarithm back into the tower (e.g.
        `Integrate[Log[2 x + 3], x]`, `Integrate[Log[x]/x, x]`);
      - exponential (Laurent) polynomial `sum_i p_i(x) E^(i u)`, `u` polynomial
        in `x`, `i` positive or negative: the powers of `E^u` decouple and each
        `i != 0` term solves the Risch differential equation
        `q_i' + i u' q_i = p_i` by a polynomial ansatz
        (`Integrate[x E^x, x] = (x-1) E^x`, `Integrate[x E^(x^2), x] = E^(x^2)/2`,
        `Integrate[(E^x+E^(-x))/2, x] = Sinh[x]`);
      - Hermite reduction for a repeated pole of `theta = Log[u]` or
        `theta = E^u` (the latter when `D` is coprime to `theta`):
        `Q = H(theta)/Hden(theta) + sum_j c_j Log(g_j)` with
        `Hden = gcd(D, dD/dtheta)`, solved by `SolveAlways` over `theta` and `x`
        (`Integrate[1/(x (1+Log[x])^2), x] = -1/(1+Log[x])`,
        `Integrate[E^x/(1+E^x)^2, x] = -1/(1+E^x)`);
      - a coupled hyperexponential case (a unified ansatz
        `Q = sum_i w_i(x) E^(i u) + H(E^u)/Hden(E^u) + sum_j c_j Log(g_j)` solved
        by `SolveAlways` over `theta` and `x`) that closes mixed
        polynomial-plus-log exponentials such as
        `Integrate[1/(1 + E^x), x] = x - Log[1 + E^x]`, and — with the Hermite
        term `H/Hden` fused in (the `theta`-coprime denominator split into its
        repeated part `Hden = gcd(Dtil, dDtil/dtheta)` and squarefree radical) —
        the repeated / `theta = 0` exponential poles
        `Integrate[1/(1 + E^x)^2, x] = x + 1/(1 + E^x) - Log[1 + E^x]`,
        `Integrate[1/(E^x (1 + E^x)^2), x]`, `Integrate[1/(1 + E^x)^3, x]`;
      - a multi-kernel **sum-of-exponentials** case: an integrand that
        exponentializes to a sum `sum_k p_k(x) E^(W_k)` of NON-commensurate
        exponentials `E^(W_k)` (e.g. the `(1 ± I) x` pair from `E^x Sin[x]`)
        decouples — each term integrates by its own Risch DE
        `q_k' + W_k' q_k = p_k` — closing `Integrate[E^x Sin[x], x]`,
        `Integrate[x E^x Sin[x], x]`, `Integrate[E^(2x) Cos[3x], x]`, ... (via
        the complex exponentials the answer is left in an I-laden `Cosh`/`Sinh`
        form, a `Simplify` opportunity; the diff-back is exactly `0`);
      - nested **logarithmic** and **exponential tower** cases: a rational
        function of a chain of nested logarithms (`Log[x]`, `Log[Log[x]]`, ...) or
        nested exponentials (`E^x`, `E^(E^x)`, ...) is integrated over the tower
        derivation `D = d/dx + sum_i Dt_i d/dt_i` by one unified `SolveAlways`
        ansatz over all tower variables, closing
        `Integrate[1/(x Log[x] Log[Log[x]]), x] = Log[Log[Log[x]]]`,
        `Integrate[Log[Log[x]]/(x Log[x]), x] = Log[Log[x]]^2/2`,
        `Integrate[E^x E^(E^x), x] = E^(E^x)`, ...  The tower cases are
        bounded-ansatz searches and so are diff-back verified (a non-elementary
        integrand declines rather than returning a spurious form); a whole-tower
        rationality gate and a single-kernel nesting gate keep the other cases
        from ever certifying a wrong nested answer;
      - the **genuine one-extension-at-a-time recursion** (Bronstein ch. 5),
        which the flat tower ansatz above cannot express: it builds
        the ordered differential tower (structure-theorem triangularity check) and
        peels one kernel at a time, integrating the polynomial/Laurent part in the
        top kernel *coefficient by coefficient* — each coefficient integral is an
        integration in the LOWER field (the recursion), bottoming out in `C(x)`.
        This closes **mixed exp/log towers** and **rational lower-field
        coefficients** the single-kind flat cases decline, e.g.
        `Integrate[E^x/x + E^x Log[x], x] = E^x Log[x]`,
        `Integrate[Log[1+E^x] + x E^x/(1+E^x), x] = x Log[1+E^x]`,
        `Integrate[1/(x^2 Log[x]) - Log[Log[x]]/x^2, x] = Log[Log[x]]/x`; diff-back
        verified, so non-elementary mixed integrands (`E^x Log[x]`) decline.  A
        **proper rational part** at a logarithmic top level (a genuine `t_n`-pole)
        is integrated by tower **Hermite reduction + Rothstein–Trager**
        (`H(t)/Hden + sum_j c_j Log(g_j)`, `Hden = gcd(den, d den/dt_n)`, constant
        residues), closing `Integrate[1/(x Log[x] (1+Log[Log[x]])^2), x] =
        -1/(1+Log[Log[x]])` and `Integrate[1/(x(1+Log[x])) + E^x, x] = E^x +
        Log[1+Log[x]]` (a non-constant residue declines).  For an **exponential**
        top level the Laurent and log parts couple, so a proper `t_n`-pole is closed
        by a unified coupled-hyperexponential ansatz over the tower derivation, e.g.
        `Integrate[(2 Log[x]/x) E^(Log[x]^2)/(1+E^(Log[x]^2)), x] =
        Log[1+E^(Log[x]^2)]`.  The exponential Laurent step solves a **field Risch
        differential equation** `q_i' + i w_n' q_i = p_i` in the lower field for each
        power; a `q_i` that is rational there — with an arbitrary denominator, by the
        RDE denominator theorem `q_i = h/Denominator[p_i]` with `h` a bounded
        polynomial — is found, closing
        `Integrate[(2/x - 1/(x Log[x]^2)) E^(Log[x]^2), x] = E^(Log[x]^2)/Log[x]`
        (`q = 1/Log[x]`) and
        `Integrate[(2 Log[x]/(x(1+Log[x])) - 1/(x(1+Log[x])^2)) E^(Log[x]^2), x] =
        E^(Log[x]^2)/(1+Log[x])` (`q = 1/(1+Log[x])`, non-monomial denominator).
        A structural pre-pass re-splits an **evaluator-merged exponential monomial**
        `E^(a+b) -> E^a E^b` (the evaluator folds `E^x E^(E^x)` into `E^(x+E^x)`,
        whose exponent carries the foreign kernel `E^x` and breaks tower
        independence), restoring the independent basis `{E^x, E^(E^x)}` and closing
        `Integrate[E^x E^(E^x)/(1+E^(E^x)), x] = Log[1+E^(E^x)]` (the non-elementary
        `E^(E^x)/(1+E^(E^x))` still declines);
      - a trig/hyperbolic front-end (`TrigToExp` -> exponential machinery ->
        `ExpToTrig`) that closes `Sin`, `Cos`, `Sinh`, `Cosh`, `Sin[x]^2`,
        `Sin[x] Cos[x]`, `Tan`, `Tanh`, ...; through the complex substitution
        `Tan`/`Tanh` come out in a correct but I-laden form (e.g.
        `I x - Log[1 + E^(2 I x)] = -Log[Cos[x]]`) that no current simplifier
        reduces to real closed form (a `Simplify` improvement opportunity).
        A structural pre-pass `rt_powers_to_exp` re-exposes a **transcendental
        general power** `b^e` (base `b != e`, non-rational exponent) as a raw
        base-e kernel `E^(e Log b)` — the evaluator collapses `E^(c Log b) -> b^c`,
        so a trig/inverse-trig *of a logarithm* hides its exponential kernels as
        general powers (`Cos[x Log x] -> (x^(I x) + x^(-I x))/2`, kernels
        `E^(±I x Log x)`) and evades every `Exp`/`Power[E, .]`-keyed recognizer.
        Rewriting without going through the evaluator keeps the raw `Power[E, .]`
        spelling the tower collectors/substitution already match, with `Log b` a
        genuine logarithmic sub-kernel; the exponent is split so an
        evaluator-merged polynomial coefficient (`x^2 x^(I x) -> x^(2+I x)`) peels
        back to an algebraic power times the shared primitive kernel `x^(I x)`.
        This closes the elementary mixed log/exp-power towers
        `Integrate[Cos[Log x], x] = (x/2)(Cos[Log x] + Sin[Log x])`,
        `Integrate[Sin[Log x], x] = (x/2)(Sin[Log x] - Cos[Log x])`,
        `Integrate[x^I, x] = (1/2 - I/2) x^(1+I)`,
        `Integrate[x^x (1 + Log x), x] = x^x`, and
        `Integrate[3 x^2 Cos[x Log x] - x^3 (1 + Log x) Sin[x Log x], x] =
        x^3 Cos[x Log x]`; the non-elementary siblings (`Cos[x Log x]`, `x^x`)
        still decline;
      - `K E^(a x^2 + b x + c)` (`a != 0`) → `Erf`/`Erfi` (Gaussian fast-path).
        The rule needs a root `r` of `-a`, and either root gives an antiderivative.
        It takes `PowerExpand[Sqrt[-a]]` when that squares exactly to `-a` and
        brings in no `I`; otherwise it takes `Sqrt[-a]` (v0.7482, issue #293). So
        `Integrate[E^(-x^2/(2 d^2)), x] = d Sqrt[Pi/2] Erf[x/(Sqrt[2] d)]`, no
        longer in terms of `Sqrt[1/(2 d^2)]`, and the integral of the scaled
        Gaussian density over `{-s d, s d}` is `Erf[s/Sqrt[2]]` for every `d`;
      - `g E^f` with `f = p/q`, `q = s^2` a perfect square → up to two `Erfi`
        error-function terms (Cherry 1989 §3, completing-square), emitted in the
        same solve as the `ei` terms: `Integrate[(1/x+1/x^2)E^(1/x^2),x] =
        -ExpIntegralEi[1/x^2]/2 - Sqrt[Pi] Erfi[1/x]/2`, and (symbolic parameter)
        `Integrate[E^((x^4+a)/x^2),x] = (Sqrt[Pi]/4)(Erfi[(x^2+Sqrt[a])/x]/E^(2Sqrt[a])
        + E^(2Sqrt[a]) Erfi[(x^2-Sqrt[a])/x])`. A non-square `q` gives no erf term;
      - `g E^f` with `g, f` rational in `x` → `ExpIntegralEi` (Cherry 1989, base
        field) — the general rational exponential integral. The `ei` arguments
        `f + alpha_i` are generated by the resultant `Res_x(g1, p + alpha q)`
        (`f = p/q`, `g1` = the `q`-coprime part of `den(g)`) plus the `q`-side
        term `f` itself, and `y` + the constants solved as one linear system over
        the rational matching identity `g = y' + f' y + sum_i c_i f'/(f+alpha_i)`;
        emits `y E^f + sum_i c_i E^(-alpha_i) ExpIntegralEi[f+alpha_i]`. Closes
        e.g. `Integrate[E^(1/x),x] = x E^(1/x) - ExpIntegralEi[1/x]`,
        `Integrate[E^x/(x+1)^2,x] = ExpIntegralEi[x+1]/E - E^x/(x+1)`,
        `Integrate[(x^2+3)E^x/(x^2+3x+2),x] = E^x - 7 ExpIntegralEi[x+2]/E^2 +
        4 ExpIntegralEi[x+1]/E`, and nonlinear exponents
        `Integrate[E^(x^2)/x,x] = ExpIntegralEi[x^2]/2`. A narrow `(M E^(a x + b))/
        (c x + d)` fast-path handles the linear case in O(1). Higher-multiplicity
        poles close (the elementary part `y` carries the pole to multiplicity
        `m-1`), e.g. `Integrate[E^x/(x+1)^3,x] = ExpIntegralEi[x+1]/(2E) -
        E^x(x+2)/(2(x+1)^2)`. **Real algebraic** `ei`-argument constants are
        admitted (Cherry's algebraically-closed constant field): the resultant
        roots may be irrational reals and the coefficients are solved over the
        extension they generate — `Integrate[E^x/(x^2-2),x] =
        (E^Sqrt[2] ExpIntegralEi[x-Sqrt[2]] - E^(-Sqrt[2]) ExpIntegralEi[x+Sqrt[2]])
        /(2 Sqrt[2])` (Cherry p.894), also `E^x/(x^2-x-1)` (golden ratio) etc.
        A single irreducible-quadratic denominator with **complex** conjugate
        roots closes with a conjugate pair of `ExpIntegralEi` over the number field
        the roots generate — `Q(i)` **and** `Q(i sqrt d)`:
        `Integrate[E^x/(x^2+1),x] = (I/2)(ExpIntegralEi[x+I]/E^I - E^I
        ExpIntegralEi[x-I])`, `E^x/(x^2+x+1)` (over `Q(i sqrt3)`), `E^x/(x^2+3)`,
        `E^x/(x^2+2x+5)`, a numerator `(2x+1)E^x/(x^2+x+3)` (over `Q(i sqrt11)`),
        and the polynomial-part case **d12** `Integrate[(x^2+1)E^x/(x^2+x+1),x] =
        E^x + (complex-conjugate ei pair)`. The lone conjugate pair closes over ANY
        `Q(i sqrt d)` — a shifted center (`E^x/(x^2+2x+3)`, `E^x/(x^2+2x+7)`,
        `(3x+1)E^x/(x^2+2x+3)`) that the direct number-field `Solve` cannot crack is
        solved over Q by the `{1, chs}`-basis fallback. Complex poles mixed with a
        `P2`/reciprocal term (`E^(1/x)/(x^2+1)`) and degree-`≥3` constants
        (`E^x/(x^3-2)`) are deferred and decline cleanly. A constant exponent offset
        `E^(c + h(x))` (e.g. `E^(1/x+2) = E^2 E^(1/x)`) is factored out before matching.
        A **multi-term**
        exponential `Sum_i p_i E^(i w)` (rational in a single kernel `E^w`, several
        commensurate Laurent terms) that the single-shape matcher cannot peel is
        integrated term-by-term (Cherry Thm 5.4 case b) —
        `Integrate[(E^x+E^(2x))/(x-1),x] = E ExpIntegralEi[x-1] +
        E^2 ExpIntegralEi[2x-2]`, `E^x(E^x+1)/((x-1)(x-2))`;
      - **error-function integration of transcendental Liouvillian integrands**
        (Knowles 1992/93, the layer above Cherry): an integrand that may itself
        contain `Erf`/`Erfi` is closed in terms of elementary functions plus
        `Erf`/`Erfi` over the `RT_PRIM` Liouvillian-primitive tower. For each
        exponential monomial `e^w` the perfect-square gate (`-w = u^2 -> erf(u)`,
        `+w = u^2 -> erfi(u)`) generates the error-function arguments, and
        `v + Sum_i k_i erf(u_i)` is solved as one linear system over the constants
        (diff-back verified): `Integrate[E^(-x^2-Erf[x]^2),x] = (Pi/4) Erf[Erf[x]]`,
        `Integrate[Erf[x] E^(-x^2-Erf[x]^2),x] = -(Sqrt[Pi]/4) E^(-Erf[x]^2)`,
        `Integrate[2 E^(-x^2) Erf[x] - 3 E^(-1/x^2)/x^2,x] = (Sqrt[Pi]/2) Erf[x]^2 +
        (3 Sqrt[Pi]/2) Erf[1/x]`; `Integrate[x E^(-x^2-Erf[x]^2),x]` correctly
        declines (no erf-elementary antiderivative). The **radical (quasiquadratic)**
        case is also handled (Knowles Part I §6, Ex 8.1): when a top exponential
        hides an algebraic factor `E^(l/2 Log[g]) = g^(l/2)`, it is pulled out first,
        surfacing a half-integer power of a log tower variable; the erf argument is
        then a radical `1/Sqrt[Log g]`, solved in `s = Sqrt[Log g]` — e.g.
        `Integrate[E^(1/2 Log[Log[x]] - 1/Log[x])/(x Log[x]^2),x] =
        -Sqrt[Pi] Erf[1/Sqrt[Log[x]]]` (and its `Erfi` dual). Both **spellings**
        of that integrand reach the engine: the already-reduced
        `Integrate[E^(-1/Log[x])/(x Log[x]^(3/2)),x]` carries the half-integer
        power openly, and the `RischTranscendental` scope gate — which refuses
        every algebraic function of `x`, rightly, since the recursive Risch
        algorithm is not a decision procedure over an algebraic extension —
        admits it as a narrow exception: when *every* algebraic site is a
        fractional power of a transcendental **kernel**, each is rewritten
        `g^(p/q) = g^n E^(r Log g)` (the inverse of the collapse above) and the
        answer is returned only behind a diff-back check, because that rewritten
        tower hides the algebraic relation `(E^(r Log g))^q = g^p`. A genuine
        radical of `x` (`Sqrt[x]`, `Sqrt[1+x^2]`, `Cos[Sqrt[x]]`) is still
        refused and left to the algebraic routes, and the non-elementary
        decision half never runs on the admitted path. `x`-rational
        elementary-part coefficients remain a later increment;
      - `c w^(p-1) w'/Log[w]` → `c ExpIntegralEi[p Log[w]]` (single-li fast path;
        `c LogIntegral[w]` at `p = 1`) — subsumes `K/Log[x] → K LogIntegral[x]`, a
        scaled/affine argument (`1/Log[2x] → LogIntegral[2x]/2`) and a monomial
        numerator (`x/Log[x] → ExpIntegralEi[2 Log[x]]`);
      - general single-log tower `gamma` over `C(x, Log[w])` (w a polynomial) →
        `v(x,Log[w]) + Sum_k d_k li(w^k)` (Cherry 1986, MULTI-li via the
        degree-1 Sigma-decomposition over the generator `w`, matched in the tower):
        `Integrate[x^2/Log[x+1],x] = ExpIntegralEi[3 Log[1+x]] - 2 ExpIntegralEi[2 Log[1+x]]
        + LogIntegral[1+x]`, `Integrate[x/Log[x]^2,x] = 2 ExpIntegralEi[2 Log[x]] -
        x^2/Log[x]`, `Integrate[x^3/Log[x^2-1],x] = LogIntegral[x^2-1]/2 +
        ExpIntegralEi[2 Log[x^2-1]]/2`. Includes the **transcendental-constant
        rescaling** (a constant root `rho` of the `Log`-denominator →
        `e^rho ExpIntegralEi[Log[w] - rho]`): `Integrate[1/(Log[x]+3),x] =
        ExpIntegralEi[3 + Log[x]]/E^3`, `Integrate[(Log[x]^2+3)/(Log[x]^2+3Log[x]+2),x] =
        x + 4 ExpIntegralEi[1 + Log[x]]/E - 7 ExpIntegralEi[2 + Log[x]]/E^2`.
        **Branch form (v0.6601, review 5b):** `li(w^k)` is written `LogIntegral` only
        when the argument of `Ei` is literally `Log[w]` (`k = 1`, no shift). The former
        `LogIntegral[w^k]` and `LogIntegral[E^-rho w]` needed `Log[w^k] = k Log[w]`,
        which fails off the positive axis: `2 LogIntegral[x^2] - x^2/Log[x]` does not
        differentiate to `x/Log[x]^2` at `x = -7/5`. The `ExpIntegralEi` form has the
        same derivative everywhere. A kernel argument `g = Exp[D]`
        (`E^x (1 + x)/(x + Log[x])`) gives `ExpIntegralEi[x + Log[x]]`, not
        `LogIntegral[x E^x]`. Multi-log towers
        (reducible `w` needing a product decomposition) decline. The tower
        Sigma-decomposition is **Laurent**: a negative-degree (Laurent-polynomial)
        numerator over `Log[w]` admits negative li powers `w^k`, emitted as
        `ExpIntegralEi[k Log[w]]` (`= LogIntegral[w^k]`, the Wolfram form, which
        also avoids `LogIntegral` of an argument `<1`), and higher `Log` poles
        carry an elementary Laurent part `Sum_i b_i(x) Log[w]^i` with `b_i`
        themselves Laurent in `x`: `Integrate[1/(x^4 Log[x]),x] =
        ExpIntegralEi[-3 Log[x]]`, `Integrate[1/(x^4 Log[x]^2),x] =
        -3 ExpIntegralEi[-3 Log[x]] - 1/(x^3 Log[x])`,
        `Integrate[(x-1)^2/(x^4 Log[x]^3),x]` (three `ExpIntegralEi` terms plus a
        Laurent elementary part);
      - `c g'(x)/Log[g]` → `c LogIntegral[g]` for a **mixed exp/log kernel** `g`
        that is not a polynomial in `x` (so `Log[g]` appears as a SUM, not a
        `Log[...]` node, and the polynomial-`w` engines above cannot see it). The
        kernel is discovered from the denominator: for `f = N/D` (`Together`), the
        only elementary `g` with `f ∝ g'/Log[g]` has `Log[g] = D`, i.e. `g =
        Exp[D]`; the certificate `Together[f D / g']` must be a nonzero constant,
        and a `PowerExpand` diff-back reconfirms the branch identity. Closes
        `Integrate[(E^x (1+x))/(x + Log[x]), x] = LogIntegral[x E^x]` (here
        `Log[x E^x] = x + Log[x]`). Gated to a `D` containing a logarithm — a
        `Log`-free `D` is either `Ei`-reducible (`LogIntegral[Exp[u]] =
        ExpIntegralEi[u]`, owned by the `Ei` recognizer) or spurious, so it
        declines fast without normalizing over an `Exp[...]` generator;
      - `K Log[1 + p x]/x` → `PolyLog[2, -p x]` (dilogarithm fast path); and the
        general `R(x) Log[w]` → `Log-Log + PolyLog[2]` form (Cherry degree-2
        Sigma-decomposition, matched in the log tower with dilog arguments the
        interpolants `(x-r_i)/(r_j-r_i)` between the rational roots of the linear
        factors): `Integrate[Log[x]/(1+x),x] = Log[x] Log[1+x] + PolyLog[2,-x]`,
        `Integrate[Log[x]/(1-x),x] = PolyLog[2,1-x]`, `Log[x]/(x^2-1)`,
        `Log[2x+1]/(x+1)`. **Transcendental-constant root spacing** (spacing `!= 1`)
        now closes too — a dilog whose derivative leaves a `Log` of a positive
        constant contributes a real `Log-Log` term:
        `Integrate[Log[2+x]/x,x] = Log[2] Log[x] - PolyLog[2,-x/2]`,
        `Log[2x+3]/(x-1)`. **Exact log kernels.** The match uses no branch
        identity: every distinct logarithm is its own kernel, keyed by
        `Factor[Together[z]]` with only a positive rational content split off
        (the helper `risch_logkernel.c`, shared with the exp-tower engine
        below), so the answer is an antiderivative over C. The PowerExpand
        normalisation this replaced (`Log[x^2] -> 2 Log[x]`) matched
        `Log[x^2]/(1+x)` to an answer wrong for `x < 0`, which the verifier then
        declined, leaving the integral unevaluated; when the classical ansatz
        has no analytic solution, a by-parts level (`Log[w] Log[x-r_k]`,
        `Log[w]`), then the products `Log[w_i] Log[w_j]`, then candidates
        needing a new kernel, are tried in turn:
        `Integrate[Log[x^2]/(1+x),x] = Log[x^2] Log[1+x] + 2 PolyLog[2,-x]`,
        `Integrate[Log[1/x]/(1+x),x] = Log[1/x] Log[1+x] - PolyLog[2,-x]`,
        `Integrate[Log[(1+x)/x]/(1+x),x] = -Log[1+x]^2/2 + Log[1+x] Log[(1+x)/x]
        - PolyLog[2,-x]`, `Log[x^3]/(1-x)`, `Log[x^2]/(x^2-1)`,
        `Log[-x]/(1+x) -> -PolyLog[2,1+x]`. The roots come from the numerator and
        denominator of each log argument. The answer is accepted only by
        `rt_answer_verified_analytic` (the cascade's verifier without its
        principal-branch PowerExpand pass). Products of logs still decline;
      - **exponential-tower dilogarithm** (Cherry, the exp-tower mirror of the
        `R(x) Log[w]` case above): an integrand that is a rational-in-`E^(c x)`
        combination of the weight-1 logs `{x} ∪ {Log[E^(cx)-ρ_k]}` → `PolyLog[2,
        exp]`. With `θ=E^(cx)` and `x=Log[θ]/c` the "root at 0" tower-log, the
        answer is matched natively in the tower (an ansatz of `PolyLog[2, Möbius(θ)]`,
        `x Log[θ-ρ_k]`, `Log-Log`, and `x^2` terms; coefficients from a linear solve
        over `{θ, x, kernels}`). Every distinct logarithm is its own kernel, keyed
        by its canonical argument `Factor[Together[z]]` with only a positive
        rational content split off: no branch identity (`Log[θ] = c x`, the
        PowerExpand split of a quotient) is used, so the answer is an
        antiderivative over C, not only on the real line. When the classical
        ansatz has no such solution, levels adding each dilogarithm's own log
        `Log[1-g]` (as `x Log[1-g]`, `Log[1-g]`), the integrand's logs by parts,
        and their products are tried in turn; the answer is accepted only by the
        analytic half of the cascade's verifier (`rt_answer_verified_analytic`).
        It fires on the user's integrand in the user's variable, including each
        summand of a user's sum that `Linearity` splits off
        (`Integrate[x E^x/(E^x-1) + 1/x, x] = x^2/2 + x Log[1-E^-x] + Log[x] -
        PolyLog[2,E^-x]`, formerly unevaluated: the engine was gated to the
        outermost Integrate frame), but not under a change of variable (a
        substitution integrates in a fresh variable). Covers both the rational-times-`x` forms and the
        outer-log forms:
        `Integrate[x/(E^x-1),x] = x Log[1-E^-x] - PolyLog[2, E^-x]`,
        `Integrate[x/(1+E^x),x]`,
        `Integrate[x E^x/(E^x-1),x] = x^2/2 + x Log[1-E^-x] - PolyLog[2,E^-x]`
        (formerly `-x^2/2 + x Log[E^x-1] - PolyLog[2,E^-x]`, whose derivative is
        off by `2 Pi I` for `|Im x| > Pi`; the complex-sampling verifier of v0.6840
        rejected it and the integral came back unevaluated), `Integrate[Log[1-E^x],x] =
        -PolyLog[2,E^x]`, `Integrate[Log[E^x+E^(2x)],x]`,
        `Integrate[x/(E^(2x)-1),x]` (rate `c=2`), `Integrate[Log[1+E^x],x] =
        -PolyLog[2,-E^x]`, `Integrate[Log[1+E^-x],x]`, and mixtures. Weight-`≥2`
        integrands (`x Log[1+E^x]`, `x^2/(E^x-1)` → `PolyLog[3]`), incommensurate
        exponentials, and algebraic roots decline cleanly. The engine is reached
        automatically from `Integrate` and directly via the debug surface
        `Integrate\`Cherry\`DilogExp[f, x]`;
      - **exponential-tower polylogarithm ladder** (the general-weight,
        algebraic-root generalisation of the exp-tower dilogarithm): an integrand
        `P(x)/Q(E^(c x))` — rational in `θ=E^(c x)`, polynomial in `x` — is
        partial-fractioned over the (rational OR algebraic) roots `ρ` of `Q`, and
        each simple pole `x^n/(θ-ρ)` is closed by the exact Cherry ladder
        `INT x^n/(θ-ρ) = Σ_{k=0}^{n} -(1/ρ)(n!/(n-k)!)/c^{k+1} x^{n-k}
        PolyLog[k+1, ρ/θ]` (from `d/dx PolyLog[k, ρ/θ] = -c PolyLog[k-1, ρ/θ]`,
        `PolyLog[1,z] = -Log[1-z]`), so an `x^n` numerator yields polylogarithms up
        to weight `n+1`: `Integrate[x^2/(E^x-1),x] = x^2 Log[1-E^-x] -
        2 x PolyLog[2,E^-x] - 2 PolyLog[3,E^-x]`,
        `Integrate[x^4/(E^(5x)-1),x] = ... - (24/3125) PolyLog[5, E^-5x]`
        (rate `c=5`), and the **algebraic-root** family
        `Integrate[x/(E^(2x)+E^x-1),x]`, `Integrate[x^2/(E^(2x)+E^x-1),x]` over
        `Q(Sqrt[5])`. Correct by construction (telescoping IBP), diff-back
        verified over C (`rt_answer_verified_analytic`); like the dilogarithm
        engine it also fires on a `Linearity` summand in the user's variable. Scope: single commensurable kernel,
        `Q` a proper fraction in `θ` with simple nonzero roots; improper fractions,
        `θ=0` (Laurent) poles, and repeated roots decline. Reached automatically
        from `Integrate` (ahead of the weight-2 dilog form) and directly via
        `Integrate\`Cherry\`PolyLogExp[f, x]`;
      - fractional (Rothstein–Trager) log-part: a proper rational function of
        `theta` with squarefree denominator `prod g_i` gives `sum_i c_i Log(g_i)`,
        the constant residues `c_i` solved from `num = sum_i c_i D(g_i)(d/g_i)`
        via `SolveAlways` over `theta` and `x` (`Integrate[1/(x(1+Log[x])),x] =
        Log[1+Log[x]]`, `Integrate[E^x/(1+E^x),x] = Log[1+E^x]`); the residues are
        verified constant (an `x`-dependent `SolveAlways` pseudo-solution is
        rejected so `1/Log[c x+d]` is never mis-closed with a polynomial-coefficient
        logarithm);
      - **pure resultant Lazard–Rioboo–Trager** log-part (when the `SolveAlways`
        path above declines): an irreducible-over-Q denominator factor in `theta`
        with **algebraic (non-rational) residues** is closed by the exact resultant
        `Res_t(a - z D(d), d)` (residues) + Rioboo `LogToReal` (real `Log + ArcTan`
        form), delegated to the internal `Integrate`TranscendentalLogPart` (reuses
        the rational-LRT machinery with the monomial derivation), closing
        `Integrate[1/(x(Log[x]^2+1)),x] = ArcTan[Log[x]]`,
        `Integrate[E^x/(E^(2x)+1),x] = ArcTan[E^x]`, mixed
        `Integrate[(1+Log[x])/(x(Log[x]^2+1)),x] = ArcTan[Log[x]] + Log[1+Log[x]^2]/2`
        and higher-degree denominators; diff-back verified, so non-elementary
        siblings (`1/(Log[x]^2+1)`, `1/(x^2(Log[x]^2+1))`) decline; this same
        resultant LRT is **lifted into the tower recursion** at a logarithmic top,
        so a nested-log proper part with algebraic residues closes too —
        `Integrate[1/(x Log[x] (Log[Log[x]]^2+1)),x] = ArcTan[Log[Log[x]]]` — with
        the residues gated free of *every* lower-field variable (`{x, Log[x], …}`),
        and `1/(Log[x](Log[Log[x]]^2+1))` (x-dependent residues) declining;
    Rational-argument exponents such as `E^(1/x)` are handled (`Integrate[-E^(1/x)/
    x^2, x] = E^(1/x)`) via the `q = h/Denominator[p]` RDE ansatz.  **Multiplicatively
    commensurate merged kernels** are reduced in the tower builder — a collected
    exponential whose exponent is an integer multiple of a class primitive
    (`E^(2 E^x) = (E^(E^x))^2`) becomes a power of the primitive's tower variable
    instead of a spurious extra extension — so towers with `E^(k u)` close and the
    exp-top algebraic-residue LRT is unblocked
    (`Integrate[E^x E^(E^x)/(1+E^(2 E^x)), x] = ArcTan[E^(E^x)]`,
    `Integrate[E^x E^(2 E^x)/(1+E^(E^x)), x] = E^(E^x) - Log[1+E^(E^x)]`).  The class
    primitive is **synthesized** (`p = w_0/lcm(ratio denominators)`) rather than
    required to be a member, so *non-integer* commensurate exponents close too:
    `Integrate[1/(E^(x/2)+E^(x/3)), x]` (primitive `E^(x/6)`) and the nested
    `Integrate[D[E^(E^x/2)/(1+E^(2 E^x/3)), x], x]` (primitive `E^(E^x/6)`); only a
    class whose members are not all rational multiples of one another declines.
    The **RDE-solver degree bounds** are
    Bronstein's exact `RdeBoundDegree` (leading-degree balance,
    `deg_v(q) = deg_v(p) − deg_v(f)` where the exponential dominates), with **no
    arbitrary cap**, so an exponential-Laurent coefficient of any degree closes
    (`Integrate[(6 Log[x]^5 + 2 Log[x]^7)/x E^(Log[x]^2), x] = Log[x]^6 E^(Log[x]^2)`,
    and deg-20 …).  The **flat-tower and proper-part Hermite ansätze are likewise
    cap-free**: exact top-kernel log/exp Laurent bounds and derived inner-exp windows,
    so all top degrees close (`Integrate[Log[Log[x]]^5/(x Log[x]), x] =
    Log[Log[x]]^6/6`, `Integrate[E^x E^(6 E^x)/(1+E^(E^x)), x]`).  The
    **leading-coefficient cancellation / resonance** sub-case of `RdeBoundDegree`
    completes the SPDE degree machinery — the bound is widened monotonically to
    `max(naive, m_res)` at the Bronstein resonance integer `m_res` (detected live for the
    exponential top), correct by the same certification-and-diff-back gate.  Only
    algebraic extensions (`Sqrt`, `RootSum`) remain unimplemented, so integrands needing
    them return unevaluated.
    - **Known deficiency (recorded 2026-11-16; follow-up phase in
      `src/internal/bronstein/BRONSTEIN_PLAN.md`, "Phase 2b").** It cannot certify a
      non-elementary polynomial in `ArcTan[u]` of degree ≥ 2. `ArcTan[u]^2`,
      `ArcTan[u]^3`, `u ArcTan[u]^3` and `u^5 ArcTan[u]^3` come back unevaluated, and
      `Risch`ElementaryIntegralQ` gives `::undec`. ParallelMixedTower certifies each in
      under 0.1 s. Elementary cases (`u ArcTan[u]^2`, `u^5 ArcTan[u]^2`) are answered.
      The same integrands in `TrigToExp` form (`Log[1 ± I u]` over Q(i)) are
      undecided too, and slow: 11.3 s for `u^5 ArcTan[u]^3`. The suspected cause is
      limited integration with a new logarithm (`Log[1 + u^2]`) in the primitive
      polynomial case, the one cancellation case Phase 2 left open; the review in
      `docs/notes/RISCH_TRANSCENDENTAL_REVIEW.md` will confirm it. The Bronstein method
      routes around it through ParallelMixedTower (v0.6588). Reproducer:
      `tasks/risch_arctan_nonelem/`.
  - `"CRCTable"` — `Integrate\`CRCTable[f, x]`.
  - `"GRTable"` (indefinite and definite, v0.6493) — the Gradshteyn & Ryzhik
    table alone (see [Integrate`GRTable](#integrategrtable)).  In both
    automatic cascades it is the LAST stage (definite: after the late Roach
    slot); not under `PrincipalValue`.  In the automatic cascade a
    `ConditionalExpression` from the table is a decline (its open condition
    is often a sibling formula's case split); pinned, it is returned.
  - `"MeijerConvolution"` (definite, (0, Infinity); v0.460; alone as `` Integrate`MeijerConvolution[f, {x, 0, Infinity}, Assumptions -> a] ``, v0.7402): `C x^alpha K1(x) K2(x)` with two kernels from `BesselJ`, `BesselY`, `BesselK`, `E^(-p x)`, `E^(-p x^2)`, `Cos`, `Sin` and `(a^2 + x^2)^-r` at arbitrary scales (`src/internal/MeijerConvolution.m`).
    - Each kernel is written as a Meijer G-function of x^2; exp, cos and sin of x get there through the duplication formula.
    - The x^alpha weight is absorbed into the first G, and the convolution theorem (Prudnikov-Brychkov-Marichev 2.24.1.1) gives a single MeijerG, which Mathilda's MeijerG evaluator reduces where it can (pFq, Bessel, Gamma).
    - A G-function of `b^2 x^2/4` is even in the scale `b`, so an odd kernel carries its phase: `BesselJ[nu, b x]` is `(b/Sqrt[b^2])^nu G`, `Sin[b x]` is `(b/Sqrt[b^2]) Sqrt[Pi] G`, valid for every `b != 0` (`J_{1/2}(-x) = I J_{1/2}(x)`, so the Laplace transform at `a = -1` is `0.45509 I`). `BesselY`, `BesselK` and `E^(-p x)` have no such continuation and carry the side condition `Re[b] > 0` (`Re[p] > 0`).
    - `BesselJ[nu, b x]^2` is one kernel, `Pi^(-1/2) G^{1,1}_{1,3}(b^2 x^2 | 1/2; nu, -nu, 0)`, and any other power of a kernel is that many kernels (`BesselK[0, x]^2`), so `Integrate[BesselK[0, x]^2, {x, 0, Infinity}]` (`Pi^2/4`), `x^3 BesselK[0, x]^2` (`1/3`) and `BesselJ[0, x]^2 E^-x` close.
    - Convergence is the shared certificate [Integrate`ConvergenceCertificate](#integrateconvergencecertificate), run on the whole integrand under the kernels' side conditions; a complex scale makes a Bessel or trig kernel grow like `E^(|Im b| x)` and appears in the condition (`Im[a] < Re[p] && ...`). An unproved condition is returned as a `ConditionalExpression`; a refuted one declines. No numeric quadrature is used.
    - The two arms of a Weber-Schafheitlin `Piecewise` are each reduced (FunctionExpand, Refine) under their own side `q < 1` / `q > 1`: `Integrate[BesselJ[0, a x] Sin[b x]/x, {x, 0, Infinity}, Assumptions -> a > 0 && b > 0]` is `Piecewise[{{ArcSin[b/a], b^2/a^2 < 1}, {Pi/2, b^2/a^2 > 1}}, Pi/2]`.
    - Example: `Integrate[BesselJ[nu, a x] E^(-p x), {x, 0, Infinity}, Assumptions -> a > 0 && p > 0 && nu > 0]` closes.
  - Kummer's Fourier series (definite, `{x, 0, 1}`, Automatic only): `LogGamma[x]`
    (or `Log[Gamma[x]]`, or the reflected `LogGamma[1 - x]`) times a trigonometric
    polynomial of period 1 (`Sin`/`Cos` of integer multiples of `2 Pi x`, their
    powers and products, constants), plus terms free of LogGamma, which go back
    to Integrate (`src/internal/KummerLogGamma.m`).  The moments of
    `LogGamma[x] = Log[2 Pi]/2 + Sum_n (Cos[2 Pi n x]/(2 n) + (EulerGamma + Log[2 Pi n]) Sin[2 Pi n x]/(Pi n))`
    give the value exactly: `Integrate[LogGamma[x] Sin[2 Pi x], {x, 0, 1}]` is
    `EulerGamma/(2 Pi) + Log[2 Pi]/(2 Pi)`, the `Cos[2 Pi k x]` moment `1/(4 k)`,
    and `Integrate[LogGamma[x], {x, 0, 1}]` Raabe's `Log[2 Pi]/2`.  Any other
    `x` dependence of the weight (a non-integer frequency, a polynomial) is a decline.
  - `"Roach"` (definite, any real interval, v0.6206; indefinite, v0.6223; alone as `` Integrate`Roach[f, x] `` / `` Integrate`Roach[f, {x, a, b}, Assumptions -> a] ``, v0.7402): Kelly Roach's Meijer G
    algorithm (*Meijer G Function Representations*, ISSAC '97 §5; *Solving
    Integrals with the Quantum Computer Algebra System*, 2008). Code in
    `src/internal/RoachIntegrate.m`.
    - **Interval.** The interval is mapped onto (0, ∞): `x → x + a`; the
      half-line `(−∞, b)` by `x → −x`; the whole line split at 0; and a finite
      `[a, b]` by `x → a + (b − a) y` with the indicator `θ(1 − y)`.
    - **Factors.** After linearity, each term `C x^s F1 F2` must have every
      factor a G function of `c x^q`, with q rational, or any q for a single G.
      The lookup table is PBM vol. 3 §8.4 and covers:
      - Exp, Sin/Cos/Sinh/Cosh, `(b + t)^-a`, `(1 − t)^(a−1) θ(1 − t)`,
        `Log[t]^n θ(1 − t)`, `Log[1 + t]`;
      - ArcTan, ArcCot, Ei, E_a, Si, Ci, Erf, Erfc, Γ(a, t), FresnelS/C;
      - Erfi, SinhIntegral and Struve L, as rotations of Erf, Si and Struve H:
        `Erfi(t) = −i Erf(i t)`, `Shi(t) = −i Si(i t)`,
        `L_a(t) = −i e^(−i a π/2) H_a(i t)`, each the entry's G at `−t²`;
      - J, Y, I, K, Struve H, J², EllipticK/E.

      A base `k0 + k1 x^q` is normalised to `k0 (1 + (k1/k0) x^q)` when
      `k0 > 0` under the assumptions.
    - **Branch of a G form** (2026-12-30). An entry is derived for `t > 0`,
      and one written at `t^k` (Sin, Erf, J_a at `t²/4`; Fresnel at `t⁴`) is
      `F` at the principal k-th root of `t^k`, not at `t = c0 x^q`. So the
      G form of `Sin[b x]` was `Sin[Abs[b] x]`, and
      `∫₀^∞ e^(−ax) Sin[bx] dx` came back `Abs[b]/(a² + b²)`.
      - When `F(t) = t^r E(t^k)` with `E` single-valued, the entry holds for
        every `c0` with the constant factor `c0^r/w0^r`, where `w0` is that
        root at `x = 1`: `b/Sqrt[b^2]` for an odd function, which gives
        `b/(a² + b²)`, and `Sin[a x]/x` → `(a π)/(2 Sqrt[a²])` under
        `GenerateConditions -> False`. This covers the odd entries (Sin, Sinh,
        ArcTan, ArcCot, Erf, Erfi, Si, Shi), J_a, I_a, Struve H, J², J_μ J_ν
        and Fresnel S/C.
      - An entry with no such form (Erfc, Ci, Y_a, K_a, Struve L, K²) holds only
        for `|Arg[c0]| < π/k`, which becomes a condition.
      - A non-integer power `(b + t)^(−a) = b^(−a) (1 + t/b)^(−a)` needs
        `b > 0` or `t > 0`.
      - Only the definite (Mellin) route applies these. The antiderivative
        route has its own branch handling (`Roach\`kernelRoot`).
    - **Theorems.** One G uses its Mellin transform. Two G use the
      convolution `∫₀^∞ G1(σx) G2(ωx) dx = σ⁻¹ G(ω/σ)` (Luke 5.6.2), with the
      arguments' powers brought to a common one by the Gauss multiplication
      formula. That formula, `G(z) = C' G'(zⁿ)`, holds only for
      `|Arg[z]| < π/n` (2026-12-30). The edge is excluded too, because there
      `zⁿ` sits on the cut of `G'`. The sector is a condition on the
      inflated factor's coefficient. Without it, `1/((x² + 1)(x − a))` at
      `Im[a] ≠ 0` was a wrong G of `a²` (0 at `a = 1 + I/2`, where the
      answer is `−π/(I + a)`); it now declines.
    - **Validity.** The validity conditions are PBM 2.24.1 in full: the
      35 cases with c1–c15, plus Luke's exponential-decay cases (the same set
      as functions.wolfram.com 07.34.21.0011). Each relational atom is decided
      under the assumptions: True drops it, False makes the term decline, and
      anything else is kept and returned as a `ConditionalExpression`.
    - **Growing exponential.** A factor `E^(w x^q)` with `w > 0` has its G at
      arg π, outside every PBM sector, but the product can still converge
      against a factor `G^{q1,0}_{p1,q1}(σ x^β)` that decays like
      `E^(−D x^k)`, with `k = β/(q1 − p1)` and `D = (q1 − p1) σ^(1/(q1 − p1))`.
      The term is taken when `k > q`, or when `k = q` and `w < D`. Its value
      is the convolution formula at arg π, which is the analytic continuation
      of the decaying case `w → −w` through the upper half plane. The PBM
      conditions are checked on that decaying case. The exponential must not
      need inflation. Example (Roach 2008 #24):
      `∫₀^∞ Ei(−x²) e^(a²x²) dx = −√π ArcSin[a]/a` for `0 < a < 1`, and the
      integral declines for `a > 1`.
    - **Unit argument.** A convolution that lands on `G^{m,n}_{p,p}(1)` in
      the log case is reduced by the residue sum of its trigonometric
      Mellin–Barnes integrand (see `MeijerG`, special-functions). Example
      (Roach 2008 #18):
      `∫₀^∞ ArcCot[x]/(1 + x) dx = Catalan + π Log[2]/4`. The same holds
      through the default `Integrate`.
    - **Fallbacks.**
      - `t = E^−x` for exponential integrands, which turns `x^k` into a
        `Log[t]^k θ(1 − t)` G function;
      - `t = Tan[x]` for trigonometric ones on `[0, b]` with `b ≤ π/2`, where
        every base is positive; the exponents `PowerExpand` leaves are then
        expanded, so a factor such as `(1 + t^2)^(−1 − a + (2 + 2a)/2)` is 1
        rather than a spurious second G (Roach 2008 #9 was rejected by the
        numeric check before);
      - integration by parts for an inverse-trigonometric factor;
      - a factor `Log[x]^k` taken as `d^k/ds^k` of `x^s`, so the term loses
        one G (v0.6207);
      - on (0, 1), `t^a (−Log t)^k/(1 ∓ t^m)` as `k! m^(−k−1) ζ(k+1, (a+1)/m)`,
        or the alternating sum (v0.6207).
    - **The G result** goes through `FunctionExpand`: the Slater expansion,
      then Roach's Formula algorithm.
    - **Numeric check.** Every answer is checked at a point of the
      assumptions and of its own condition: generic rationals, then complex
      values, then a FindInstance point. Since 2026-12-30 it is also checked
      at a second point, with one parameter's sign flipped or off the real
      line. A single point gave every parameter one sign, so an answer
      wrong for `b < 0` passed.
      - It passes at a point if it agrees with either the default
        `NIntegrate` or a split-interval one, each capped at 5 s. If neither
        gives a number, the check is inconclusive and does not reject.
      - An answer with no point of its assumptions declines. Before
        2026-12-30 such an answer was served unchecked, and `Im[a] > 0` has
        no real point.
      - `tools/roach_validate.m` (run by `./Mathilda -file`) samples the stage
        more widely. It runs 666 parametric integrals: the kernels of the
        G table times five weights, under five assumption sets, plus
        rational and Bessel cases. Each answer is checked at up to six random
        admissible real and complex points against `NIntegrate`. Before the
        fix it found 99 WRONG and 313 OK. After it, it finds 0 WRONG and
        400 OK; 260 decline.
      - The self-check draws its point for every symbol the assumptions name,
        including one the integral lacks. With mixed signs and quadrants it
        finds a point for `a > 0 && b < 0` or `0 < s < 1 && Im[b] > 0`. Such
        an answer used to have no point, and was served unchecked.
      - Agreement to 1e-5 with a machine quadrature passes. Oscillatory
        integrands such as `StruveH[0, b x]/(1 + x^2)` reach no better, and a
        wrong branch differs at O(1).
      - The second point catches `Simplify[Sqrt[b^2], Im[b] > 0]`, which
        returns `b`, wrong for `Re[b] < 0`. That bug lives in Simplify, not
        here: the stage declines the affected answers.
    - **Roach 2008, pp. 3–4:**
      - `∫₀^∞ e^(−αx) J₀(βx)² dx = 2 K(−4β²/α²)/(πα)`, which equals Roach's
        `2K(4β²/(α² + 4β²))/(π√(α² + 4β²))`;
      - `∫₀^∞ (Si(ax) − π/2) e^(−bx) dx = (ArcTan[a/b] − π/2)/b`;
      - `∫₀^∞ x e^(−nx)/(e^x + 1) dx = (ζ(2, (1+n)/2) − ζ(2, 1 + n/2))/4`.

      The elliptic integrals of the paper come from the `Integrate\`Elliptic`
      stage.
    - In the automatic cascade (v0.6209; moved last in v0.6213) the elliptic
      stage and then this one are the final fallback. They run after
      Newton-Leibniz, every table stage and DiffUnderInt, and this one has a
      10-second budget. They therefore only see integrals the other stages
      all declined. Under `PrincipalValue -> True` only this one runs, by
      the PV theorem below.
      In the cascade, a Roach answer conditioned on more than the assumptions
      is a decline (v0.6215). The PBM 2.24.1 conditions are only sufficient,
      so such a condition can exclude part of the assumed region; the pinned
      method still returns the `ConditionalExpression`.
    - Every answer is checked numerically (v0.6215) at a generic point of
      the assumptions: never an integer or half-integer, except that
      integer-assumed variables get generic integers. An answer that is not
      numeric at that point is rejected.
    - Through the default `Integrate`, Roach 2008 goes from 7 to 25 of 30
      integrals, to 27 with #18 and #24, and to 28 with #20.
    - **Cauchy principal value** (`PrincipalValue -> True`). For
      `0 < Re w < 1`, `PV ∫₀^∞ x^(w−1)/(1 − x) dx = π cot(πw)
      = π Γ(w) Γ(1 − w)/(Γ(1/2 + w) Γ(1/2 − w))`, the Mellin transform of
      `π G^{1,1}_{2,2}(x | 0, 1/2; 0, 1/2)`. Under PV the kernel `1/(1 − x)`
      is that G function (Roach, ISSAC '97 §5), and by Mellin–Parseval the
      one- and two-G theorems apply with it in place of an ordinary G. A
      factor `1/(1 + c x^q)` with `c < 0` under the assumptions is the kernel
      at `|c| x^q`, a pole at `x₀ = |c|^(−1/q)`; PV is invariant under that
      smooth monotone change of variable. The theorem holds when
      `∫₀^∞ f(x)/(1 + |c| x^q) dx` converges (the PBM 2.24.1 conditions with
      the ordinary `G^{1,1}_{1,1}` kernel, which gives a common Mellin strip)
      and the other G is analytic at `x₀` (a `p = q` G must not have its
      singular point `(−1)^(p−m−n)` there). A double pole has no Cauchy PV
      and declines. Integration by parts is not used under PV.
      - The two-G result lands on the argument `z = 1` of a `p = q` G, often a
        log case with no Slater sum. It is then summed as the Mellin–Barnes
        residues at the left poles (the right ones for `|z| > 1`): every
        `Γ(c + w)` is reflected at `w = −β₀ − K + ε`, the K-free trigonometric
        factor carries the pole, the Gamma part's ε-derivatives give PolyGamma
        in K, and `Sum` closes the series.
      - Every PV answer is checked against a symmetric-excision quadrature at a
        generic point of the assumptions: `∫₀^d (f(p + u) + f(p − u)) du`
        about each real pole p (the roots of the polynomial bases of the
        negative powers in f), the rest of the interval ordinary. An unknown
        pole set or a non-numeric quadrature rejects.
      - Examples: Roach 2008 #20,
        `Integrate[ArcTan[x]/(1 − x^2), {x, 0, ∞}, PrincipalValue -> True]`
        is `−Catalan`; `x^(s−1)/(1 − x)` gives `π Cot[π s]` (`0 < s < 1`),
        `x^(s−1)/(a − x)` gives `a^(s−1) π Cot[π s]`, and `Log[x]/(1 − x^2)`
        gives `−π²/4`.
      - The pinned `Method -> "Roach"` runs it under PV. In the automatic
        cascade it is the last PV stage, after residue, the Mellin PV and
        Newton-Leibniz, with the 10-second budget. Newton-Leibniz's
        `Integrate::idiv` is held until it has run and is printed only if
        nothing answered.
    - **Adamchik–Marichev (ISSAC '90) completion (v0.6223).** The paper's
      algorithm is: write each factor as a G function, check convergence,
      apply the two-G theorem (21), reduce the G. The definite part was
      already in place; this adds the rest.
      - **Formula (26): variable upper limit and antiderivatives.**
        `∫₀^y t^(α−1) G^{m,n}_{p,q}(wt | a; b) dt = y^α G^{m,n+1}_{p+1,q+1}(wy | 1−α, a; b₁..b_m, −α, b_{m+1}..b_q)`.
        For `x^s G(c x^q)`, `α = (s+1)/q`. An integer `q > 1` with
        `c = w^q` uses the four-argument `MeijerG[.., w y, 1/q]`, so the
        result expands in powers of `w y`.
        - A finite interval with a symbolic endpoint is `F(b) − F(a)`. It is
          valid when `Re(α + b_j) > 0` (j ≤ m) and either `p < q`, or `p = q`
          with `δ > 0` and `|arg w| < δπ`. Since the table's G forms hold on
          x > 0, it also needs `0 ≤ a ≤ b`.
          - Example: `Integrate[x^2 Erf[x], {x, 0, z}, Method -> "Roach"]` is
            `ConditionalExpression[z^4 2F2(2, 1/2; 3, 3/2; −z²)/(2√π), z ≥ 0]`.
          - This is the paper's eq. (27), `∫₀^z x^(−1/2) sin x dx`.
        - `Integrate[f, x, Method -> "Roach"]` (new) gives an antiderivative
          term by term. Each term is a power of x times at most one G factor
          (two factors of one argument are fused, e.g. `J_a J_b`); a pure
          power gives the power rule or `Log`. Convergence at 0 is not
          needed, because both sides of (26) are analytic in α. It declines
          when α + b_j is a nonpositive integer (a Gamma pole), when a
          MeijerG is left after FunctionExpand, or when differentiating the
          answer does not give back the integrand. That check is
          PossibleZeroQ, or the residual at two generic points with x > 0
          and one with x < 0; the x < 0 point rejects an x > 0-only form
          such as `Sqrt[x^2]`. Since v0.6588 the residual is also taken at
          every parameter candidate the assumptions allow (positive, negative,
          in (0, 1) and in (−1, 0)), with x at its generic value and three
          times it. A clear nonzero residual there rejects; a point where
          the answer has no value is inconclusive. The table's
          `(b + t)^−a = b^−a (1 + t/b)^−a` holds only for b ∉ (−∞, 0], and
          the antiderivative drops the condition the definite form keeps:
          `x^2 Sqrt[-1 + a + 2 x^4]` came out as an elliptic answer that is
          −f for a < 1 once `2 x^4 > 1 − a`. Indefinite `Integrate` does not
          yet pass its `Assumptions` to this stage, so such an answer is
          rejected even under `Assumptions -> a > 1`.
        - The answer must hold on the whole cut plane of the integrand, not
          only on x > 0, where the table is derived. An entry `F(t) = C G(c0 t^k)`
          is even in t (k = 2) or worse, while F need not be: `Erf(t) =
          G(t²)/√π` only for `Re t > 0`, and `BesselJ[1/3, 2 x^2]` is
          `(x²)^(1/3) E(x⁴)`, not the `(x⁴)^(1/6) E(x⁴)` of `G(x⁴)`. So the G of
          (26) is the four-argument `MeijerG[.., u, 1/k]` with `u = c0^(1/k) t`
          (`Roach\`kernelRoot`), whose residue series are powers of the
          kernel's own argument (k = 1 keeps the three-argument G of `c0 t`).
          `Sqrt[x] BesselJ[1/3, 2 x^2]` gave `x^(13/6) 2F2(.., −x⁴)` (wrong for
          `Re x < 0`), `Sin[x]/Sqrt[x]` an Erfi form wrong off `x > 0`, and
          `Sqrt[x] Gamma[1/3, x^2]` an `x^(13/6)` answer; all three now hold
          everywhere.
        - The result is finished under `x > 0`, then without it, then left as
          the unexpanded pFq, and the first that passes the check is returned:
          `Refine` under `x > 0` may write `Sqrt[x^2]` as `x`. The check
          rejects on a `False` from PossibleZeroQ (it used to fall back to the
          numeric residual, which skips `x < 0` when the integrand is complex
          there), and also takes the residual at `x = r e^(±iπ/3), r e^(±2iπ/3)`:
          PossibleZeroQ samples a lone symbol on the real line, and the
          off-axis points are where a wrong branch shows.
        - Under a Formula-algorithm integration probe
          (`g_integrate_no_hypergeometric`) a pFq answer declines before
          FunctionExpand: expanding it is the probe's own question
          (`Erfi[Sqrt[t]]/t` integrates to the 2F2 whose FunctionExpand asked).

            `x^(1+a+v) 1F2(...)/(2^(1+v) ((1+a+v)/2) Γ(1+v))`.
            `ArcTan[x]/x` gives `I/2 (PolyLog[2, −I x] − PolyLog[2, I x])`.
          - It is the last stage of the indefinite cascade, after
            ParallelMixedSpecial, with a 5-second budget.
      - **Table (eq. 17, PBM 8.4.23):**
        - `HypergeometricPFQ` / `0F1` / `1F1` / `2F1` use
          `pFq(a; b; t) = ΠΓ(b)/ΠΓ(a) G^{1,p}_{p,q+1}(−t | 1−a; 0, 1−b)`,
          for p ≤ q+1 and no nonpositive-integer parameter.
        - `HypergeometricU`:
          `U(a, b, t) = G^{2,1}_{1,2}(t | 1−a; 0, 1−b)/(Γ(a)Γ(a−b+1))`.
        - A `MeijerG` integrand is its own form.
        - Products of one argument, derived from their Mellin transforms:
          `J_μ J_ν = π^(−1/2) G^{1,2}_{2,4}(t² | 1/2, 0; (μ+ν)/2, (μ−ν)/2, −(μ+ν)/2, (ν−μ)/2)`
          and `K_μ K_ν = (√π/2) G^{4,0}_{2,4}(t² | 0, 1/2; ±μ/2 ± ν/2)`.
        - Every new entry was checked to 20 digits.
        - When a term has more than two factors, two of one argument are
          fused into one G (`E^−x J₀(x) J₁(x)`). The square of a factor with
          no single-G square entry is two G functions, so
          `Integrate[BesselK[0, x]^2, {x, 0, ∞}] = π²/4`.
        - Nested powers `(x^a)^b` are read as `x^(ab)`, so a MeijerG of
          `x^(3/2)`, which evaluates to a function of `(x^(3/2))^(1/3)`, is
          recognised.
      - **Early automatic slot.** Before Newton–Leibniz, Roach runs (10 s
        budget) on integrands it fully covers that contain a higher
        transcendental function (Bessel, Struve, Erf, Ei, Si/Ci, Fresnel,
        incomplete Gamma, elliptic K/E, pFq, U, MeijerG).
        - The screen `Roach\`coveredQ` is syntactic and cheap: at most two
          G factors per term.
        - The reason: Newton–Leibniz and DiffUnderInt run a nested cascade
          for every antiderivative attempt or parameter derivative, and they
          ground for more than 60 s on the paper's §5 demo
          `∫₀¹ x^(p−1)(1−x²)^(b−1) J_v(cx) dx`. That demo now takes 0.9 s
          and gives the paper's `c^v Γ(b) Γ((p+v)/2) 1F2((p+v)/2; (2b+p+v)/2, 1+v; −c²/4)/(2^(1+v) Γ(1+v) Γ((2b+p+v)/2))`;
          with `p = v + 2` it gives `2^(b−1) Γ(b) J_(b+v)(c)/c^b`.
        - Elementary integrands are never screened in, so they keep the
          Newton–Leibniz form.
      - The Roach corpus went from 44 to 54 CORRECT (0 WRONG).
      - Not implemented: the integral transforms the paper derives from the
        same machinery (Laplace, Fourier, Hankel, Mellin, Stieltjes,
        Hilbert), fractional integrals, and three-G integrals.
  - `"PolyLogLadder"` — the polylogarithm-ladder stage (`src/internal/PolyLogLadder.m`, v0.458; alone as `` Integrate`PolyLogLadder[f, x] ``, v0.7402). It covers two classes, both exact constructions accepted only after a differentiation check:
    - `R(x) Log[a x + b]^k`, where R is rational with poles anywhere (algebraic or complex roots of any multiplicity, denominator factors of degree <= 4), k is any power, there is one linear log kernel per term, and parameters may be symbolic. The partial fractions are taken in the kernel variable W = a x + b, so there is no splitting of a logarithm and no branch bookkeeping. The ladder is `INT Log[W]^k/(W - c) = Log[W]^k Log[1 - W/c] + k Sum (-1)^t (k-1)!/(k-1-t)! Log[W]^(k-1-t) PolyLog[t+2, W/c]`.
    - Beyond linear kernels: (a) `Log[P]` for a real polynomial P without real roots is split over its conjugate roots, `Log[P(x)] = Log[P(p)] + Sum Log[(x - r)/(p - r)]` (exact for real x), with the point p taken per partial-fraction term of R (the term's rational pole, else 0) so every kernel is 1 at the pole and no divergent logs need to cancel at an endpoint; (b) a Moebius kernel `Log[(al x + be)/(ga x + de)]` is integrated in u = the Moebius, and a real kernel (linear or Moebius, real coefficients) in u or 1/u (with `-Log`), whichever has |u| <= 1 at x = 37/100, so the ladder's PolyLog stays off its cut on [0, 1] (`Integrate[Log[1 + x] Log[2 + x]/(1 + x), {x, 0, 1}]` comes out real, in `PolyLog[n, 1/3]` and `PolyLog[n, 2/3]`); (c) a product of two linear kernels is polarised, `L_i L_j = (L_i^2 + L_j^2 - (L_i - L_j)^2)/2`, the last square a Moebius kernel u = w_i/w_j with `Log[u]` replaced by `L_i - L_j` (exact: the ladder uses only d/du Log[u] = 1/u). Examples: `Integrate[Log[1 + x^2]/(1 + x^2), {x, 0, 1}]` = `Pi Log[2]/2 - Catalan`, `Integrate[Log[1 - x] Log[1 + x]/x, {x, 0, 1}]` = `-5 Zeta[3]/8`, `Integrate[Log[1 + x + x^2]/x, {x, 0, 1}]` = `Pi^2/9`, `Integrate[Log[1 + x^2]^2/x, {x, 0, 1}]` = `Zeta[3]/8`, `Integrate[Log[(1 + x)/(1 - x)]/x, {x, 0, 1}]` = `Pi^2/4`. The endpoint values close in the definite-integral final pass (FunctionExpand's anharmonic Li_2 rule, conjugate Li_3 pairs, `Log[1 + I]` -> `Log[2]/2 + I Pi/4`).
    - A polynomial in x times a rational function of trig/hyperbolic functions of linear arguments with one base frequency. TrigToExp writes it in the single kernel T = E^(base x), partial fractions are taken in T, and the exponential ladder `INT x^n/(T - rho) = Sum -(1/rho) n!/(n-k)!/base^(k+1) x^(n-k) PolyLog[k+1, rho/T]` applies; repeated roots use rho-derivatives of it. Since v0.6650 the kernels may also be exponentials (at the user's integrand only, not inside another stage's reduction) `E^(a x + b)` with no trig head (`x E^(2 x)/(1 + E^x)`), and the arguments may be affine: when every argument is a multiple of one `x + s` (`Tanh[1 + x]`), the integral is taken in `y = x + s`; otherwise a constant term becomes a factor `E^b` of a power of T.
    - `P(x) Log[G]`, where P is a polynomial and G a rational function of trig/hyperbolic functions of linear arguments (v0.459). With T = E^(base x) and G = K T^e Prod (T - rho)^m, Log[G] = D + e base x + Sum m Log[1 - T/rho]. Here D = Log[K Prod (-rho)^m] + 2 Pi I n is an exact piecewise constant whose integer n is read at a sample point. Each `x^n Log[1 - T/rho]` is the exponential ladder. Examples: `Integrate[Log[Sin[x]], x] = (Log[1/2] + I Pi/2) x - I x^2/2 + I PolyLog[2, E^(I x)] + I PolyLog[2, -E^(I x)]`, and `Integrate[x Log[Sin[x]], {x, 0, Pi}] = -Pi^2 Log[2]/2`. Newton-Leibniz always cross-checks continuity for an antiderivative with PolyLog/Log of an exponential, because a branch jump of D inside the interval is caught there.
    - `R0(x) + Sum R_i(x) PolyLog[n_i, a_i(x)]`, R rational, `n_i` an integer >= 2, each `a_i` either Moebius `(al x + be)/(ga x + de)` or a monomial `c x^k` (`|k| >= 2`). Integration by parts lowers the order one step at a time (d/dt Li_n(w) = Li_(n-1)(w) w'/w) down to `Li_1(w) = -Log[1 - w]`, which the log ladder above finishes. A Moebius argument is substituted first (u = a(x); x(u) is Moebius, so the integrand stays rational in u and w'/w = 1/u). With partial fractions `Q = r/t + s/(t - 1) + Q~` and `P = INT Q~`, `INT Q Li_n(w) = (r/k) Li_(n+1)(w) + P Li_n(w) - k INT (P/t) Li_(n-1)(w) + s U_n`, which needs every other pole of Q to have zero residue (always so for a polynomial R and a Moebius argument). The unit pole closes for n <= 3 (`U_3 = Log[1 - t] Li_3(t) + Li_2(t)^2/2`); `INT Li_n(t)/(t - c)` for other c is not a classical polylogarithm and declines. The antiderivative is written with Log rather than ArcTanh, its kernels collected with factored coefficients, so the singular pieces at an endpoint cancel term by term. Examples: `Integrate[x^2 PolyLog[3, 1/(x + 1)], {x, 0, 1}]` = `1/4 Zeta[3] - 1/18 Pi^2 Log[2] + 1/9 Log[2]^3 - 4/9 Log[2]^2 + 35/27 Log[2] - 1/36 Pi^2 - 17/108` (ISSAC '97 problem 8, 0.03-0.2 s, also in its two substituted forms), `Integrate[x PolyLog[3, x], {x, 0, 1}]` = `3/16 - Pi^2/24 + Zeta[3]/2`, `Integrate[x^3 PolyLog[3, -x^2], x]`.
    - Examples: `Integrate[Log[x]/(1 + x^2), x]` and `Integrate[x^2 Csc[x], x]` close. `Integrate[Log[x]/(1 + x^2), {x, 0, 1}]` is `-Catalan` and `Integrate[x Csc[x], {x, 0, Pi/2}]` is `2 Catalan`.
    - In the automatic cascade it runs after `CRCTable`, before `LogByParts`.
  - `"Holonomic"` (indefinite; v0.461; alone as `` Integrate`Holonomic[f, x] ``, v0.7402): integrands built from Bessel `J`/`Y`/`I`/`K`, Airy and `Sin`/`Cos` kernels of linear argument (`src/internal/Holonomic.m`). There are two routes, both exact:
    - **Module ansatz.** Each kernel family spans a 2-dimensional space that d/dx maps into itself with Laurent-polynomial coefficients, using the basis {Z_nu, Z_(nu+1)}. Orders nu0 + k are rewritten by the three-term recurrence. So `x^alpha L(x)` times a monomial in the kernels lives in a finite-dimensional differential module. The stage seeks `F = x^alpha Sum c_(M,k) x^k M` and solves one linear system for the c's. The window at 0 comes from the exact indicial exponents; at Infinity it is a heuristic (deg f + 1, or D - alpha for an integer alpha, plus the module dimension): Infinity is an irregular singular point, where the indicial exponents bound each exponential sector but not how deeply a polynomial combination of kernel monomials can cancel, and that depth needs Barkatou's super-reduction, which is not implemented. The window limits what is found, never correctness: every answer is re-checked symbolically. The answer is then moved, one order at a time by the three-term recurrence, to the order window where it is smallest, so `Integrate[BesselJ[1, x], x]` is `-BesselJ[0, x]` (not `-(2 BesselJ[1, x])/x + BesselJ[2, x]` in the {J_1, J_2} basis of the integrand), `Integrate[BesselK[1, x], x]` is `-BesselK[0, x]` and `Integrate[x^2 BesselJ[1, x], x]` is `x^2 BesselJ[2, x]`. Examples: `Integrate[BesselJ[1, x]^4/x, x]` and `Integrate[x^2 BesselJ[1/3, x]^3, x]` close (Mathematica leaves both open), as do `Integrate[BesselJ[nu, x]^2/x^4, x]`, `Integrate[x^(1 + mu + nu) BesselJ[mu, x] BesselY[nu, x], x]`, `Integrate[BesselJ[nu, x] Sin[x]/x^(3/2), x]` and `Integrate[x AiryAi[x]^2, x]`.
    - **Wronskian route.** For two solutions y1, y2 with Wronskian W, `INT W g(y1, y2) dx = INT g(1, t) dt` with t = y2/y1, for any g homogeneous of degree -2. The pairs are AiryAi/AiryBi (W = b/Pi), BesselJ/BesselY (2/(Pi x)) and BesselI/BesselK (-1/x). Examples: `Integrate[1/AiryAi[x]^2, x] = Pi AiryBi[x]/AiryAi[x]`, `Integrate[1/(x BesselJ[nu, x]^2), x] = Pi BesselY[nu, x]/(2 BesselJ[nu, x])`, and `Integrate[AiryAi[x]^(-2 - n) AiryBi[x]^n, x]`.
    - Out of reach: `x BesselJ[1, x]`, which needs Struve H, and kernels with poles away from 0. Both decline.
    - In the automatic cascade it runs after `PolyLogLadder`, gated on a Bessel or Airy head.
  - `"BesselHypergeometric"` (indefinite; v0.544; alone as `` Integrate`BesselHypergeometric[f, x] ``, v0.7402): `c x^m Z1(b x^p) [Z2(b x^p)]` with `Z` in `BesselJ`/`BesselY`/`BesselI`/`BesselK`, any orders (numeric or symbolic), `m`, `b`, `p` free of x (`src/internal/BesselHyper.m`). It covers the integrals with no antiderivative in Bessel functions, which `Holonomic` (run first) cannot close. Every identity is derived, not tabled, and was checked numerically before it was coded:
    - **Series route.** One factor is `(w/2)^nu/Gamma(nu+1) 0F1(; nu+1; -w^2/4)`. For two factors, the Cauchy product's inner sum is `(mu+nu+k+1)_k` by Chu-Vandermonde, so `J_mu J_nu = (w/2)^(mu+nu)/(Gamma(mu+1) Gamma(nu+1)) 2F3((mu+nu+1)/2, (mu+nu+2)/2; mu+1, nu+1, mu+nu+1; -w^2)`. `I` is the same with `+w^2`. Term-by-term integration adds the parameter pair `alpha; alpha+1` with `alpha = (m+1+p lam)/(2p)`. If `alpha` is a non-positive integer, the zero-exponent term becomes a `Log[x]` and the tail is re-indexed into a shifted pFq. `Y`/`K` of non-integer order go through `Y = (J Cos - J_-nu)/Sin` and `K = Pi (I_-nu - I_nu)/(2 Sin)`.
    - **MeijerG route.** Integer or symbolic orders of `Y`/`K`, where the series route divides by `Sin[nu Pi]`, use Mellin-Barnes forms: single `Y`/`K`; `K_mu K_nu`; `I_mu K_nu`; `J_nu Y_nu`; `J_mu Y_nu` (one G minus a `J_mu J_nu` term); and `J_nu^2 + Y_nu^2 = 2 Cos[nu Pi]/Pi^(5/2) G^{3,1}_{1,3}`. The Gamma factors are chosen so the residue sum reproduces the power series. These are integrated under the contour: `INT t^(beta-1) G dt = t^beta G^{m,n+1}_{p+1,q+1}(t | 1-beta, a; b, -beta)`. The answer's G is the four-argument `MeijerG[.., Sqrt[kap] w, 1/2]` (`t = kap w^2`, `kap` = 1/4 or 1): the same integral with `t^(-s)` read as `(Sqrt[kap] w)^(-2 s)`, so its residue series are powers of `w` and the antiderivative holds on the whole cut plane of the integrand. The three-argument `G(kap w^2)` used before is even in `w` and held only for `Re w > 0` (`D[G1, x] - BesselY[nu, x]^2` was `0.534 + 0.051 I` at `nu = 1/3`, `x = -2 + I/2`, and `BesselK[0, 2 x^2]`'s `G(x^4)` failed off the sectors `|arg x| < Pi/4`).
    - **Integer order differences.** Here the Mellin strip can be empty (`J_0 Y_1`, `I_0 K_1`). The recurrences and the Wronskian rewrite the product in the diagonal products `D_nu`, `D_(nu+1)` and `D_nu'`, and the derivative terms are integrated by parts. `INT D_n dx/x` (integer `n >= 1`) telescopes by `(D_nu + s D_(nu+1))' = 2 nu/w D_nu - 2 s (nu+1)/w D_(nu+1)`.
    - Examples: `Integrate[BesselJ[1/3, x]^2, x] = 3 x^(5/3) HypergeometricPFQ[{5/6, 5/6}, {4/3, 5/3, 11/6}, -x^2]/(5 2^(2/3) Gamma[4/3]^2)`, `Integrate[BesselJ[0, x]^2, x] = x HypergeometricPFQ[{1/2, 1/2}, {1, 1, 3/2}, -x^2]`, `Integrate[BesselK[0, x], x] = x/4 MeijerG[{{1/2}, {}}, {{0, 0}, {-1/2}}, x/2, 1/2]`, `Integrate[BesselJ[1, x] BesselY[2, x], x]` (closes in Bessel products and `Log[x]`).
    - Declines: three or more factors; different arguments `J(a x) J(b x)` (an Appell F4 double series); mixed ordinary/modified families (`J I`, `J K`); and log-degenerate Mellin-Barnes cases that have nothing to telescope (`K_0^2/x`, symbolic `J_n Y_(n+1)`). Struve/Lommel rewriting of the pFq output is not attempted (`x BesselJ[1, x]` gives a `1F2`).
    - In the automatic cascade it runs right after `Holonomic`, gated on a Bessel head.
  - `"ParallelMixedTower"` — `Integrate\`ParallelMixedTower[f, x]` (parallel
    Risch-Norman over a simple radical in a mixed transcendental tower).
  - `"Trager"` — `Integrate\`Trager[f, x]`: Trager's algorithm (1984) for algebraic
    functions of x over Qbar: one radical `r(x)^(1/n)` (the core case), several or
    nested radicals and the real root `Surd`, through the general plane-curve engine,
    with algebraic-number constants and symbolic parameters (the exact scope and its
    open sites: "Scope: Trager's algorithm over Qbar(x)" below). Inside that scope it
    is a decision procedure: an elementary antiderivative is found if one exists, and
    otherwise `Integrate::nonelem` is issued with a proof. Written in Mathilda's own
    language (`src/internal/trager/`). Also a stage of the Automatic cascade (see
    "Trager and Bronstein in the Automatic cascade" below). See
    `### Integrate\`Trager` below.
  - `"Groebner"` — `Integrate\`Groebner[f, x]` (unreleased): the same pipeline with the
    logarithmic part of each component decided by the Groebner decision procedure on a
    one-point model of the curve (see `### Trager\`GroebnerLogPart` below): the C_ab
    model, else the ring of the functions with poles only at a rational place
    (`Trager\`OnePointModel`), or of its twist when it has no rational place found. It
    never falls back to Trager's construction: a constant field other than Q (which
    `Trager\`GroebnerLogPart` reduces by Galois descent, the pipeline does not), or a
    curve with no model, gives `{"failed", reason}` and `Integrate::tragerfail`, which
    names the method.
  - `"TragerKauers"` — `Integrate\`TragerKauers[f, x]`: the same pipeline with the
    logarithmic part found by Kauers' Groebner-basis heuristic (2008). It is faster
    on many inputs but incomplete: it declines where the heuristic does not close.
    Since the Groebner decision procedure (unreleased) a component with a one-point
    model is decided by it first (Kauers' per-factor ideals under the weighted order,
    then the Q-basis core); the lexicographic heuristic and Trager's construction run
    only when it declines. `Trager\`$LogPartEngineLog` records which engine answered.
    On a general plane curve over Q it runs under `KauersBudget` and hands a
    decline or an expired budget to Trager's construction (v0.7311; option
    `"GeneralKauersFallback"`, default True), as it already did over Q(params).
    Both Trager methods take the list form
    `Method -> {"Trager", "AlgebraicPart" -> ap}` (v0.7309): `"Trager"` (the
    default) finds the algebraic part on the integral basis, `"BronsteinLazy"` by
    Bronstein's lazy Hermite reduction (see "The algebraic part: the lazy Hermite
    reduction" under `### Integrate\`Trager`). Any other value is
    `Integrate::bdmtdopt` and the call stays unevaluated. The setting reaches the
    explicit stage only, never the Automatic cascade's own Trager calls.
  - `"Bronstein"` — `Integrate\`Bronstein[f, x]`: Bronstein's algorithm (1990) for
    mixed integrands with ONE radical on top of a Log/Exp tower. It is a decision
    procedure in its scope: an elementary antiderivative is found if one exists, and
    otherwise `Integrate::nonelem` is issued with a proof. Written in Mathilda's own
    language (`src/internal/bronstein/`). See `### Integrate\`Bronstein` below.
  - `"Bertrand"` — `Integrate\`Bertrand[f, x]`: Bertrand's algorithm (ISSAC '94) for
    hyperelliptic integrals, a rational function of x and ONE square root `Sqrt[b(x)]`,
    `b` in Q(x), whose curve has genus >= 1. It is a decision procedure in its scope
    (Risch-Trager specialised to `y^2 = f`, with Cantor's divisor arithmetic), and the
    Automatic cascade runs it just before Trager. Written in Mathilda's own language
    (`src/internal/bertrand/`). See `### Integrate\`Bertrand` below.
  - `"ParallelMixedSpecial"` — `Integrate\`ParallelMixedSpecial[f, x]` (the same
    over a mixed tower with **special-function kernels**, so the answer may carry
    `ExpIntegralEi`, `LogIntegral`, `Erf`/`Erfc`/`Erfi`, the incomplete
    `Gamma[s, z]`, `SinIntegral`/`CosIntegral`, or `EllipticF`/`EllipticE`/`EllipticPi`).  The worker answers with the pair
    `{answer, verified}`; a *verified* pair is unwrapped to the bare
    antiderivative, and anything else is a List, so `Head[r] === List` remains
    the caller's test for "no answer".  Two shapes are declines, not answers:
    an unverified pair `{answer, False}` becomes `{"failed", "the candidate
    antiderivative did not differentiate back to the integrand"}`, and an answer
    that still holds an `Inactive[Integrate]` (a kernel with no closed form; its
    derivative is its integrand, so it verifies vacuously) becomes `{"failed",
    ...}` -- on `Integrate`ParallelMixedSpecial`, on `Method -> "ParallelMixedSpecial"`
    and in the cascade alike.

    **Elliptic kernels.** First and second kind (`EllipticF`, `EllipticE`) on a
    cubic or a Legendre quartic `c0 (1 - g^2)(1 - k g^2)` pencil; the third kind
    (`EllipticPi`, a simple pole off the branch locus whose residue divisor Part II
    certifies non-torsion) on a cubic and on a Legendre quartic.  On the quartic the
    kernel `c(g)/(p(g) Sqrt[q])` is split with `p(-g)`: the even half is a sum of
    `EllipticPi[1/tau, ArcSin[g], k]/Sqrt[c0]` over the roots `tau` of `p(g)p(-g)` in
    `g^2`, the odd half is elementary (a quadratic radical after `t = g^2`).  The
    quartic is often the structure theorem's model of a cubic: `Sqrt[x^3 - x]` is
    read over `u = Sqrt[x]` as `Sqrt[u^4 - 1]`:

    ```
    In:  ParallelMixed`ParallelIntegrateSpecial[1/((x - 2) Sqrt[x^3 - x]), x]
    Out: -((Sqrt[1 - x] Sqrt[x] Sqrt[1 + x] EllipticPi[1/2, ArcSin[Sqrt[x]], -1])/Sqrt[-x + x^3])
    In:  ParallelMixed`ParallelIntegrateSpecial[1/((x - 3) Sqrt[1 - x^4]), x]
    Out: ArcTan[(-160 - 18 (-9 + x^2))/(8 Sqrt[5] Sqrt[1 - x^4])]/(8 Sqrt[5]) - EllipticPi[1/9, ArcSin[x], -1]/3
    ```

    (the factor `Sqrt[1 - x] Sqrt[x] Sqrt[1 + x]/Sqrt[x^3 - x]` is the locally
    constant branch factor that makes the Legendre form an antiderivative on the
    whole line).  Two CPU caps keep a decline prompt: Part II's non-torsion
    certificate on a third-kind pencil gets 5 s (`$ThirdKindPart2Budget`; it ran
    past the 45 s stage budget on `1/((1 + 3 x^2) Sqrt[(1 - x^2)(1 - 2 x^2)])`), and
    the Legendre presentation of one elliptic kernel gets 3 s
    (`$EllipticPresentBudget`; the Cardano roots of `1 + x + x^3` took more than
    45 s).  A third-kind answer with a single special term and a certified
    integrand skips the E4 elementary-part probes, which cannot replace a necessary
    term (half the cost of the cases that answer).

    **Public entry: `ParallelMixed`ParallelIntegrateSpecial[f, x, opts]`.**  The
    special-function stage with the user's contract: the antiderivative (verified
    and complete) or a status list (`{"not elementary", ...}`, `{"not in class", ...}`,
    `{"failed", reason, ...}`).  A C builtin, so it works in a fresh session: the
    first call loads `ParallelMixedSpecial.m` (and Part II).  Options:
    - `"Details" -> True`: an Association with `"Answer"`, `"Elementary"` (the
      elementary part), `"Terms"` (the special terms; `Answer == Elementary +
      Total[Terms]`, the parts read in the answer's own branch), `"Kernels"` (one
      Association per kernel: `"Kind"` -> `"Gamma"` with `"s"`, `"v"`, `"omega"`
      (the kernel is `omega`, the term `Gamma[s, -v]` up to a constant; s = 0 gives
      `ExpIntegralEi[v]`), `"Elliptic"` with `"Generator"`, `"Radicand"`, `"Power"`,
      or `"EllipticThirdKind"` with `"Generator"`, `"Radicand"`, `"Numerator"`,
      `"Pole"`; and in every case `"Coefficient"`, `"Kernel"` (the integrand
      element), `"Function"` (the special head(s)) and `"Term"`), `"Certificate"`
      (of non-elementarity), `"Independence"`, `"Necessity"` and `"Additive"`
      (True when only the additive split answered; the per-kernel keys are then
      `Missing`).  Every value is in x: no tower generator, no `Private` symbol, no
      timing.
    - `"Partial" -> True`: `I + Inactive[Integrate][r, x]` when no complete answer
      exists (`IntegrateSurfacePartial`); a "partial" answer that leaves the whole
      integrand inactive is still a decline.
    - `"Verbose" -> True`: the research trace (Print).

    ```
    In:  ParallelMixed`ParallelIntegrateSpecial[E^x Log[x], x, "Details" -> True]
    Out: <|"Answer" -> -ExpIntegralEi[x] + E^x Log[x], "Additive" -> False,
           "Elementary" -> E^x Log[x], "Terms" -> {-ExpIntegralEi[x]},
           "Kernels" -> {<|"Kind" -> "Gamma", "s" -> 0, "v" -> x, "omega" -> E^x/x,
              "Coefficient" -> -1, "Kernel" -> E^x/x, "Function" -> ExpIntegralEi,
              "Term" -> -ExpIntegralEi[x]|>},
           "Certificate" -> {"not elementary", "no solution at proved bounds with a
              complete logand set and a residue-free residual (Proposition 9.2(b))", {1, 2, 1}},
           "Independence" -> {True, {"a single special term: necessary by the certificate"}},
           "Necessity" -> "necessary: the integrand has no elementary integral; ..."|>
    ```

    An integral that a kernel substitution or a tower generator leaves inactive
    is now read back as an integral in x (`Inactive[Integrate][h(phi) phi', x]`),
    not with the generator's value as its variable (`Inactive[Integrate][..., Sqrt[x]]`
    before).

    **Measured on the 312-case stress corpus of the paper** (120 s cap, against
    the three reference ports, which all score 305 PASS / 7 HONEST):
    Mathilda **247 PASS, 51 HONEST, 11 WEAK, 3 FAIL**, with **no false
    certificate**. Seven groups are at parity. 39 of the 51 HONEST (46 in total, 7 of them HONEST in the reference too) are strict
    mode withholding an answer that is already correct and identical to
    Mathematica's — `Exp[-x^2]` → `-Sqrt[Pi] Erfc[x]/2`, `Exp[-x^3]` →
    `-Gamma[1/3, x^3]/3` — for want of a non-elementarity certificate, and all 11
    WEAK are the partial mode leaving exactly those sub-integrands in the
    remainder for the same reason. The cause is Part II's `q =!= None` guard on
    the holomorphic-remainder certificate (the T2/T10 false-certificate
    protection, absent from the research reference), so it is one root cause for
    50 of the 58 differing cases and it predates this stage. On the 247 cases it does
    close, Mathilda is the fastest of the four ports (0.070 s median against
    Mathematica's 0.110 s).
  - `"Undefined"` — `Integrate\`Undefined[f, x]`. A by-parts residual it
    cannot close stays in the answer as a partial result
    (`Integrate[x f'[x], x]` -> `x f[x] - Integrate[f[x], x]`; the residual is
    lower in the derivative tower and has already been through the cascade),
    and that ends the cascade like a closed answer. An answer containing a
    constant multiple of its own input integral is a decline: the cascade
    continues, and the pinned method stays unevaluated
    (`Integrate[f'[x] g'[x], x, Method -> "Undefined"]`).
  - `"Symmetry"` — origin-symmetry reduction for an interval `[-c, c]`, `c`
    finite or `Infinity` (`Integrate\`Symmetry[f, {x, -c, c}]`): an odd integrand
    integrates to `0`, an even one to `2 Integrate[f, {x, 0, c}]`. The parity is
    proved by `Simplify`. The odd value is claimed only for a convergent
    integral: the convergence certificate `integrate_absolutely_integrable`
    (shared with King; every singular point of `f` — the poles of `f`, of the
    `Tan`/`Cot`/`Sec`/`Csc` heads and of every inner argument, all decided —
    must have a local exponent `< 1`, `|x - p|^(9/10) f` bounded, and an infinite
    end must decay faster than `1/x`) proves it without any antiderivative, so
    `Integrate[x^3 Cos[x]/(1 + x^4), {x, -1, 1}] = 0` although the half has no
    closed form; failing the certificate, the half integral must close to a
    finite value. A divergent principal value is never reported as `0`. An
    interval that is one period of a trigonometric `f` (`f(x + b - a) == f(x)`
    proved, `b - a` a rational multiple of `Pi`) is first moved to the centred
    period `[-(b-a)/2, (b-a)/2]`: `Integrate[Sin[x]^5, {x, Pi/3, Pi/3 + 2 Pi}] = 0`.
    The even value `2 half` is tidied by `Simplify`, except when the half holds
    a nested radical (`Sqrt[2 + 2 Sqrt[2]]`): `Simplify` then builds an
    algebraic extension tower whose GCDs swell, and
    `Integrate[1/(x^4 - 2 x^2 + 2), {x, -5, 5}]` ran past 60 s although its half
    takes 0.2 s. Such a half is doubled by distributing the 2 and nothing more
    (0.1 s).
    Under Automatic it runs after Piecewise and Residue and before
    Newton-Leibniz.
  - `"Glasser"` — Glasser's Master Theorem over the whole line
    (`Integrate\`Glasser[f, {x, -Infinity, Infinity}]`); see **Glasser's Master
    Theorem** below. Under Automatic it runs after Piecewise and before Residue
    and Symmetry.
  - `"WallisSeries"` (issue #283) — the integral representations of the Bessel
    and Struve functions (DLMF 10.9, 10.32, 11.5; G&R 3.71x-3.93x): a
    trigonometric polynomial times `E^`, `Cos`, `Sin`, `Cosh` or `Sinh` of
    `a Sin[x] + b Cos[x]` (plus a constant, and an integer multiple of `x`
    inside `Cos`/`Sin`), over `{x, a, b}` with both endpoints integer multiples
    of `Pi/2` (`src/internal/WallisSeries.m`). The method:
    1. the kernel functions are written in exponentials
       `E^(c0 + I m x + α Sin[x] + β Cos[x]) P(Sin[x], Cos[x])`, and
       `E^(I m x) = (Cos[x] + I Sin[x])^m` joins the polynomial `P`;
    2. with both `α`, `β` non-zero, the reflection `x = θ0 - t` turns the
       argument into `R Sin[t]`, `R^2 = α^2 + β^2`; this keeps a whole number
       of periods, and over part of a period the stage declines;
    3. the interval is cut into quarter periods, each mapped onto
       `J(c; p, q) = ∫_0^(Pi/2) E^(c Sin[t]) Sin[t]^p Cos[t]^q dt` (quarters are
       grouped by residue mod 4, so a long interval costs nothing more);
    4. `J` is integrated term by term in its power series (Wallis integrals
       `Beta[(k+1)/2, (q+1)/2]/2`). Each parity half is a hypergeometric
       series in `c^2`, summed exactly from its term ratio:
       `J = B((p+1)/2, (q+1)/2)/2 1F2((p+1)/2; 1/2, (p+q+2)/2; c^2/4) +
       c B((p+2)/2, (q+1)/2)/2 1F2((p+2)/2; 3/2, (p+q+3)/2; c^2/4)`;
    5. each `1F2` is reduced by `FunctionExpand` (Roach's formula
       representations) to `BesselI`/`StruveL` (or `BesselJ`/`StruveH` for a
       circular kernel, from the argument `-w^2/4`) or elementary functions,
       and an `A K_0 + B K_1` answer is written `λ K_n` when the Lommel
       recurrence shows it is one.

    The answer is exact; no quadrature is consulted. Examples:
    `Integrate[Exp[Sin[x]], {x, 0, Pi}]` is `Pi (BesselI[0, 1] + StruveL[0, 1])`,
    `Integrate[Cos[n x - z Sin[x]], {x, 0, Pi}]` is `Pi BesselJ[n, z]` (n = 2, 3, ...),
    `Integrate[Exp[z Cos[x]] Cos[5 x], {x, 0, Pi}]` is `Pi BesselI[5, z]`,
    `Integrate[Sin[z Sin[x]], {x, 0, Pi}]` is `Pi StruveH[0, z]`,
    `Integrate[Exp[-z Cos[x]], {x, 0, Pi/2}]` is `Pi (BesselI[0, z] - StruveL[0, z])/2`,
    `Integrate[Exp[a Sin[x] + b Cos[x]], {x, 0, 2 Pi}]` is
    `2 Pi BesselI[0, Sqrt[a^2 + b^2]]`. It declines a non-polynomial
    trigonometric factor (`Tan[x]`, `1/x`), a kernel argument not linear in
    `Sin[x]`, `Cos[x]` (`Sin[x]^2`, `Sin[2 x]`), a non-integer frequency, an
    endpoint off the `Pi/2` grid, and `α`, `β` both non-zero over part of a
    period. A symbolic frequency `Cos[n x]` is outside the class. Under
    Automatic it runs after Glasser and before Residue (two structural tree
    walks reject every other integrand).
  - `"Beta"` — Euler-Beta reduction on `[0,1]`
    (`Integrate\`Beta[f, {x, 0, 1}]`): `x^(k-1) (1-x)^(l-1) → Beta[k, l]`, with
    `Log[x]^i Log[1-x]^j` weights giving the mixed parameter derivative of
    `Beta`. Gated on `Re[k] > -j && Re[l] > -i`: a `Log[1-x]^j` weight vanishes
    like `x^j` at 0 (and `Log[x]^i` like `(1-x)^i` at 1), widening the strip, and
    on the widened part the value is the removable limit of the derivative
    (`Integrate[Log[x] Log[1-x]/x, {x,0,1}]` → `Zeta[3]`,
    `Integrate[Log[1-x]/x, {x,0,1}]` → `-Pi^2/6`). `PolyGamma[n, k]` at positive
    integers in the value is written with `Zeta[n+1]`. The boundary
    substitution is a muted probe, so it raises no `Infinity::indet`.
    A polynomial prefactor `P(x)` of the kernel `x^(k-1) (1-x)^(l-1)` is
    expanded by linearity into `Sum p_j Beta[k + j, l]`, with the convergence
    condition of the lowest-order term (issue #269): the centred Beta moment
    `Integrate[(x - a/(a+b))^2 x^(a-1) (1-x)^(b-1)/Beta[a, b], {x, 0, 1}]` is
    `a b/((a+b)^2 (1+a+b))` in 0.03 s.
  - `"TrigPower"` — `Sin[x]^m Cos[x]^n` over a canonical trig interval
    (`Integrate\`TrigPower[f, {x, 0, c}]`): over `[0, Pi/2]` it is
    `Beta[(m+1)/2, (n+1)/2]/2`; over `[0, Pi]`/`[0, 2Pi]` the standard parity
    multipliers apply (an odd power integrates to `0`).  The parity rules hold
    only when every quarter-period piece converges, so the stage first runs
    the convergence certificate: `Integrate[Sin[x]^(-3/2) Cos[x], {x, 0, Pi}]`
    diverges (idiv, unevaluated), and `Integrate[Sin[x]^a Cos[x], {x, 0, Pi}]`
    is `ConditionalExpression[0, Re[a] > -1]`.
    Under Automatic, `Beta`, `TrigPower` and the Mellin/Ramanujan method
    (below) — all deterministic and correct-by-construction, gated by a cheap
    interval/shape test — run **before** Newton-Leibniz (confidence-first
    ordering, after residue/symmetry): a symbolic-exponent integrand they own
    (`x^(s-1) f`, `Sin^a Cos^b`) closes at once, instead of first driving FTC
    into a doomed elementary-antiderivative search. FTC still owns the
    integer-power and genuinely-elementary cases they decline on.
    Two further pre-FTC stages under `"Beta"` integrate nothing themselves:
    they rewrite a symbolic-exponent integrand into a shape the `[0,1]` Beta
    stages own (Beta, Half-Beta, Euler 2F1) and decline unless one of those
    closes it. The value is written with `Gamma` (`Beta[p, q] →
    Gamma[p] Gamma[q]/Gamma[p + q]`).
    - **`t = Tan[x]`** on `[0, b]`, `0 < b ≤ Pi/4`, then `t → Tan[b] t`.
      Every base the substitution produces (`t`, `1 + t^2`, `1 − t^2`) is
      positive there, so `PowerExpand` is exact, and the exponents are then
      expanded. Roach 2008 #9:
      `Integrate[Cos[x]^(-2a-2) Cos[2x]^a, {x, 0, Pi/4}, Assumptions -> a > 0]`
      → `Sqrt[Pi] Gamma[1 + a]/(2 Gamma[3/2 + a])` in 0.01 s. Before, the
      cascade spent 66 s in Newton-Leibniz (ParallelMixedTower ran to its 45 s
      backstop) and declined.
    - **By parts** on `[0, 1]` for `C x^p ArcSin[x]` or `C x^p ArcCos[x]`:
      the boundary term `C u(1)/(p + 1)` plus a Half-Beta remainder. It needs
      `Re[p] > −1`: when that follows from the assumptions the value is bare,
      when they refute it the stage declines, and otherwise the value is a
      `ConditionalExpression`. Roach 2008 #7:
      `Integrate[ArcSin[x] x^(2n-1), {x, 0, 1}, Assumptions -> n > 0]` →
      `(Pi − Sqrt[Pi] Gamma[1/2 + n]/Gamma[1 + n])/(4n)` in 0.05 s, where it
      used to take 55–180 s (Newton-Leibniz, then a 125 s DiffUnderInt
      descent, then Roach).
    The Beta convergence-strip gate also tries `Refine` when `Simplify`
    leaves the strip unreduced, so `Integrate[x^(2n)/Sqrt[1 - x^2], {x, 0, 1},
    Assumptions -> n > 0]` is `Beta[1/2 + n, 1/2]/2`, not a
    `ConditionalExpression` on `1/2 + n > 0`.
  - `"NewtonLeibniz"` — the real-axis definite-integral mechanism (implicit for
    the `{x, a, b}` form); see **Definite integration** below.
  - `"LineIntegral"` — the complex contour mechanism (implicit for the
    `{x, z0, …, zn}` form); see **Complex line integration** below.
  - `"DiffUnderInt"` (alias `"DifferentiationUnderIntegral"`) — definite
    integration by differentiation under the integral sign (Feynman's trick);
    `Integrate\`DiffUnderInt[f, {x, a, b}]`. Tried last in the definite cascade
    (after residue and Newton-Leibniz). See **Differentiation under the integral
    sign** below.
  - `"SinPowerMonomial"` — `Sin[r x]^k / x^m` on `[0, Infinity)` (the ssp
    family); `Integrate\`SinPowerMonomial[f, {x, 0, Infinity}]`.  The
    TrigReduce/Mellin sum is an analytic continuation in `s = 1 - m`, so the
    stage first proves convergence (at 0: `m < k + 1`; at Infinity: `m > 1`,
    or `m = 1` with odd `k`): `Sin[x]/x^3`, `Sin[x]^2/x^4`, `Sin[x]^3/x^5` and
    `Sin[x]^2/x` diverge (idiv, unevaluated).
  - `"OscillatoryPower"` — Fresnel-type `Cos[b x^n]` / `Sin[b x^n]` on
    `[0, Infinity)`; `Integrate\`OscillatoryPower[f, {x, 0, Infinity}]`.  An
    exponential kernel `E^(c x^n)` has its strip decided from `Re c` and
    `Im c`: decay (`Re c < 0`) needs `Re s > 0`, a pure oscillation
    (`Re c = 0`, `c != 0`) needs `0 < Re s < n`; a symbolic `c = I r` gives the
    condition `Element[r, Reals] && r != 0`.  `Integrate[Exp[I x^2], {x, 0,
    Infinity}]` is `(1/2 + I/2) Sqrt[Pi]/Sqrt[2]` with no condition (it was
    conditioned on `-I > 0`, with `Greater::nord`).
  - `"RationalLog"` — `R(x) Log[x]^n` on `[0, Infinity)` for a proper rational
    `R` whose poles lie on the negative real axis, each linear factor of any
    slope (`(alpha x + beta)^-p = alpha^-p (x + beta/alpha)^-p`, `beta/alpha >
    0`); `Integrate\`RationalLog[f, {x, 0, Infinity}]`.  Convergence is proved
    first: `R` must decay like `x^-2` (`Log[x]/(x + 1)` diverges).
  - `"RamanujanMasterTheorem"` (alias `"Mellin"`) — half-line `∫₀^∞ x^{s-1} f(x) dx`
    by the Mellin-transform / Ramanujan Master Theorem method;
    `Integrate\`RamanujanMasterTheorem[f, {x, 0, Infinity}]`. Under Automatic it
    runs before Newton-Leibniz (and before DiffUnderInt). See **Mellin / Ramanujan
    Master Theorem** below.
  - `"IntegralRepresentation"` — a half-line integrand that IS a classical
    integral representation of a special function;
    `Integrate\`IntegralRepresentation[f, {x, 0, Infinity}]`. Families:
    `E^(-p x) BesselJ[nu, q x]` → Laplace-Bessel
    `(Sqrt[q^2+p^2]-p)^nu/(q^nu Sqrt[q^2+p^2])` (`p>0`);
    `BesselJ[0, a x] {Cos,Sin}[b x]` → the Weber–Schafheitlin discontinuous
    integral, a branch chosen by the proved ordering — `Cos`: `1/Sqrt[a^2-b^2]`
    (`a>b>0`) or `0` (`b>a>0`); `Sin`: `0` (`a>b>0`) or `1/Sqrt[b^2-a^2]`
    (`b>a>0`); undecided / `a==b` (divergent) declines;
    `E^(-A Cosh[x]) Cosh[n x]` → `BesselK[n, A]` (`A>0`);
    `x^(nu-1) E^(-A x - B/x)` → `2 (B/A)^(nu/2) BesselK[nu, 2 Sqrt[A B]]`
    (`A,B>0`; `nu` a half-integer gives an elementary form, e.g.
    `E^(-A x - B/x)/Sqrt[x]` → `Sqrt[Pi/A] e^(-2 Sqrt[A B])`);
    `Cos[p x^3 + q x]` → `Pi (3p)^(-1/3) AiryAi[q (3p)^(-1/3)]` (`p>0`, `q` real);
    `x^(s-1) E^(-a x)/(1 - z E^(-c x))` → `c^(-s) Gamma[s] LerchPhi[z, s, a/c]`, and
    `Gamma[s] HurwitzZeta[s, a/c]` when `z = 1` (the Lerch/Hurwitz representation;
    `a,c>0` gated separately so the scaled `a/c>0` discharges, `Re s>1` when `z=1`
    else `Re s>0`) — e.g. `E^(-a x) x^(s-1)/(1-E^(-x))` → `Gamma[s] HurwitzZeta[s, a]`.
    Each gate is proved from Assumptions; correct-by-construction, no NIntegrate.
    Every family's value is also passed through the shared convergence
    certificate (the Laplace-Bessel identity holds only for `Re nu > -1`:
    `E^(-x) BesselJ[-7/5, x]` diverges at 0 and is left unevaluated; a symbolic
    `nu` gives `ConditionalExpression[..., Re[nu] > -1]`; a negative integer
    order is reflected, `J_{-n} = (-1)^n J_n`).  The three families the
    certificate cannot read (`E^(-A Cosh[x])`, the essential `E^(-B/x)` at 0,
    the Lerch denominator) rely on their own complete gates.
    Under Automatic it runs after Ramanujan, before Newton-Leibniz.  (The Euler
    finite-interval generalization `x^(a-1)(1-x)^(b-1)(alpha+beta x)^e` on `[0,1]`
    → `alpha^e Beta[a,b] Hypergeometric2F1[-e, a, a+b, -beta/alpha]` runs under the
    `"Beta"` mechanism — e.g. `x^(a-1)(1-x)^(b-1)/(x+c)^(a+b)` on `[0,1]`.)
  - `"Piecewise"` — a piecewise integrand built from `Abs`, `Sign`,
    `HeavisideTheta`, `UnitStep`, `Ramp`, `Min`, `Max`, or `Piecewise` whose arguments
    depend on `x` (`Integrate\`Piecewise[f, {x, a, b}]`); `UnitBox`/`HeavisidePi`,
    `UnitTriangle`/`HeavisideLambda` and `Clip` are first rewritten into those
    heads (`UnitStep[u + 1/2] - UnitStep[u - 1/2]`, `Ramp[1 - Abs[u]]`,
    `Max[lo, Min[u, hi]]`; equal except on a finite set), so
    `Integrate[UnitTriangle[x] Cos[x], {x, -2, 2}] = 2 - 2 Cos[1]`. A branch
    argument that itself holds branch heads (`Abs[Abs[x] - 1]`,
    `Sign[Abs[x - 1] - 1]`) is solved piece by piece: its own breakpoints split
    the interval, each piece resolves the inner heads to one branch, and only
    the roots of that branch inside its piece are kept, to any depth
    (`Integrate[Abs[Abs[x] - 1], {x, -2, 2}] = 2`). It collects the
    breakpoints where a branch switches (root of the `Abs`/`Sign`/step argument,
    `u == v` for `Min`/`Max`, a `Piecewise` condition boundary), keeps the ones
    strictly interior to `(a, b)` — decided assumption-aware with `Refine` — and
    sorts them; on each sub-interval the integrand reduces to its single active
    branch (chosen by a *proved* sign of each governing argument at an interior
    test point), integrates that with the ordinary cascade, and sums. A branch
    is taken only when its governing inequality is proved under the assumptions,
    so an undecidable breakpoint position or branch sign leaves the integral
    unevaluated. Under Automatic it runs early — right after the `DiracDelta`
    sifting, ahead of residue/FTC (none of which model a branch switch) — and
    declines cheaply (no branch-defining head) for every other integrand. E.g.
    `Integrate[Abs[x - a], {x, 0, 2a}, Assumptions -> a > 0] -> a^2`,
    `Integrate[Min[x, a], {x, 0, 2a}, Assumptions -> a > 0] -> 3 a^2/2`,
    `Integrate[HeavisideTheta[a - x], {x, 0, Infinity}, Assumptions -> a > 0] -> a`.
    `If[c, t, f]` is read as `Piecewise[{{t, c}}, f]` and `Mod[g, m]` (numeric
    `m`) as `g - m Floor[g/m]`, like `Boole`. The step heads `Floor`, `Ceiling`,
    `IntegerPart`, `FractionalPart` and `Round` jump where their argument `g`
    crosses an integer: for a linear `g` at each `x = (k - c0)/c1`, and for a
    non-linear `g` on a finite numeric range at the solutions of `g == k` for
    every integer `k` in the range of `g` (its values at the ends and at the
    zeros of `g'`; `g` must have no pole on the range, and at most 64 jumps), so
    `Integrate[Floor[x^2], {x, 0, 2}] = 5 - Sqrt[2] - Sqrt[3]`,
    `Integrate[Floor[1/x], {x, 1/4, 1}] = 13/12` and
    `Integrate[Mod[x, 1], {x, 0, 3}] = 3/2`.
    Two refinements extend its reach: a **perfect-square radical** is first
    normalized to its `Abs` form under a real integration variable
    (`Sqrt[1 - Cos[2x]] -> Sqrt[2] Abs[Sin x]`, so `∫₀^{2π} Sqrt[1-Cos[2x]] dx =
    4 Sqrt[2]`); and a breakpoint `Solve` returns as a **periodic family**
    (`ConditionalExpression[Pi + 2 C[1] Pi, …]`) is enumerated to its concrete
    members inside the interval, so `∫₀^{2π} Abs[Sin x] dx = 4` splits at the
    interior `x = π`. A sub-interval proved to lie in `x <= 0` is integrated under
    the reflection `x -> -x`, keeping a resolved `Abs` branch real
    (`∫_{-1}^{1} Sign[x] Abs[x]^a dx = 0`, not a complex `(-1)^(1+a)` artifact).
  - `"SeriesExpansion"` (alias `"SeriesTermByTerm"`) — a log-weighted rational
    integral `R(x) Log[x]^k` (`k >= 1`) on `[0,1]` with a root-of-unity
    denominator `1 ± x^d` (`Integrate\`SeriesExpansion[f, {x, 0, 1}]`). Expands the
    geometric series `1/(1 ∓ x^d) = Σ (±1)^n x^{dn}`, integrates term-by-term with
    the exact identity `∫₀¹ x^m Log[x]^k dx = (-1)^k k!/(m+1)^(k+1)`, and resums
    each residue class with `Sum[]` (→ `Catalan`, `DirichletBeta`, `Zeta`). The
    general coefficient is produced by exact cyclotomic divisibility, not inferred
    from samples, and the value is cross-checked against `NIntegrate`. It is the
    alternating sibling of the `"Beta"`-family `integrate_ratlog01_try` (which owns
    the `1 - x^m` HurwitzZeta case and runs first); this closes the `1 + x^d`
    alternating case. E.g. `Integrate[Log[x]/(1+x^2), {x,0,1}] = -Catalan`,
    `Integrate[Log[x]^2/(1+x^2), {x,0,1}] = Pi^3/16`,
    `Integrate[Log[x]^2/(1+x), {x,0,1}] = (3/2) Zeta[3]`. Constant factors and the
    content of the denominator are factored out first, so symbolic parameters may
    stand there and in the numerator's coefficients:
    `Integrate[c Log[x]/(1+x^2), {x,0,1}] = -c Catalan`,
    `Integrate[Log[x]/(c + c x^2), {x,0,1}] = -Catalan/c`; the `NIntegrate` check
    then gives the parameters values drawn from the Assumptions region (see
    `"FeynmanParameter"`). Under Automatic it runs in
    the pre-FTC `[0,1]` block (these integrands have non-elementary PolyLog
    antiderivatives).
  - `"King"` (alias `"Reflection"`) — the general King reflection `x -> a+b-x` on a
    finite interval (`Integrate\`King[f, {x, a, b}]`):
    `Integrate[f,{x,a,b}] = (1/2) Integrate[f(x)+f(a+b-x),{x,a,b}]`, and when the
    reflected sum `f(x)+f(a+b-x)` is a constant `c` the value is `c (b-a)/2`. Closes
    e.g. `Integrate[1/(1+Tan[x]^Sqrt[2]), {x,0,Pi/2}] = Pi/4` — and the whole
    `1/(1+Tan[x]^s)` family for any real `s` — which has no elementary
    antiderivative. The constant is read at the midpoint, screened numerically, and
    cross-checked against `NIntegrate` (a mis-detected constancy fails the check and
    declines, so no wrong answer). When the reflected sum is not constant but
    **simpler** — measured over the exponential field, so it does not depend on
    how `Simplify` writes `h`: after `TrigToExp`, each `E^(c x + d)` with exact
    complex-rational `c` is a point of a Q-lattice and every other kernel is
    opaque; `h` is simpler when its opaque kernels are `f`'s, its lattice lies in
    the span of `f`'s, and opaque count + lattice rank strictly drops — the value
    is half the integral of `h`:
    `Integrate[Cos[x]/(1 + E^x), {x, -Pi/2, Pi/2}] = 1` (`h = Cos[x]`),
    `Integrate[Cos[x]^4/(1 + E^(3 x)), {x, -Pi/2, Pi/2}] = 3 Pi/16` (`h =
    Cos[x]^4`, which `Simplify` writes with `Cos[2 x]` and `Cos[4 x]`: rank 1
    against `f`'s rank 2), `Integrate[x^2/(1 + 2^x), {x, -1, 1}] = 1/3`, likewise
    cross-checked. A rearrangement of the same kernels (`1/(5 - 4 Cos[x]) +
    1/(5 + 4 Cos[x])`, rank 1 both) is not simpler. The `x·g(x)`, `g`-invariant reflection (in the `"Beta"` file)
    belongs to the method and runs under `Method -> "King"` too. A pole the
    detector places inside `(a, b)` (including one inside an atomic head, `Tan[x]`)
    requires the convergence certificate, so `Integrate[Tan[x], {x, -2, 2}]`
    (reflected sum 0) is not reported as `0`. It is numeric-only: a parametric
    integrand is out of scope, and so is an integrand with an undefined function
    of `x` (`f[x] - f[1 - x]`), which declines silently: its numeric screen
    avoids the reflection's fixed point `(a+b)/2`, where such an integrand
    cancels to a number. Under Automatic it runs before Newton-Leibniz.
    Both forms decline at once, before any `Simplify`, when the reflection maps
    an exponential kernel `E^p` (`p` a polynomial of degree >= 2 after
    `TrigToExp`) to one algebraically independent of `f`'s, i.e. when
    `p(a+b-x) -+ p(x)` is not constant (issue #275). The reflected expression
    then carries a new transcendental, so it is never simpler and `g` is never
    invariant. `Integrate[x Sin[Pi x^4/2], {x, 0, 4}]` (`FresnelS[16]/2`) went
    from over 30 s to 0.01 s.
    The `NIntegrate` cross-checks of King, Newton-Leibniz, `"LineIntegral"`,
    `"DiffUnderInt"` and the assumption-region sampler share one silent probe
    (`integrate_nintegrate_probe`, `src/calculus/integrate_sample.c`): it runs
    muted and invisible to `Check[]`, reads the quadrature's result without
    re-evaluating it, and does not probe an undefined function of `x`. A pinned
    method that declines prints nothing.
  - `"FeynmanParameter"` — the Frullani-logarithm family on `[0,1]`
    (`Integrate\`FeynmanParameter[f, {x, 0, 1}]`), by differentiation under the
    integral sign w.r.t. the exponent (the integrand's parameter, hence the name;
    it does **not** apply the Feynman parametrisation
    `1/(A B) = Integrate[1/(u A + (1-u) B)^2, {u,0,1}]`, whose integrals the
    Newton-Leibniz and Beta stages close):
    `Integrate[(Σ cᵢ x^{eᵢ})/Log[x], {x,0,1}] = Σ cᵢ Log[eᵢ+1]`, valid when
    `Σ cᵢ = 0` (so the `1/Log[x]` singularity at `x=1` is integrable) and each
    `eᵢ+1 > 0` (proved from Assumptions). The numerator is expanded into its
    monomial basis first, so a factored form is in scope, with symbolic exponents
    and coefficients: `(1-x)^2/Log[x] → Log[3/4]`, `c (x-1)/Log[x] → c Log[2]`,
    `(x^a-1)(x^b-1)/Log[x] → Log[1+a+b] - Log[1+a+b+a b]`. The inner `x`-power
    integral is taken directly as `1/(e+1)`. E.g. `(x^a-1)/Log[x] → Log[a+1]`
    (`a>-1`), `(x^a-x^b)/Log[x] → Log[(a+1)/(b+1)]`. The value is checked against
    `NIntegrate` at up to two points of the parameters drawn from the Assumptions
    region (a table of generic rationals at several scales and signs, kept where
    the Assumptions hold, else `FindInstance`; `src/calculus/integrate_sample.c`),
    so `-1 < a < 1` and `a > 30` verify; any disagreement declines. `1/Log[x]`
    (coefficient sum `≠ 0`, divergent) declines. Under Automatic it runs in the
    pre-FTC `[0,1]` block.
  The definite mechanisms name themselves only: the actual mechanism is
  chosen from the spec type, so on a definite integral any *other* method name
  is passed through to the inner indefinite integration that produces the
  antiderivative, and every definite-only method name (`NewtonLeibniz`,
  `LineIntegral`, `Residue`, `DiffUnderInt`, `RamanujanMasterTheorem`,
  `Symmetry`, `Beta`, `TrigPower`, `SinPowerMonomial`, `OscillatoryPower`,
  `RationalLog`, `IntegralRepresentation`, `MeijerConvolution`, `Piecewise`,
  `SeriesExpansion`, `King`, `FeynmanParameter`, `Glasser`, `WallisSeries`) on the indefinite
  `Integrate[f, x, …]` form is a no-op: it stays unevaluated, at once and with
  no message (a recognised method that does not apply declines silently).
  `Roach` is not definite-only: its indefinite form (Adamchik-Marichev eq. 26)
  answers.
  Unknown method names emit `Integrate::method` and bubble back. Any other
  trailing argument is `Integrate::optx` (a rule naming no option of
  `Integrate`: `Integrate[x, {x, 0, 1}, Foo -> 1]`) or `Integrate::nonopt` (not
  a rule), and the call stays unevaluated. `Options[Integrate]` is the
  reference's `{Assumptions :> $Assumptions, GenerateConditions -> Automatic,
  GeneratedParameters -> None, PrincipalValue -> False}` followed by Mathilda's
  `Method -> Automatic, TimeConstraint -> 3`; `GeneratedParameters` is accepted
  and has no effect (no stage introduces parameters).
- Universal correctness predicate: `Cancel[Together[D[Integrate[f,x],x] - f]] === 0`.

**Attributes:** `Protected`.

## References

**See also:** [Abs](../../arithmetic/Abs/), [Sign](../../arithmetic/Sign/), [UnitStep](../../elementary-functions/UnitStep/), [Boole](../../control-flow/Boole/), [Piecewise](../../control-flow/Piecewise/), [Max](../../data-structures/Max/), [Min](../../data-structures/Min/), [$Assumptions](../../simplification/$Assumptions/)

- Bronstein, "Symbolic Integration I: Transcendental Functions", 2nd ed. (Springer, 2005).
- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (Kluwer, 1992), ch. 11–12.
- M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed. (Springer, 2005).
- B. M. Trager, "Algebraic Factoring and Rational Function Integration", ACM SYMSAC 1976.
- K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra* (Kluwer, 1992).
- D. J. Jeffrey, A. D. Rich, "The Evaluation of Trigonometric Integrals Avoiding Spurious Discontinuities", ACM TOMS 20(1), 1994, 124–135.
- G. W. Cherry, "Integration in Finite Terms with Special Functions: The Logarithmic Integral", SIAM J. Comput. 1986.
- G. W. Cherry, "An Analysis of the Rational Exponential Integral", SIAM J. Comput. 18(5), 1989.
- S. Blake, "Parallel Integration over Simple Radical Extensions II" (ParallelMixedTower / ParallelMixedSpecial).
- S. Blake, "A Generalisation of Goursat's Algorithm for Integration in Finite Terms" and "A Fourth-Root Generalisation of Goursat's Algorithm".
- K. Roach, "Symbolic Integration", 1992 (undefined-function integrands, §1.7).
- Boulnois, arXiv:2308.09619 — differentiation under the integral sign framed as a first-order ODE in the parameter.
- CRC Standard Mathematical Tables, 31st ed. — reference integral tables.
- Source: [`src/calculus/integrate.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/integrate.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)

## Notes & additional examples

### Notes

- **Forms.** `Integrate[f, x]` (indefinite, no constant of integration), `Integrate[f, {x, a, b}]` (definite, including improper bounds), iterated `Integrate[f, {x, a, b}, {y, c, d}]` (innermost spec last), and complex line integrals `Integrate[f, {z, z0, z1, …}]` along a polyline. A `List` integrand threads; `Integrate` itself is not `Listable`, so a range spec is never threaded over. Attributes: `Protected`.
- **Options.** `Method -> Automatic | "name"` (a named method runs that one stage with no fallback), `Assumptions -> cond` (used by the definite stages to prove convergence strips and parameter signs; the result is then `Refine`d under it), `PrincipalValue -> True` (Cauchy principal value at interior poles), and `TimeConstraint -> 3` (seconds for the automatic indefinite cascade; `Infinity` removes the bound; a pinned `Method` is unbounded unless you pass one).
- **Method names.** Indefinite: `"BronsteinRational"`, `"Undefined"`, `"LinearRadicals"`, `"QuadraticRadicals"`, `"LinearRatioRadicals"`, `"ChebychevAlgebraic"`, `"Weierstrass"`, `"DerivativeDivides"` (or `{"DerivativeDivides", "Substitution" -> u}`), `"RischTranscendental"`, `"CRCTable"`, `"PolyLogLadder"`, `"ParallelMixedTower"`, `"GeneralisedGoursat"`, `"ParallelMixedSpecial"`. Definite: `"NewtonLeibniz"`, `"Residue"`, `"Symmetry"`, `"Piecewise"`, `"Beta"`, `"TrigPower"`, `"SeriesExpansion"`, `"FeynmanParameter"`, `"King"`, `"Mellin"` (= `"RamanujanMasterTheorem"`), `"IntegralRepresentation"`, `"MeijerConvolution"`, `"SinPowerMonomial"`, `"OscillatoryPower"`, `"RationalLog"`, `"DiffUnderInt"`, `"LineIntegral"`.
- **Answer quality.** The cascade prefers an elementary answer; special functions (`Erf`, `ExpIntegralEi`, `PolyLog`, `FresnelS`, the elliptic family, …) come only from stages that need them. Antiderivatives are not post-simplified, so the form can differ from Mathematica's by a constant or by an equivalent rearrangement. `Integrate::nonelem` reports a proof of non-elementarity only when no later stage answers.
- **Soundness.** Every definite stage either is correct by construction behind proved gates (residue, Beta, Mellin strips) or is cross-checked numerically; a value still containing the integration variable is discarded, a pole on the path gives `Integrate::idiv` and stays unevaluated, and an undecidable case is left unevaluated rather than guessed.
- **Inexact input.** Machine or arbitrary-precision coefficients are rationalised, integrated exactly, and numericalised back at the input precision. For a purely numeric definite integral, `NIntegrate` is usually the better tool.
- See also: `NIntegrate`, `D`, `Sum`, `Limit`, `Residue`, `DSolve`.
