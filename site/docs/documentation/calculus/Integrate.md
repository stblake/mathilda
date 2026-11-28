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

**`Integrate[f, x, Method -> "<name>"]`**

dispatches directly to a single

**`Integrate[f, x, TimeConstraint -> t]`**

gives the cascade a budget of t

<details>
<summary>Notes</summary>

fundamental theorem of calculus (Method -\> "NewtonLeibniz"). multiple integral (innermost/last spec integrated first; inner bounds may depend on outer variables).  See also Integrate\`SingularPoints. subroutine, bypassing the default cascade.  Accepted method names:

```text
"Automatic"          — the full dispatch cascade (default)
```

"BronsteinRational"  — Integrate\`BronsteinRational (polynomial / rational) "DerivativeDivides"  — Integrate\`DerivativeDivides (substitution u(x); direct + Eliminate/Solve)

```text
"LinearRadicals"     — Integrate`LinearRadicals (rationalise radicals of a x + b)
```

"QuadraticRadicals"  — Integrate\`QuadraticRadicals (Euler substitution for Sqrt\[a x^2 + b x + c\]) "LinearRatioRadicals" — Integrate\`LinearRatioRadicals (rationalise radicals of (a x + b)/(c x + d)) "ChebychevAlgebraic" — Integrate\`ChebychevAlgebraic (binomial x^p (a x^r + b)^q via Chebychev's theorem) "GeneralisedGoursat" — Integrate\`GeneralisedGoursat (pseudo-elliptic F/R^p, p in {1/2,1/3,2/3,1/4,3/4}: the root-free generalisation of Goursat's reduction, with an honest verdict; src/internal/goursat)

```text
"Weierstrass"        — Integrate`Weierstrass (continuous tan(x/2) / tanh(x/2) substitution)
"RischTranscendental"       — Integrate`RischTranscendental (recursive transcendental Risch; correct by construction)
"CRCTable"           — Integrate`CRCTable (lazy-loaded CRC integral table)
"GRTable"            — the Gradshteyn & Ryzhik table (lazy-loaded; also on definite integrals)
```

"ParallelMixedTower" — Integrate\`ParallelMixedTower (parallel Risch-Norman over a simple radical in a mixed transcendental tower; Blake II) "ParallelMixedSpecial" — Integrate\`ParallelMixedSpecial (the same over a mixed tower with special-function kernels: Ei, li, erf, incomplete Gamma, Si, Ci, elliptic F/E/Pi)

```text
"Trager"             — Integrate`Trager (Trager 1984: complete algorithm for one radical r(x)^(1/n) over Q;
                      decides elementarity, torsion by reduction mod p; also an Automatic cascade stage)
"TragerKauers"       — Integrate`TragerKauers (the same with Kauers' 2008 Groebner heuristic for the log part)
"Bronstein"          — Integrate`Bronstein (Bronstein 1990: one radical over a Log/Exp tower; decides elementarity)
"Undefined"          — Integrate`Undefined (unknown functions u[x], u'[x]; Roach §1.7)
"NewtonLeibniz"       — real definite integrals via F(b)-F(a) (implicit for the {x,a,b} form)
"LineIntegral"        — complex contour integrals (implicit for the {x,z0,...,zn} form)
"Residue"             — improper/periodic real definite integrals by the residue theorem
                      (rational/Fourier on (-Inf,Inf), rational-in-Sin/Cos over a period,
                      principal values, even half-lines); tried before NewtonLeibniz under Automatic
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

Method -\> {"DerivativeDivides", "Substitution" -\> u} pins the kernel u(x), trialing only that substitution. Named methods are strict: failure returns unevaluated, with no fallback. seconds of CPU time (default 3; Infinity for no budget) -- CPU, not elapsed, time, so the answer does not depend on machine load.  It is checked BETWEEN stages, at every recursion depth, and inside the substitution stage's kernel and branch loops and its Eliminate/Solve calls -- so it stops the cascade progressing once spent, but it is not yet a hard bound: a single long-running evaluation inside one stage can overrun it.  It matters only for integrands Integrate cannot close; measured from inside the cascade (MATHILDA\_INTEGRATE\_PROFILE=1), two stages account for 90.8% of that cost -- the linearity split (43.5%) and the substitution search (47.3%) -- while the eight cheap exact stages ahead of them are together under 0.1%.  An explicit Method -\> name is a deliberate request for the full search and carries no budget unless you pass TimeConstraint yourself. The CRCTable rules are loaded from disk on first use only. An applied 1-D InterpolatingFunction integrates to its antiderivative InterpolatingFunction (mirroring D).

</details>

## Examples (86)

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

### Scope (41)

```mathematica
In[8]:= Integrate[x^2, {x, 0, 1}]
Out[8]= 1/3

In[9]:= Integrate[1/(1 + x^2), {x, 0, Infinity}]
Out[9]= 1/2 Pi
```

Improper, convergent

```mathematica
In[10]:= Integrate[1/Sqrt[x], {x, 0, 1}]
Out[10]= 2
```

Continuous branch form

```mathematica
In[11]:= Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]
Out[11]= (2 Pi)/Sqrt[3]
```

Iterated

```mathematica
In[12]:= Integrate[x y, {x, 0, 1}, {y, 0, 1}]
Out[12]= 1/4
```

```mathematica
In[13]:= Integrate`SingularPoints[1/((x - 1)(x - 2)), {x, 0, 3}]
Out[13]= {1, 2}

In[14]:= Integrate[1/x, {x, 1 - I, 2 + 3 I}]
Out[14]= -Log[1 - I] + Log[2 + 3*I]

In[15]:= Integrate[z^2, {z, 0, 1 + I}]
Out[15]= -2/3 + 2/3*I
```

Branch-point endpoint

```mathematica
In[16]:= Integrate[1/Sqrt[z], {z, 0, 1 + I}]
Out[16]= 2 Sqrt[1 + I]
```

```mathematica
In[17]:= Integrate`PathSingularPoints[1/z, {z, -1 - I, 1 + I}]
Out[17]= {0}
```

CCW loop about 0

```mathematica
In[18]:= Chop[N[Integrate[1/z, {z, 1, I, -1, -I, 1}]]]
Out[18]= 0.0 + 6.28319*I
```

```mathematica
In[19]:= Integrate[1/(1 + x^4), {x, -Infinity, Infinity}]
Out[19]= Pi/Sqrt[2]
```

Order-2 pole

```mathematica
In[20]:= Integrate[1/(1 + x^2)^2, {x, -Infinity, Infinity}]
Out[20]= 1/2 Pi
```

```mathematica
In[21]:= Integrate[Cos[x]/(1 + x^2), {x, -Infinity, Infinity}]
Out[21]= Pi/E

In[22]:= Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]
Out[22]= (2 Pi)/Sqrt[3]
```

Principal value

```mathematica
In[23]:= Integrate[Sin[x]/x, {x, -Infinity, Infinity}]
Out[23]= Pi
```

Even half-line

```mathematica
In[24]:= Integrate[1/(1 + x^4), {x, 0, Infinity}]
Out[24]= Pi/(2 Sqrt[2])
```

```mathematica
In[25]:= Integrate[x f'[x] + f[x], x]
Out[25]= x f[x]

In[26]:= Integrate[f'[x] g[x] + f[x] g'[x], x]
Out[26]= f[x] g[x]

In[27]:= Integrate[f'[x]/f[x], x]
Out[27]= Log[f[x]]

In[28]:= Integrate[(f'[x] g'[x] - f[x] g''[x])/(f[x]^2 + g'[x]^2), x]
Out[28]= -ArcTan[Derivative[1][g][x]/f[x]]
```

Composite argument

```mathematica
In[29]:= Integrate[2 x f'[x^2], x]
Out[29]= f[x^2]
```

```mathematica
In[30]:= Integrate[(f[x] - x f[x] + f[x] Log[x f[x]] + x f'[x])/f[x], x]
Out[30]= -1/2 x^2 + x Log[x f[x]]

In[31]:= Integrate[Log[f[x]] f'[x]/f[x], x]
Out[31]= 1/2 Log[f[x]]^2
```

Direct, correct branch

```mathematica
In[32]:= Integrate[Sin[x] Sqrt[1 - Cos[x]], x]
Out[32]= 2/3 (1 - Cos[x])^(3/2)
```

```mathematica
In[33]:= Integrate[1/(x Log[x]), x]
Out[33]= Log[Log[x]]

In[34]:= Integrate`DerivativeDivides[2 x Exp[x^2], x]
Out[34]= E^x^2

In[35]:= Integrate[Sqrt[Tan[x]], x]                  (* u = Sqrt[Tan[x]] *) - Log[1 + Tan[x] + Sqrt[2] Sqrt[Tan[x]]]/(2 Sqrt[2]) + Log[1 + Tan[x] - Sqrt[2] Sqrt[Tan[x]]]/(2 Sqrt[2])
Out[35]= ArcTan[-1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + ArcTan[1 + Sqrt[2] Sqrt[Tan[x]]]/Sqrt[2] + Log[1 - Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/Sqrt[2] - Log[1 + Sqrt[2] Sqrt[Tan[x]] + Tan[x]]/Sqrt[2]

In[36]:= Integrate[Sqrt[Cot[x]], x]                  (* u = Sqrt[Cot[x]] *) - Log[1 + Cot[x] - Sqrt[2] Sqrt[Cot[x]]]/(2 Sqrt[2]) + Log[1 + Cot[x] + Sqrt[2] Sqrt[Cot[x]]]/(2 Sqrt[2])
Out[36]= -ArcTan[-1 + Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2] - ArcTan[1 + Sqrt[2] Sqrt[Cot[x]]]/Sqrt[2] - Log[1 - Sqrt[2] Sqrt[Cot[x]] + Cot[x]]/Sqrt[2] + Log[1 + Sqrt[2] Sqrt[Cot[x]] + Cot[x]]/Sqrt[2]

In[37]:= Integrate[1/Sqrt[x + 1], x]
Out[37]= 2 Sqrt[1 + x]

In[38]:= Integrate[Sqrt[x]/(1 + Sqrt[x]), x]
Out[38]= -2 Sqrt[x] + x + 2 Log[1 + Sqrt[x]]

In[39]:= Integrate[1/Sqrt[x^2 + 1], x]
Out[39]= ArcSinh[x]

In[40]:= Integrate[1/Sqrt[1 - x^2], x]
Out[40]= ArcSin[x]
```

Symbolic leading coeff

```mathematica
In[41]:= Integrate[1/Sqrt[a x^2 + 1], x]
Out[41]= Log[2 a x + 2 Sqrt[a] Sqrt[1 + a x^2]]/Sqrt[a]
```

```mathematica
In[42]:= Integrate[1/Sqrt[(x + 1)/(x - 1)], x]
Out[42]= (2 Sqrt[(1 + x)/(-1 + x)])/(-1 + (1 + x)/(-1 + x)) - 2 ArcTanh[1/Sqrt[(1 + x)/(-1 + x)]]
```

Paper eq. (10)

```mathematica
In[43]:= Integrate[3/(5 - 4 Cos[x]), x]
Out[43]= 2 ArcTan[3 Tan[1/2 x]] + 2 Pi Floor[(-Pi + x)/(2 Pi)]
```

Continuous form

```mathematica
In[44]:= Integrate[1/(2 + Cos[x]), x]
Out[44]= (2 ArcTan[Tan[1/2 x]/Sqrt[3]])/Sqrt[3] + (2 Pi Floor[(-Pi + x)/(2 Pi)])/Sqrt[3]
```

Hyperbolic: no Floor

```mathematica
In[45]:= Integrate[1/(2 + Cosh[x]), x]
Out[45]= (2 ArcTanh[Tanh[1/2 x]/Sqrt[3]])/Sqrt[3]
```

```mathematica
In[46]:= Integrate`Elliptic[Sqrt[(z^2 - 1)/(9 - z^2)], {z, 1, 2}]
Out[46]= -1/2 Sqrt[15] + 3 EllipticE[ArcSin[3/4 Sqrt[3/2]], 8/9] - 1/3 EllipticF[ArcSin[3/4 Sqrt[3/2]], 8/9]

In[47]:= Integrate`Elliptic[1/((z - 5) Sqrt[(z^2 + 1) (z^2 - 4)]), {z, -Infinity, -3}] + 4 EllipticPi[21/125, Pi/4, 1/5]/(105 Sqrt[5]) + (Log[4/5] - Log[17 + Sqrt[273]] + Log[47 + 2 Sqrt[546]])/(2 Sqrt[546])
Out[47]= (4 EllipticPi[21/125, 1/4 Pi, 1/5])/(105 Sqrt[5]) + 1/210 (5 Sqrt[42/13] ArcTanh[25/(3 Sqrt[273])] - 10 Sqrt[5] EllipticF[1/4 Pi, 1/5] + (8 EllipticPi[21/125, 1/4 Pi, 1/5])/Sqrt[5] - 5 Sqrt[21/26] Log[225/16 (68/45 + 4/15 Sqrt[91/3])] + 5 Sqrt[21/26] Log[25 (47/25 + 2/25 Sqrt[546])]) + (Log[4/5] - Log[17 + Sqrt[273]] + Log[47 + 2 Sqrt[546]])/(2 Sqrt[546])

In[48]:= Integrate`Elliptic[x^2/Sqrt[(x + 1) (3 - x) (x^2 - 2 x + 2)], {x, -1, 3}]
Out[48]= 2 Sqrt[5] EllipticE[4/5]
```

### Options (7)

Strict, no fallback

```mathematica
In[49]:= Integrate[Sin[x], x, Method -> "RischTranscendental"]
Out[49]= -Cos[x]
```

```mathematica
In[50]:= Integrate[x^3, x, Method -> "BronsteinRational"]
Out[50]= 1/4 x^4

In[51]:= Integrate[Sin[x]/Cos[x]^2, x, Method -> "DerivativeDivides"]
Out[51]= Sec[x]

In[52]:= Integrate[1/(1 + x^(1/3)), x, Method -> "LinearRadicals"]
Out[52]= -3 x^(1/3) + 3/2 x^(2/3) + 3 Log[1 + x^(1/3)]

In[53]:= Integrate[Sqrt[2 x + 3]/x, x, Method -> "LinearRadicals"]
Out[53]= 2 Sqrt[3 + 2 x] - 2 Sqrt[3] ArcTanh[Sqrt[3]/Sqrt[3 + 2 x]]

In[54]:= Integrate[1/Sqrt[x^2 - 1], x, Method -> "QuadraticRadicals"]
Out[54]= Log[2 x + 2 Sqrt[-1 + x^2]]

In[55]:= Integrate[1/Sqrt[(2 x + 1)/(x + 3)], x, Method -> "LinearRatioRadicals"]
Out[55]= -(5 Sqrt[(1 + 2 x)/(3 + x)])/(2 (-2 + (1 + 2 x)/(3 + x))) + (5 ArcTanh[Sqrt[(1 + 2 x)/(3 + x)]/Sqrt[2]])/(2 Sqrt[2])
```

### Worked examples (10)

```mathematica
In[56]:= Log[1 + I]
Out[56]= Log[1 + I]

In[57]:= Exp[-x^2]
Out[57]= E^(-x^2)

In[58]:= Exp[-x^3]
Out[58]= E^(-x^3)

In[59]:= Integrate[x f'[x], x]
Out[59]= x f[x] - Integrate[f[x], x]

In[60]:= Integrate[Log[x] Log[1-x]/x, {x,0,1}]
Out[60]= Zeta[3]

In[61]:= Integrate[Log[1-x]/x, {x,0,1}]
Out[61]= -1/6 Pi^2

In[62]:= Integrate[Cos[x]^(-2a-2) Cos[2x]^a, {x, 0, Pi/4}, Assumptions -> a > 0]
Out[62]= (Sqrt[Pi] Gamma[1 + a])/(2 Gamma[3/2 + a])

In[63]:= Integrate[ArcSin[x] x^(2n-1), {x, 0, 1}, Assumptions -> n > 0]
Out[63]= (Pi - (Sqrt[Pi] Gamma[1/2 + n])/Gamma[1 + n])/(4 n)

In[64]:= Cos[p x^3 + q x]
Out[64]= Cos[q x + p x^3]

In[65]:= Integrate[(x^a-1)/Log[x], {x,0,1}]
Out[65]= ConditionalExpression[Log[1 + a], Re[a] > -1]
```

### Applications (21)

Rational: Hermite reduction + Lazard–Rioboo–Trager, real Log/ArcTan form

```mathematica
In[66]:= Integrate[1/(x^3 + 1), x]
Out[66]= ArcTan[(-1 + 2 x)/Sqrt[3]]/Sqrt[3] + 1/3 Log[1 + x] - 1/6 Log[1 - x + x^2]
```

The PolyLogLadder stage: R(x) Log[linear]^k to PolyLog of rising order

```mathematica
In[67]:= Integrate[Log[x]^2/(1 + x), x]
Out[67]= Log[x]^2 Log[1 + x] + 2 (Log[x] PolyLog[2, -x] - PolyLog[3, -x])
```

Polynomial times trig rational: TrigToExp, then the exponential-tower polylog ladder

```mathematica
In[68]:= Integrate[x/Sin[x], x]
Out[68]= I (I x Log[1 + E^(-I x)] - PolyLog[2, -E^(-I x)]) + I (-I x Log[1 - E^(-I x)] + PolyLog[2, E^(-I x)])
```

Symbolic exponent: the GammaPower recogniser gives the incomplete Gamma at once

```mathematica
In[69]:= Integrate[x^n Exp[-x], x]
Out[69]= -Gamma[1 + n, x]
```

One integration by parts closes to CosIntegral

```mathematica
In[70]:= Integrate[Log[x] Sin[x], x]
Out[70]= CosIntegral[x] - Cos[x] Log[x]
```

Non-elementary: the last stage, ParallelMixedSpecial, answers with an elliptic integral

```mathematica
In[71]:= Integrate[(1 + x^2)/Sqrt[1 - x^4], x]
Out[71]= EllipticE[ArcSin[x], -1]
```

Residue theorem, Fourier (Jordan) family: upper half-plane pole at I

```mathematica
In[72]:= Integrate[Cos[x]/(1 + x^2), {x, -Infinity, Infinity}]
Out[72]= Pi/E
```

Residue theorem on the unit circle for a periodic integrand

```mathematica
In[73]:= Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]
Out[73]= (2 Pi)/Sqrt[3]
```

Symbolic exponent: convergence for 0 < s < 1 is proved from the Assumptions

```mathematica
In[74]:= Integrate[x^(s - 1)/(1 + x), {x, 0, Infinity}, Assumptions -> 0 < s < 1]
Out[74]= Pi Csc[Pi s]
```

The Mellin table gives the same value as Beta[s, 1 - s] = Pi Csc[Pi s]

```mathematica
In[75]:= Integrate[x^(s - 1)/(1 + x), {x, 0, Infinity}, Assumptions -> 0 < s < 1, Method -> "Mellin"]
Out[75]= Pi Csc[Pi s]
```

Laplace transform of a Bessel function

```mathematica
In[76]:= Integrate[Exp[-a x] BesselJ[0, b x], {x, 0, Infinity}, Assumptions -> a > 0 && b > 0]
Out[76]= 1/Sqrt[a^2 + b^2]
```

Recognised as the integral representation of BesselK

```mathematica
In[77]:= Integrate[Exp[-z Cosh[t]], {t, 0, Infinity}, Assumptions -> z > 0]
Out[77]= BesselK[0, z]
```

Expand the geometric series, integrate term by term, resum to Catalan's constant

```mathematica
In[78]:= Integrate[Log[x]/(1 + x^2), {x, 0, 1}, Method -> "SeriesExpansion"]
Out[78]= -Catalan
```

Frullani-type logarithm, by differentiating under the integral sign in the exponent

```mathematica
In[79]:= Integrate[(x^a - x^b)/Log[x], {x, 0, 1}, Assumptions -> a > 0 && b > 0]
Out[79]= Log[1 + a] - Log[1 + b]
```

King reflection: f(x) + f(Pi/2 - x) = 1, with no elementary antiderivative needed

```mathematica
In[80]:= Integrate[1/(1 + Tan[x]^Sqrt[2]), {x, 0, Pi/2}]
Out[80]= 1/4 Pi
```

Reflection x -> Pi - x removes the factor x

```mathematica
In[81]:= Integrate[x Sin[x]/(1 + Cos[x]^2), {x, 0, Pi}]
Out[81]= 1/4 Pi^2
```

Piecewise: split at the breakpoint x = 1 and integrate each branch

```mathematica
In[82]:= Integrate[Max[x, x^2], {x, 0, 2}]
Out[82]= 17/6
```

Cauchy principal value across the pole at x = 1

```mathematica
In[83]:= Integrate[1/(x^3 - 1), {x, 0, 2}, PrincipalValue -> True]
Out[83]= 1/18 (Sqrt[3] Pi - 6 Sqrt[3] ArcTan[5/Sqrt[3]] - 3 Log[7])
```

Differentiation under the integral sign in a, then integration back

```mathematica
In[84]:= Integrate[Log[1 + a^2 x^2]/(1 + x^2), {x, 0, Infinity}, Assumptions -> a > 0]
Out[84]= Pi Log[1 + a]
```

Two kernels, each a Meijer G of x^2, combined by the convolution theorem

```mathematica
In[85]:= Integrate[BesselJ[0, x] E^(-x^2), {x, 0, Infinity}, Method -> "MeijerConvolution"]
Out[85]= (Sqrt[Pi] BesselI[0, 1/8])/(2 E^(1/8))
```

A known gap: the value is Pi/4 but no stage closes it, so the integral is returned unevaluated

```mathematica
In[86]:= Integrate[Exp[-x] Sin[x]/x, {x, 0, Infinity}]
Out[86]= 1/4 Pi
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
`I'(p) = lambda(p) I(p) + M(p)` (Boulnois 2023). Verification is symbolic and
correct-by-construction (`Simplify[D[I,p] - (lambda I + M)] === 0` plus the exact
base) — there is **no** numeric crosscheck. Assumptions (`a > 0`, …) are honoured
and used to clean the closed forms.

**Base points and probes.** A base point `p₀ ∈ {0, 1, −1}` is tried only when it
lies in the closure of the parameter's assumed range: `I(p) = I(p₀) + ∫I'` holds
only on a segment where the integral converges, so a base outside the domain is
unsound as well as costly (under `x > 0`, `Exp[−x t]/t²` on `{1, ∞}` at
`x = −1` is exponentially divergent). The whole stage is an internal probe region:
the `Integrate::idiv` from a speculative inner integral is neither printed nor
seen by `Check[]`. Its re-entry depth is restored when a `TimeConstrained`
timeout unwinds out of it.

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
  `M = (-1)^n ∂ⁿ_w[λ^{-s} B(s, w-s)]|_{w=w₀}`, strip `-n<Re s<w₀`.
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

`Integrate[f, {x, a, b}, {y, c, d}, …]` gives the iterated multiple integral,
reduced innermost-first (the last spec is the inner integral), so an inner
bound may depend on an outer variable.  Indefinite and definite specs mix the
same way: `Integrate[x, x, y]` is `x^2 y/2` and `Integrate[x y, {x, 0, 1}, y]`
is `y^2/4`; if an inner integral does not close, the call stays unevaluated.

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
  pole**: value `= 2 π i · Σ Res` over the poles in the upper half-plane.
- **Fourier / Jordan on `(-∞, ∞)`** — `f = R(x) · K` with
  `K ∈ {Cos[a x], Sin[a x], Exp[I a x]}`, `R` rational with `deg`-drop `≥ 1`,
  `a` a nonzero real: with `J = 2 π i · Σ_UHP Res[R Exp[I a x]]` (for `a > 0`),
  `∫ R Cos = Re[J]` and `∫ R Sin = Im[J]`. The bare complex-exponential kernel is
  recognised in both spellings — `Exp[I a x]` and the evaluator-normalised
  `Power[E, I a x]` — and returns `J` directly (`∫ R Exp[I a x] = J`); for
  negative `a` the lower half-plane is closed. Real-exponent `Exp[a x]` is *not*
  a Fourier kernel (it routes to the rectangular family). `Cos`/`Sin` are closed
  via `Re`/`Im` of the single decaying exponential, not split into two.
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
integrates `f`, a rational function of `x` and powers of a single radical
`r(x)^(1/n)`, with `r` in Q(x) and rational coefficients. Several powers of one
radicand are merged: `Sqrt[x]` and `x^(1/3)` are powers of `x^(1/6)`. An
integrand with no radical (a rational function, over Q or over a number field
`Q(Sqrt[2], ...)`) is integrated as a rational function and verified (v0.6094)
it used to decline. When `f = x^(k-1) g(x^k)` syntactically (k = 2..6), `g` is
integrated in `u` and `G(x^k)/k` returned (v0.6095) -- an exact identity, valid for
all complex x, that lowers the radical's degree or merges what looked like several
radicals into one (ParallelMixedTower applies the same pre-pass). Every answer must satisfy
`PossibleZeroQ[D[F, x] - f, Assumptions -> Element[x, Complexes]]` (v0.6093).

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
`(x + a)/((x^2 - a) Sqrt[x^2 + a])` gives a RootSum over a quartic in Q(a), and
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

Not yet: parameters together with Q(i) or radical constants; a radical of a
parameter in the integrand.

Since v0.6587 the Automatic cascade passes parametric integrands to this method
by default (`Integrate\`$CascadeParameters = {"Trager"}`; see "Trager and Bronstein
in the Automatic cascade"), so `Integrate[1/Sqrt[x^3 + a], x]` certifies
`Integrate::nonelem` over Q(a). Inside the cascade, a log part over Q(a) that has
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

**Results.** An antiderivative is returned only after it has been verified. The
method symbol returns `{"not elementary", reason}` (also announced as
`Integrate::nonelem`, which `Quiet` silences and `Check` catches) or
`{"failed", reason}`. `Integrate` leaves both unevaluated.

**No search is capped.** Shift points, good primes, torsion orders and residue
fields are searched or built for as long as the problem needs. Every such loop
provably ends: finitely many bad points, a positive density of good primes, the
Weil bound, and a splitting field of finite degree. Large splitting fields that
`ToNumberField` cannot build come from an algebraic tower (`residueFieldTower`).
The tower adjoins one root of a nonlinear factor at a time, factors over the
current field by Trager's norm method, and takes the primitive element
`beta + c theta` of each new layer. A genuinely hard integral therefore takes
longer instead of declining; a time limit is the caller's (`TimeConstrained`).

**Declines (no verdict):**

- several radicands that `KummerSplit` cannot separate (e.g. radicals summed in a
  denominator, `1/(Sqrt[x] + Sqrt[x + 1])`); a separable compositum is split and
  each piece integrated
- transcendental functions
- an internal invariant failure (a bug never becomes an answer or a false
  certificate).

Algebraic and complex constants are accepted: `Integrate[1/Sqrt[x^2 + Sqrt[2]], x,
Method -> "Trager"]` is `Log[x + Sqrt[Sqrt[2] + x^2]]`, and `1/Sqrt[x^3 + I]` is
certified non-elementary.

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
| Incomplete | outside one simple radical extension: nested radicals, several radicals whose Kummer group is not cyclic (`Sqrt[x] + Sqrt[x + 1]`), a general algebraic function (`Root`, `RootSum`) | `{"implementation incomplete", reason}` | `Integrate::incomplete` |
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

| Input | Result |
|---|---|
| `Integrate[Sqrt[Log[x] + Sqrt[Log[x]]], x]` | unevaluated, `Integrate::incomplete` (nested radicals) |
| `Integrate[Sqrt[x] + Sqrt[x + 1], x, Method -> "Bronstein"]` | `(2 x^(3/2) + 2 Sqrt[1 + x] + 2 x Sqrt[1 + x])/3` (Galois components, v0.6645) |
| `Integrate[E^Sqrt[1 + x^3] + Log[x + Sqrt[2 + x^2]]/x, x, Method -> "Bronstein"]` | unevaluated, `Integrate::incomplete` (several non-elementary support groups) |
| `Integrate[Sin[x] Sqrt[Log[x]], x, Method -> "Bronstein"]` | unevaluated, `Integrate::nonelem` (certified through the trigonometric front end) |
| `Integrate[Erf[x] Sqrt[Log[x]], x, Method -> "Bronstein"]` | unevaluated, no message |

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

**Declined (no verdict):**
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

### Trager and Bronstein in the Automatic cascade

Both decision procedures run in the Automatic cascade of `Integrate[f, x]`, as
profile stages "08b Trager" and "08c Bronstein" (since v0.6521). They come after
the cheap specialised stages (`BronsteinRational`, the linear, quadratic and
linear-ratio radical stages, `ChebychevAlgebraic`, Fresnel, GammaPower) and before
the general search stages (the early Risch probe, `Linearity`, `Weierstrass`,
`DerivativeDivides`, `RischTranscendental`), which on these shapes only grind.
(Profile stage "15b" is `SpecialByParts`, "15c" `ExpRewrite`.)

**Gates.** Each stage runs only when a cheap structural gate passes.
`Integrate\`CascadeGateQ["Trager" | "Bronstein", f, x]` exposes the gates:
- Trager: an x-dependent radical, and nothing but rational operations and rational
  powers, with no algebraic constant
- Bronstein: only rational operations, rational powers, `Log` and `Exp`, no
  algebraic constant. Then either a radical whose radicand contains a `Log`/`Exp`
  kernel of x (Shape A), or, since v0.6529, a radical of x together with any
  `Log`/`Exp` kernel of x, in either nesting (Shape B: `Log[x] Sqrt[1 + x^3]`,
  `E^(x Sqrt[x^3 + 1])/x`).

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
- `{"Trager"}` (the default): the Trager stage, and Trager on the one-radical
  (Kummer) pieces inside `ParallelMixedTower`
- `True`: both stages; `{"Bronstein"}`: the Bronstein stage only
- `False`: neither, the behaviour before v0.6587.

Answers and certificates are generic in the parameters. An antiderivative holds
for every value outside a proper Zariski-closed set (the zeros of the denominators
and leading coefficients met). `Integrate::nonelem` holds for every value outside
a countable set, which need not be Zariski-closed: an elliptic curve point of
infinite order over Q(a) can be torsion at infinitely many specialisations.

The default was set by benchmark 258 (`benchmarks/258-parametric-ab`), 1661
parametric cases with each arm run with the setting off and on. At the Trager
stage, 239 cases improve: 187 new `Integrate::nonelem` certificates, 28 new
antiderivatives, 2 wrong answers corrected, the rest smaller or faster. There
are no new wrong answers or false certificates. Three are worse, after a quiet
rerun of the flagged rows: two antiderivatives get larger
(`x/(Sqrt[1 + a + x^4] (1 + x^2 + x^4))`, 107 to 280 leaves, and
`E^x (E^x - 2)/(Sqrt[2 + a + E^x] (1 - E^x + 2 E^(2 x)))`, 78 to 179), and one
takes 10 s instead of 0.05 s. At the Bronstein stage, about 450 improve, but about 110 answers come
out 5 to 500 times larger than the ones later stages give, because the tower
presentation over Q(a) is much bigger. So Bronstein stays opt-in.
`ParallelMixedTower` offers a parametric Kummer piece to its own integrator for
3 seconds before Trager. Where that integrator answers quickly its answer is the
compact one, and where it does not, it usually hangs.

| Input | Output |
|---|---|
| `Integrate[1/(x Sqrt[1 - x^3]), x]` | Trager's `1/3 Log[(-2 + x^3 + 2 Sqrt[1 - x^3])/x^3]` |
| `Integrate[(x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), x]` | `-2/Sqrt[x + Log[x]]` |
| `Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x]` | unevaluated, `Integrate::nonelem` |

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
general algorithm.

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
- **Self-check**: a definite answer with no free symbols is compared with
  `NIntegrate` (3 s budget).  An antiderivative is differentiated and compared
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

## Performance

Against other systems, from the benchmark suite (same input, results cross-checked for agreement):

| case | Mathilda | Wolfram | Python |
|---|---:|---:|---:|
| NI 50-digit Gaussian | 6.87 s | 2.11 s | 1.1 s |
| integrate Sin[x] Exp[x] | 6.62 s | 0.726 s | 5.47 s |
| integrate Exp[x]/x (non-elementary) | 5.38 s | 0.318 s | 33.5 s |
| integrate Tan[x]^3 | 4.07 s | 0.196 s | 3.62 s |
| NI 2-D ridge | 2.54 s | 43.5 s | 0.685 s |
| Discriminant of deg 20 | 2.51 s | 0.068 s | 0.182 s |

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
  from an effective hang / 45 s to ~0.07 s).  Derivative-divides still runs its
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

      Integrate[x^p E^(a x^m), x]  ==  -(1/m) (-a)^(-s) Gamma[s, -a x^m],  s = (p+1)/m

  gated to a **symbolic** exponent `p` (`m` a positive integer, `a` free of `x`) and
  emitted only behind an exact differentiate-back certificate.  It exists because the
  general stages do not merely decline on this shape, they *search*:
  `Integrate[x^n E^(-x), x]` cost a measured 12.9 s to come back unevaluated, and
  `Integrate[x^n E^(-x^2), x]` 12.4 s; both are now ~0.03 s, and
  `DSolve[y'' - y == x^n, y, x]` — whose variation-of-parameters particular is exactly
  that pair of integrals — went from an 8 s abort to a closed form in 0.09 s.  A
  **numeric** exponent is deliberately left to the stages below, which give the
  elementary answer for a non-negative integer `p` and the cleaner `Erf` form
  otherwise.  The certificate is checked twice, since the closed form is stated in the
  principal-branch convention `(-a x^m)^k == (-a)^k x^(m k)`: an exact `Simplify` pass
  first, then one under `PowerExpand`, which quotients out that convention and nothing
  else.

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
     nested one by a companion-matrix trace) rather than collapsed. Returns:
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
     verify-or-decline gate — it is re-differentiated and checked against the
     integrand at real points of its domain, so a mis-realised result declines
     rather than escaping as a wrong answer.  As of v0.192 a nested radical whose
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
  dispatches strictly to a single subroutine, with no fallback:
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
      engine).  RothsteinTrager and Czichowski are native for rational
      coefficients and fall back to LazardRiobooTrager otherwise.
    - `"RealForm"`: `"Rioboo"` (the real form for quadratic residue factors and
      the sparse/biquadratic/palindromic shapes, else a RootSum), `"LogToReal"`
      (Bronstein's general LogToReal, §2.8: the exact roots of every residue
      factor (FLINT `qqbar`), `a Log[S(a, x)]` for a real root and
      `u Log[A^2 + B^2] + v LogToAtan(A, B)` for `u + I v`, by Rioboo's
      continuous LogToAtan; a coefficient past a quadratic surd is written as a
      `Root` object) or `None` (no real form: `Sum RootSum[Q_i, # Log[S_i] &]`,
      complex logarithms).  `Automatic` is `"Rioboo"`: on benchmark 266 the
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
    `-I/2 Log[2 I - 3 x - I x^2 + x^3] + I/2 Log[-2 I - 3 x + I x^2 + x^3]`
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
    `E^(Sqrt[2] u) + E^(2 u)/u` and `E^u u^Sqrt[2]/(1 + u)` are certified.  Cases:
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
      - `K E^(a x^2 + b x + c)` (`a != 0`) → `Erf`/`Erfi` (Gaussian fast-path);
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
  - `"MeijerConvolution"` (definite, (0, Infinity); v0.460): `C x^alpha K1(x) K2(x)` with two kernels from `BesselJ`, `BesselY`, `BesselK`, `E^(-p x)`, `E^(-p x^2)`, `Cos`, `Sin` and `(a^2 + x^2)^-r` at arbitrary scales (`src/internal/MeijerConvolution.m`).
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
  - `"Roach"` (definite, any real interval, v0.6206; indefinite, v0.6223): Kelly Roach's Meijer G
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
    - **Theorems.** One G uses its Mellin transform. Two G use the
      convolution `∫₀^∞ G1(σx) G2(ωx) dx = σ⁻¹ G(ω/σ)` (Luke 5.6.2), with the
      arguments' powers brought to a common one by the Gauss multiplication
      formula.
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
    - **Numeric check.** Every answer is checked at a FindInstance point of
      the assumptions. It passes if it agrees with either the default
      `NIntegrate` or a split-interval one, each capped at 5 s. If neither
      gives a number the check is inconclusive and does not reject.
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
  - `"PolyLogLadder"` — the polylogarithm-ladder stage (`src/internal/PolyLogLadder.m`, v0.458). It covers two classes, both exact constructions accepted only after a differentiation check:
    - `R(x) Log[a x + b]^k`, where R is rational with poles anywhere (algebraic or complex roots of any multiplicity, denominator factors of degree <= 4), k is any power, there is one linear log kernel per term, and parameters may be symbolic. The partial fractions are taken in the kernel variable W = a x + b, so there is no splitting of a logarithm and no branch bookkeeping. The ladder is `INT Log[W]^k/(W - c) = Log[W]^k Log[1 - W/c] + k Sum (-1)^t (k-1)!/(k-1-t)! Log[W]^(k-1-t) PolyLog[t+2, W/c]`.
    - Beyond linear kernels: (a) `Log[P]` for a real polynomial P without real roots is split over its conjugate roots, `Log[P(x)] = Log[P(p)] + Sum Log[(x - r)/(p - r)]` (exact for real x), with the point p taken per partial-fraction term of R (the term's rational pole, else 0) so every kernel is 1 at the pole and no divergent logs need to cancel at an endpoint; (b) a Moebius kernel `Log[(al x + be)/(ga x + de)]` is integrated in u = the Moebius, and a real kernel (linear or Moebius, real coefficients) in u or 1/u (with `-Log`), whichever has |u| <= 1 at x = 37/100, so the ladder's PolyLog stays off its cut on [0, 1] (`Integrate[Log[1 + x] Log[2 + x]/(1 + x), {x, 0, 1}]` comes out real, in `PolyLog[n, 1/3]` and `PolyLog[n, 2/3]`); (c) a product of two linear kernels is polarised, `L_i L_j = (L_i^2 + L_j^2 - (L_i - L_j)^2)/2`, the last square a Moebius kernel u = w_i/w_j with `Log[u]` replaced by `L_i - L_j` (exact: the ladder uses only d/du Log[u] = 1/u). Examples: `Integrate[Log[1 + x^2]/(1 + x^2), {x, 0, 1}]` = `Pi Log[2]/2 - Catalan`, `Integrate[Log[1 - x] Log[1 + x]/x, {x, 0, 1}]` = `-5 Zeta[3]/8`, `Integrate[Log[1 + x + x^2]/x, {x, 0, 1}]` = `Pi^2/9`, `Integrate[Log[1 + x^2]^2/x, {x, 0, 1}]` = `Zeta[3]/8`, `Integrate[Log[(1 + x)/(1 - x)]/x, {x, 0, 1}]` = `Pi^2/4`. The endpoint values close in the definite-integral final pass (FunctionExpand's anharmonic Li_2 rule, conjugate Li_3 pairs, `Log[1 + I]` -> `Log[2]/2 + I Pi/4`).
    - A polynomial in x times a rational function of trig/hyperbolic functions of linear arguments with one base frequency. TrigToExp writes it in the single kernel T = E^(base x), partial fractions are taken in T, and the exponential ladder `INT x^n/(T - rho) = Sum -(1/rho) n!/(n-k)!/base^(k+1) x^(n-k) PolyLog[k+1, rho/T]` applies; repeated roots use rho-derivatives of it. Since v0.6650 the kernels may also be exponentials (at the user's integrand only, not inside another stage's reduction) `E^(a x + b)` with no trig head (`x E^(2 x)/(1 + E^x)`), and the arguments may be affine: when every argument is a multiple of one `x + s` (`Tanh[1 + x]`), the integral is taken in `y = x + s`; otherwise a constant term becomes a factor `E^b` of a power of T.
    - `P(x) Log[G]`, where P is a polynomial and G a rational function of trig/hyperbolic functions of linear arguments (v0.459). With T = E^(base x) and G = K T^e Prod (T - rho)^m, Log[G] = D + e base x + Sum m Log[1 - T/rho]. Here D = Log[K Prod (-rho)^m] + 2 Pi I n is an exact piecewise constant whose integer n is read at a sample point. Each `x^n Log[1 - T/rho]` is the exponential ladder. Examples: `Integrate[Log[Sin[x]], x] = (Log[1/2] + I Pi/2) x - I x^2/2 + I PolyLog[2, E^(I x)] + I PolyLog[2, -E^(I x)]`, and `Integrate[x Log[Sin[x]], {x, 0, Pi}] = -Pi^2 Log[2]/2`. Newton-Leibniz always cross-checks continuity for an antiderivative with PolyLog/Log of an exponential, because a branch jump of D inside the interval is caught there.
    - `R0(x) + Sum R_i(x) PolyLog[n_i, a_i(x)]`, R rational, `n_i` an integer >= 2, each `a_i` either Moebius `(al x + be)/(ga x + de)` or a monomial `c x^k` (`|k| >= 2`). Integration by parts lowers the order one step at a time (d/dt Li_n(w) = Li_(n-1)(w) w'/w) down to `Li_1(w) = -Log[1 - w]`, which the log ladder above finishes. A Moebius argument is substituted first (u = a(x); x(u) is Moebius, so the integrand stays rational in u and w'/w = 1/u). With partial fractions `Q = r/t + s/(t - 1) + Q~` and `P = INT Q~`, `INT Q Li_n(w) = (r/k) Li_(n+1)(w) + P Li_n(w) - k INT (P/t) Li_(n-1)(w) + s U_n`, which needs every other pole of Q to have zero residue (always so for a polynomial R and a Moebius argument). The unit pole closes for n <= 3 (`U_3 = Log[1 - t] Li_3(t) + Li_2(t)^2/2`); `INT Li_n(t)/(t - c)` for other c is not a classical polylogarithm and declines. The antiderivative is written with Log rather than ArcTanh, its kernels collected with factored coefficients, so the singular pieces at an endpoint cancel term by term. Examples: `Integrate[x^2 PolyLog[3, 1/(x + 1)], {x, 0, 1}]` = `1/4 Zeta[3] - 1/18 Pi^2 Log[2] + 1/9 Log[2]^3 - 4/9 Log[2]^2 + 35/27 Log[2] - 1/36 Pi^2 - 17/108` (ISSAC '97 problem 8, 0.03-0.2 s, also in its two substituted forms), `Integrate[x PolyLog[3, x], {x, 0, 1}]` = `3/16 - Pi^2/24 + Zeta[3]/2`, `Integrate[x^3 PolyLog[3, -x^2], x]`.
    - Examples: `Integrate[Log[x]/(1 + x^2), x]` and `Integrate[x^2 Csc[x], x]` close. `Integrate[Log[x]/(1 + x^2), {x, 0, 1}]` is `-Catalan` and `Integrate[x Csc[x], {x, 0, Pi/2}]` is `2 Catalan`.
    - In the automatic cascade it runs after `CRCTable`, before `LogByParts`.
  - `"Holonomic"` (indefinite; v0.461): integrands built from Bessel `J`/`Y`/`I`/`K`, Airy and `Sin`/`Cos` kernels of linear argument (`src/internal/Holonomic.m`). There are two routes, both exact:
    - **Module ansatz.** Each kernel family spans a 2-dimensional space that d/dx maps into itself with Laurent-polynomial coefficients, using the basis {Z_nu, Z_(nu+1)}. Orders nu0 + k are rewritten by the three-term recurrence. So `x^alpha L(x)` times a monomial in the kernels lives in a finite-dimensional differential module. The stage seeks `F = x^alpha Sum c_(M,k) x^k M` and solves one linear system for the c's. The window at 0 comes from the exact indicial exponents; at Infinity it is a heuristic (deg f + 1, or D - alpha for an integer alpha, plus the module dimension): Infinity is an irregular singular point, where the indicial exponents bound each exponential sector but not how deeply a polynomial combination of kernel monomials can cancel, and that depth needs Barkatou's super-reduction, which is not implemented. The window limits what is found, never correctness: every answer is re-checked symbolically. The answer is then moved, one order at a time by the three-term recurrence, to the order window where it is smallest, so `Integrate[BesselJ[1, x], x]` is `-BesselJ[0, x]` (not `-(2 BesselJ[1, x])/x + BesselJ[2, x]` in the {J_1, J_2} basis of the integrand), `Integrate[BesselK[1, x], x]` is `-BesselK[0, x]` and `Integrate[x^2 BesselJ[1, x], x]` is `x^2 BesselJ[2, x]`. Examples: `Integrate[BesselJ[1, x]^4/x, x]` and `Integrate[x^2 BesselJ[1/3, x]^3, x]` close (Mathematica leaves both open), as do `Integrate[BesselJ[nu, x]^2/x^4, x]`, `Integrate[x^(1 + mu + nu) BesselJ[mu, x] BesselY[nu, x], x]`, `Integrate[BesselJ[nu, x] Sin[x]/x^(3/2), x]` and `Integrate[x AiryAi[x]^2, x]`.
    - **Wronskian route.** For two solutions y1, y2 with Wronskian W, `INT W g(y1, y2) dx = INT g(1, t) dt` with t = y2/y1, for any g homogeneous of degree -2. The pairs are AiryAi/AiryBi (W = b/Pi), BesselJ/BesselY (2/(Pi x)) and BesselI/BesselK (-1/x). Examples: `Integrate[1/AiryAi[x]^2, x] = Pi AiryBi[x]/AiryAi[x]`, `Integrate[1/(x BesselJ[nu, x]^2), x] = Pi BesselY[nu, x]/(2 BesselJ[nu, x])`, and `Integrate[AiryAi[x]^(-2 - n) AiryBi[x]^n, x]`.
    - Out of reach: `x BesselJ[1, x]`, which needs Struve H, and kernels with poles away from 0. Both decline.
    - In the automatic cascade it runs after `PolyLogLadder`, gated on a Bessel or Airy head.
  - `"BesselHypergeometric"` (indefinite; v0.544): `c x^m Z1(b x^p) [Z2(b x^p)]` with `Z` in `BesselJ`/`BesselY`/`BesselI`/`BesselK`, any orders (numeric or symbolic), `m`, `b`, `p` free of x (`src/internal/BesselHyper.m`). It covers the integrals with no antiderivative in Bessel functions, which `Holonomic` (run first) cannot close. Every identity is derived, not tabled, and was checked numerically before it was coded:
    - **Series route.** One factor is `(w/2)^nu/Gamma(nu+1) 0F1(; nu+1; -w^2/4)`. For two factors, the Cauchy product's inner sum is `(mu+nu+k+1)_k` by Chu-Vandermonde, so `J_mu J_nu = (w/2)^(mu+nu)/(Gamma(mu+1) Gamma(nu+1)) 2F3((mu+nu+1)/2, (mu+nu+2)/2; mu+1, nu+1, mu+nu+1; -w^2)`. `I` is the same with `+w^2`. Term-by-term integration adds the parameter pair `alpha; alpha+1` with `alpha = (m+1+p lam)/(2p)`. If `alpha` is a non-positive integer, the zero-exponent term becomes a `Log[x]` and the tail is re-indexed into a shifted pFq. `Y`/`K` of non-integer order go through `Y = (J Cos - J_-nu)/Sin` and `K = Pi (I_-nu - I_nu)/(2 Sin)`.
    - **MeijerG route.** Integer or symbolic orders of `Y`/`K`, where the series route divides by `Sin[nu Pi]`, use Mellin-Barnes forms: single `Y`/`K`; `K_mu K_nu`; `I_mu K_nu`; `J_nu Y_nu`; `J_mu Y_nu` (one G minus a `J_mu J_nu` term); and `J_nu^2 + Y_nu^2 = 2 Cos[nu Pi]/Pi^(5/2) G^{3,1}_{1,3}`. The Gamma factors are chosen so the residue sum reproduces the power series. These are integrated under the contour: `INT t^(beta-1) G dt = t^beta G^{m,n+1}_{p+1,q+1}(t | 1-beta, a; b, -beta)`. The answer's G is the four-argument `MeijerG[.., Sqrt[kap] w, 1/2]` (`t = kap w^2`, `kap` = 1/4 or 1): the same integral with `t^(-s)` read as `(Sqrt[kap] w)^(-2 s)`, so its residue series are powers of `w` and the antiderivative holds on the whole cut plane of the integrand. The three-argument `G(kap w^2)` used before is even in `w` and held only for `Re w > 0` (`D[G1, x] - BesselY[nu, x]^2` was `0.534 + 0.051 I` at `nu = 1/3`, `x = -2 + I/2`, and `BesselK[0, 2 x^2]`'s `G(x^4)` failed off the sectors `|arg x| < Pi/4`).
    - **Integer order differences.** Here the Mellin strip can be empty (`J_0 Y_1`, `I_0 K_1`). The recurrences and the Wronskian rewrite the product in the diagonal products `D_nu`, `D_(nu+1)` and `D_nu'`, and the derivative terms are integrated by parts. `INT D_n dx/x` (integer `n >= 1`) telescopes by `(D_nu + s D_(nu+1))' = 2 nu/w D_nu - 2 s (nu+1)/w D_(nu+1)`.
    - Examples: `Integrate[BesselJ[1/3, x]^2, x] = 3 x^(5/3) HypergeometricPFQ[{5/6, 5/6}, {4/3, 5/3, 11/6}, -x^2]/(5 2^(2/3) Gamma[4/3]^2)`, `Integrate[BesselJ[0, x]^2, x] = x HypergeometricPFQ[{1/2, 1/2}, {1, 1, 3/2}, -x^2]`, `Integrate[BesselK[0, x], x] = x/4 MeijerG[{{1/2}, {}}, {{0, 0}, {-1/2}}, x/2, 1/2]`, `Integrate[BesselJ[1, x] BesselY[2, x], x]` (closes in Bessel products and `Log[x]`).
    - Declines: three or more factors; different arguments `J(a x) J(b x)` (an Appell F4 double series); mixed ordinary/modified families (`J I`, `J K`); and log-degenerate Mellin-Barnes cases that have nothing to telescope (`K_0^2/x`, symbolic `J_n Y_(n+1)`). Struve/Lommel rewriting of the pFq output is not attempted (`x BesselJ[1, x]` gives a `1F2`).
    - In the automatic cascade it runs right after `Holonomic`, gated on a Bessel head.
  - `"ParallelMixedTower"` — `Integrate\`ParallelMixedTower[f, x]` (parallel
    Risch-Norman over a simple radical in a mixed transcendental tower).
  - `"Trager"` — `Integrate\`Trager[f, x]`: Trager's algorithm (1984) for a rational
    function of x and ONE radical `r(x)^(1/n)` with rational coefficients. It is a
    decision procedure: an elementary antiderivative is found if one exists, and
    otherwise `Integrate::nonelem` is issued with a proof. Written in Mathilda's own
    language (`src/internal/trager/`). Also a stage of the Automatic cascade (see
    "Trager and Bronstein in the Automatic cascade" below). See
    `### Integrate\`Trager` below.
  - `"TragerKauers"` — `Integrate\`TragerKauers[f, x]`: the same pipeline with the
    logarithmic part found by Kauers' Groebner-basis heuristic (2008). It is faster
    on many inputs but incomplete: it declines where the heuristic does not close.
  - `"Bronstein"` — `Integrate\`Bronstein[f, x]`: Bronstein's algorithm (1990) for
    mixed integrands with ONE radical on top of a Log/Exp tower. It is a decision
    procedure in its scope: an elementary antiderivative is found if one exists, and
    otherwise `Integrate::nonelem` is issued with a proof. Written in Mathilda's own
    language (`src/internal/bronstein/`). See `### Integrate\`Bronstein` below.
  - `"ParallelMixedSpecial"` — `Integrate\`ParallelMixedSpecial[f, x]` (the same
    over a mixed tower with **special-function kernels**, so the answer may carry
    `ExpIntegralEi`, `LogIntegral`, `Erf`/`Erfc`/`Erfi`, the incomplete
    `Gamma[s, z]`, `SinIntegral`/`CosIntegral`, or `EllipticF`/`EllipticE`/`EllipticPi`).  The worker answers with the pair
    `{answer, verified}`; a *verified* pair is unwrapped to the bare
    antiderivative and anything else is handed back as the package said it, so
    `Head[r] === List` remains the caller's test for "no answer".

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
    Under Automatic it runs after Piecewise and Residue and before
    Newton-Leibniz.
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
  `SeriesExpansion`, `King`, `FeynmanParameter`) on the indefinite
  `Integrate[f, x, …]` form is a no-op: it stays unevaluated, at once and with
  no message (a recognised method that does not apply declines silently).
  `Roach` is not definite-only: its indefinite form (Adamchik-Marichev eq. 26)
  answers.
  Unknown method names emit `Integrate::method` and bubble back.
- Universal correctness predicate: `Cancel[Together[D[Integrate[f,x],x] - f]] === 0`.

**Attributes:** `Protected`.

## References

**See also:** [ConditionalExpression](../../control-flow/ConditionalExpression/), [Simplify](../../simplification/Simplify/), [I](../../mathematical-constants/I/), [Reduce](../../solutions-of-equations/Reduce/), [DSolve](../../calculus/DSolve/), [PolynomialQuotientRemainder](../../calculus/PolynomialQuotientRemainder/), [Apart](../../algebra/Apart/), [Log](../../elementary-functions/Log/)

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
