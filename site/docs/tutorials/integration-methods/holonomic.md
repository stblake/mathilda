# Holonomic integration of Bessel, Airy and trigonometric products

`Method -> "Holonomic"` integrates products of the classical second-order
special functions: Bessel \(J, Y, I, K\), Airy \(\mathrm{Ai}, \mathrm{Bi}\)
and \(\sin, \cos\), all of linear argument, times powers of \(x\). The
antiderivative it returns is written in the same functions, never in a
hypergeometric series.

```mathematica
In[1]:= Integrate[x BesselJ[0, x]^2, x, Method -> "Holonomic"]
Out[1]= 1/2 x^2 BesselJ[0, x]^2 + 1/2 x^2 BesselJ[1, x]^2

In[2]:= Integrate[1/AiryAi[x]^2, x, Method -> "Holonomic"]
Out[2]= (Pi AiryBi[x])/AiryAi[x]
```

The first result is Lommel's integral. The second follows from the Airy
Wronskian. Classical integral tables list a few dozen formulas of this kind
(Watson's *Treatise*, Chapter 5; Gradshteyn–Ryzhik §5.5). Each formula is a
separate trick: a recurrence here, a Wronskian there. Every such function
satisfies a linear ODE with polynomial coefficients, which makes it
**holonomic** (D-finite). Because of that, all of these integrals are one
problem: find an antiderivative inside a finite-dimensional space that \(d/dx\)
maps into itself. That problem is one linear system. `"Holonomic"` sets up the
system and solves it. If the answer is not in the space, the system has no
solution and the stage declines.

!!! note "What the name does and does not mean"
    General holonomic integration works with an annihilating operator: compute
    an ODE for the integrand, then use closure and creative telescoping to get
    an ODE for the integral. Mathilda's stage does not do that. It handles the
    special case where the annihilators are known ahead of time. Each kernel
    family carries a fixed first-order system, so the module and its basis are
    explicit. No operator algebra is done at run time. The cost is coverage:
    only the eight kernel heads below are recognised. The gain is speed. A
    product of four Bessel functions closes in well under a second.

---

## 1. The mathematical idea

### D-finite functions and their modules

A function \(y\) is **D-finite** if it satisfies
\(a_r(x)y^{(r)}+\dots+a_0(x)y=0\) with polynomial \(a_i\). The span of
\(y, y', \dots, y^{(r-1)}\) over \(\mathbb{C}(x)\) is then closed under
\(d/dx\). Sums and products of D-finite functions are D-finite (Stanley).
For a product, the closed space is spanned by the products of the factors'
basis elements.

Every kernel the stage knows has order 2, so it comes with a basis \(\{p,q\}\)
and a first-order system with Laurent-polynomial coefficients. With
\(z = bx\):

| Family | \(p,\ q\) | \(p'\) | \(q'\) |
|---|---|---|---|
| \(J_\nu, Y_\nu\) | \(Z_\nu(z),\ Z_{\nu+1}(z)\) | \(\tfrac{\nu}{x}p - bq\) | \(bp - \tfrac{\nu+1}{x}q\) |
| \(I_\nu\) | \(I_\nu(z),\ I_{\nu+1}(z)\) | \(\tfrac{\nu}{x}p + bq\) | \(bp - \tfrac{\nu+1}{x}q\) |
| \(K_\nu\) | \(K_\nu(z),\ K_{\nu+1}(z)\) | \(\tfrac{\nu}{x}p - bq\) | \(-bp - \tfrac{\nu+1}{x}q\) |
| \(\sin, \cos\) | \(\sin z,\ \cos z\) | \(bq\) | \(-bp\) |
| \(\mathrm{Ai}\) (or \(\mathrm{Bi}\)) | \(\mathrm{Ai}(z),\ \mathrm{Ai}'(z)\) | \(bq\) | \(b^2 x\,p\) |

Take a product of families with multidegree \(\mathbf d\) (degree \(d_i\) in
the \(i\)-th family). It lives in the module \(\mathcal M_{\mathbf d}\)
spanned by the monomials \(M=\prod_i p_i^{a_i}q_i^{d_i-a_i}\). The module has
dimension \(\prod_i(d_i+1)\), and \(d/dx\) maps it to itself. So
\(J_1(x)^4\) lives in the 5-dimensional span of
\(J_1^aJ_2^{4-a}\), \(a = 0,\dots,4\).

### Integration in the module

Write the integrand as \(f = x^{\alpha}\sum_M f_M(x)\,M\) with \(f_M\) Laurent
polynomials. We want \(F = x^{\alpha}\sum_M c_M(x)\,M\) with \(F' = f\).
Let \(A\) be the matrix of \(d/dx\) on the monomial basis. Then \(F'=f\) is the
first-order linear system

\[
c' + \frac{\alpha}{x}\,c + A^{\mathsf T}c = f
\]

for the coefficient vector \(c\). This is the module version of the Risch
differential equation. A rational solution with poles only at \(0\) and
\(\infty\) is a Laurent polynomial. Its exponent range is bounded below by the
**indicial exponents at \(x = 0\)**. There \(A\) has a simple pole whose residue
is diagonal in the monomial basis. For \(M\) with exponent vector \(\mathbf e\),
the diagonal entry is \(e_M=\sum(\text{exponent})\cdot(\text{coefficient of }
1/x)\): \(\nu\) per \(p\) factor and \(-(\nu+1)\) per \(q\) factor of a
Bessel family, and \(0\) for trig and Airy. A homogeneous solution near \(0\)
then starts at \(x^{-\alpha-e_M}\). So the lowest exponent \(F\) can need is the
least of \(j_{\min}+1\) and the integer values of \(-\alpha-e_M\). This bound
is exact.

Infinity is an **irregular** singular point of every Bessel and Airy system.
A complete upper degree bound there needs a super-reduction of the system in
Barkatou's sense, and Mathilda does not implement one (§4).

### The Wronskian identity

Let \(y_1, y_2\) solve the same second-order equation, with Wronskian
\(W=y_1y_2'-y_1'y_2\). Then \(t=y_2/y_1\) satisfies \(t'=W/y_1^2\). For any
\(g\) homogeneous of degree \(-2\),

\[
\int W\,g(y_1,y_2)\,dx \;=\; \int g(1,t)\,dt, \qquad t = y_2/y_1 .
\]

The pairs used are \((\mathrm{Ai},\mathrm{Bi})\) with \(W=b/\pi\),
\((J_\nu,Y_\nu)\) with \(W=2/(\pi x)\), and \((I_\nu,K_\nu)\) with \(W=-1/x\).
This covers negative powers of the kernels, which no monomial module contains.

### References

1. R. P. Stanley, *Differentiably finite power series*, European J. Combin.
   **1** (1980), 175–188. Closure of D-finite functions.
2. D. Zeilberger, *A holonomic systems approach to special function
   identities*, J. Comput. Appl. Math. **32** (1990), 321–368.
3. F. Chyzak, *An extension of Zeilberger's fast algorithm to general holonomic
   functions*, Discrete Math. **217** (2000), 115–134. General
   holonomic integration, which this stage does not implement.
4. S. A. Abramov, M. van Hoeij, *Integration of solutions of linear functional
   equations*, Integral Transforms Spec. Funct. **8** (1999), 3–12. Integration
   inside the module spanned by a solution and its derivatives.
5. M. A. Barkatou, *On rational solutions of systems of linear differential
   equations*, J. Symbolic Comput. **28** (1999), 547–567. Degree bounds at
   irregular singularities.
6. G. N. Watson, *A Treatise on the Theory of Bessel Functions*, 2nd ed.,
   Cambridge, 1944. §5.11 (Lommel's integrals) and §3.63 (Wronskians).

---

## 2. Stage 0: the gate and the package

The C entry point is `try_holonomic` in `src/calculus/integrate.c`. It does
four things:

1. **Gate.** `hol_has_kernel` walks the integrand for a `BesselJ`, `BesselY`,
   `BesselI`, `BesselK`, `AiryAi`, `AiryBi`, `AiryAiPrime` or `AiryBiPrime`
   head. Without one the stage returns at once. A pure trigonometric integrand
   never reaches the package, even though the package has a trig family.
2. **Lazy load.** On first use it loads `src/internal/Holonomic.m` with
   messages suppressed. If the file is missing it reports
   `Integrate`Holonomic::nofile` and the stage stays off.
3. **Call.** It evaluates `Holonomic`Integrate[f, x]` inside a message
   suppression frame.
4. **Screen.** Any atom (the package's `$Failed`), a leftover `Integrate`, or
   a `Return`/`Throw` counts as a decline.

`Holonomic`Integrate` tries the module ansatz first (`Holonomic`Ansatz`).
If that fails it tries the Wronskian route (`Holonomic`Wronskian`).

---

## 3. Stage 1: kernels, families and the basis

`Holonomic`Kernels` collects every kernel whose argument passes `LinQ`, which
means a first-degree polynomial in \(x\) with no constant term: \(bx\), not
\(bx + c\). `Holonomic`Families` groups the kernels. Two kernels belong to the
same family when they have the same kind, the same head and the same scale
\(b\), and orders that differ by an integer. The family's base order
\(\nu_0\) is the least order present. `Holonomic`Shift` then uses the
three-term recurrence to rewrite every order \(\nu_0+k\) in the basis
\(\{Z_{\nu_0}, Z_{\nu_0+1}\}\). Because of this, \(J_\nu J_{\nu+1}\) is one
monomial of a single family, not two unrelated kernels.

The lowest order present sets the basis the linear system is solved in. The
answer is not left there: `Holonomic`MinimalOrder` then moves each family's
basis window one order at a time, down or up, by the same exact three-term
recurrence, for as long as the answer's `LeafCount` strictly falls, and keeps
the smallest form. Every step is an identity, so the answer stays exact:

```mathematica
In[3]:= Integrate[x^nu BesselJ[nu - 1, x], x, Method -> "Holonomic"]
Out[3]= x^nu BesselJ[nu, x]

In[4]:= Integrate[BesselJ[1, x], x, Method -> "Holonomic"]
Out[4]= -BesselJ[0, x]

In[5]:= Integrate[BesselJ[1, x], x]
Out[5]= -BesselJ[0, x]
```

In the integrand's basis \(\{J_1, J_2\}\) the system's solution is
\(J_2 - 2J_1/x\). One step down to \(\{J_0, J_1\}\) rewrites it as \(-J_0\),
an order lower than any in the integrand, so the pinned stage and the
automatic cascade (which answers this integral earlier, at the CRC table,
stage 14) give the same form.

---

## 4. Stage 2: the linear system

`Holonomic`Ansatz` replaces each kernel with its family symbols
\(p_i, q_i\) (`Holonomic`Rules`). It then checks that all of the integrand's
dependence on \(x\) is now through those symbols and powers of \(x\).
`CoefficientRules` splits the result into monomials. Any negative exponent
sends the integrand to the Wronskian route. Terms are grouped by multidegree,
and within a multidegree by **exponent class**: powers of \(x\) whose
exponents differ by integers go together. For each class,
`Holonomic`Solve1`:

- builds the monomials of the multidegree (`Holonomic`Monomials`);
- takes `lo` from the indicial exponents of §1 (`Holonomic`Residue0`). This
  bound is exact;
- sets `hi` to \(j_{\max}+1\) plus the module dimension. For an integer
  \(\alpha\) it raises the base to \(\max(j_{\max}+1,\ D-\alpha)\), where \(D\)
  is the total kernel degree. Combinations such as \(J_\nu^2+J_{\nu+1}^2\sim
  2/(\pi x)\) decay faster than the individual monomials, so their coefficients
  can grow faster than the integrand's. **This bound is a heuristic**, not the
  Barkatou bound;
- equates coefficients of \(x^jM\) in \(F'-f\) and calls `Solve` on the
  resulting linear system in the unknowns \(c_{M,k}\). Unknowns that the
  system leaves free are set to \(0\);
- re-checks the answer exactly with
  `Simplify[Together[Expand[(α F + x F')/x - rhs]]] === 0`, and throws
  `$Failed` if the check fails.

The derivation rules are identities, so any solution of the system is an exact
antiderivative. The window limits which answers can be found, never whether a
found answer is correct.

One family of degree 1 gives the classical reduction formulas:

```mathematica
In[6]:= Integrate[x^3 BesselJ[0, x], x, Method -> "Holonomic"]
Out[6]= x^3 BesselJ[1, x] - 2 x^2 BesselJ[2, x]

In[7]:= Integrate[x^3 BesselI[0, 2 x], x, Method -> "Holonomic"]
Out[7]= 1/2 x^3 BesselI[1, 2 x] - 1/2 x^2 BesselI[2, 2 x]
```

Degree 2 in the Airy family is a 3-dimensional module,
\(\{\mathrm{Ai}^2, \mathrm{Ai}\,\mathrm{Ai}', \mathrm{Ai}'^2\}\):

```mathematica
In[8]:= Integrate[AiryAi[x]^2, x, Method -> "Holonomic"]
Out[8]= x AiryAi[x]^2 - AiryAiPrime[x]^2

In[9]:= Integrate[x AiryAi[x]^2, x, Method -> "Holonomic"]
Out[9]= 1/3 x^2 AiryAi[x]^2 + 1/3 AiryAi[x] AiryAiPrime[x] - 1/3 x AiryAiPrime[x]^2
```

\(\mathrm{Ai}\) and \(\mathrm{Bi}\) are separate families, because the rules
map `AiryBi` to its own pair. Two Bessel families with different scales give
a 4-dimensional module of mixed products. So does a Bessel family times a trig
family:

```mathematica
In[10]:= Integrate[AiryAi[x] AiryBi[x], x, Method -> "Holonomic"]
Out[10]= x AiryAi[x] AiryBi[x] - AiryAiPrime[x] AiryBiPrime[x]

In[11]:= Integrate[x BesselJ[0, x] BesselJ[0, 2 x], x, Method -> "Holonomic"]
Out[11]= -1/3 x BesselJ[0, 2 x] BesselJ[1, x] + 2/3 x BesselJ[0, x] BesselJ[1, 2 x]

In[12]:= Integrate[x BesselJ[0, x] Cos[x], x, Method -> "Holonomic"]
Out[12]= -1/3 x^2 BesselJ[2, x] Cos[x] + BesselJ[1, x] (x Cos[x] + 1/3 x^2 Sin[x])
```

`In[11]` is Lommel's \(\int xJ_0(ax)J_0(bx)\,dx\) at \(a=1\), \(b=2\).

---

## 5. Stage 3: the Wronskian route

`Holonomic`WPairs` looks for exactly one Wronskian pair in the integrand.
Then `Holonomic`Wronskian`:

1. divides by \(W\) and replaces the pair with symbols \(y_1, y_2\). The
   quotient must be free of \(x\);
2. tests homogeneity of degree \(-2\) by substituting \(y_2 = y_1 t\),
   multiplying by \(y_1^2\), and requiring that the result \(g(1,t)\) be free
   of \(y_1\). `PowerExpand` is applied first, which is valid here because the
   identity is formal in the exponents;
3. computes \(\int g(1,t)\,dt\) with a nested `Integrate`, which must close;
4. maps \(t^e \mapsto y_2^e y_1^{-e}\) instead of \((y_2/y_1)^e\). The
   monomial form differentiates back to the integrand on every interval, even
   for non-integer \(e\).

Examples are in §6.3.

---

## 6. Worked examples, graded

### 6.1 One family, symbolic order

```mathematica
In[13]:= F1 = Integrate[BesselJ[nu, x]^2/x^2, x, Method -> "Holonomic"]
Out[13]= ((1 + 2 nu + 2 x^2) BesselJ[nu, x]^2)/(-x + 4 nu^2 x) - (2 BesselJ[nu, x] BesselJ[1 + nu, x])/(-1 + 2 nu) + (2 x BesselJ[1 + nu, x]^2)/(-1 + 4 nu^2)

In[14]:= Simplify[D[F1, x] - BesselJ[nu, x]^2/x^2]
Out[14]= 0
```

The coefficients are rational in \(\nu\). The denominators \(4\nu^2-1\) show
that the generic solution of the linear system is singular at
\(\nu=\pm\tfrac12\). At those orders \(J_\nu\) is elementary, so the
evaluator rewrites the integrand before this stage sees it.

### 6.2 Higher degree

The module for \(J_{1/3}^3\) is 4-dimensional, and the one for \(J_1^4\) is
5-dimensional:

```mathematica
In[15]:= F2 = Integrate[x^2 BesselJ[1/3, x]^3, x, Method -> "Holonomic"]
Out[15]= -2/3 x^2 BesselJ[-2/3, x]^3 - x^2 BesselJ[-2/3, x] BesselJ[1/3, x]^2 + 2/9 x BesselJ[1/3, x]^3

In[16]:= PossibleZeroQ[D[F2, x] - x^2 BesselJ[1/3, x]^3]
Out[16]= True

In[17]:= F3 = Integrate[BesselJ[1, x]^4/x, x, Method -> "Holonomic"]
Out[17]= 1/4 x^2 BesselJ[0, x]^4 - 1/2 x BesselJ[0, x]^3 BesselJ[1, x] + 1/2 x^2 BesselJ[0, x]^2 BesselJ[1, x]^2 - 1/2 x BesselJ[0, x] BesselJ[1, x]^3 + 1/4 (-1 + x^2) BesselJ[1, x]^4

In[18]:= Simplify[D[F3, x] - BesselJ[1, x]^4/x]
Out[18]= 0
```

Neither antiderivative appears in the standard tables. Both come from the
same linear algebra as Lommel's integral.

### 6.3 Mixed families and a non-integer power class

```mathematica
In[19]:= Integrate[x^(1 + mu + nu) BesselJ[mu, x] BesselY[nu, x], x, Method -> "Holonomic"]
Out[19]= (x^(2 + mu + nu) BesselJ[mu, x] BesselY[nu, x])/(2 + 2 mu + 2 nu) + (x^(2 + mu + nu) BesselJ[1 + mu, x] BesselY[1 + nu, x])/(2 + 2 mu + 2 nu)

In[20]:= Integrate[BesselJ[nu, x] Sin[x]/x^(3/2), x, Method -> "Holonomic"]
Out[20]= (-4 x BesselJ[nu, x] Cos[x] + 4 x BesselJ[-1 + nu, x] Sin[x] + 2 BesselJ[nu, x] Sin[x] - 4 nu BesselJ[nu, x] Sin[x])/(-Sqrt[x] + 4 nu^2 Sqrt[x])
```

In `In[19]`, \(\alpha = 1+\mu+\nu\) is a symbolic exponent. The window is then
\([j_{\min}+1,\ j_{\max}+1+\dim]\), since no indicial exponent is an integer.

### 6.4 The Wronskian route

```mathematica
In[21]:= Integrate[1/(x BesselJ[nu, x]^2), x, Method -> "Holonomic"]
Out[21]= (Pi BesselY[nu, x])/(2 BesselJ[nu, x])

In[22]:= Integrate[1/(AiryAi[x] AiryBi[x]), x, Method -> "Holonomic"]
Out[22]= Pi Log[AiryBi[x]/AiryAi[x]]

In[23]:= Integrate[1/(x BesselI[0, x] BesselK[0, x]), x, Method -> "Holonomic"]
Out[23]= -Log[BesselK[0, x]/BesselI[0, x]]

In[24]:= Integrate[BesselY[0, x]/(x BesselJ[0, x]^3), x, Method -> "Holonomic"]
Out[24]= (Pi BesselY[0, x]^2)/(4 BesselJ[0, x]^2)

In[25]:= Integrate[AiryAi[x]^(-2 - n) AiryBi[x]^n, x, Method -> "Holonomic"]
Out[25]= (Pi AiryAi[x]^(-1 - n) AiryBi[x]^(1 + n))/(1 + n)
```

In each case \(g(1,t)\) is elementary: \(1/t\), \(t\), or \(t^n\), with
\(t = \mathrm{Bi}/\mathrm{Ai}\), \(Y/J\) or \(K/I\). `In[25]` carries a
symbolic exponent through the \(t^e\) mapping of §5.

### 6.5 Declines, and why there is no certificate

```mathematica
In[26]:= Integrate[x BesselJ[1, x], x, Method -> "Holonomic"]
Out[26]= Integrate[x BesselJ[1, x], x, Method -> "Holonomic"]

In[27]:= Integrate[BesselJ[0, x]^2, x, Method -> "Holonomic"]
Out[27]= Integrate[BesselJ[0, x]^2, x, Method -> "Holonomic"]

In[28]:= Integrate[AiryAi[x]^3, x, Method -> "Holonomic"]
Out[28]= Integrate[AiryAi[x]^3, x, Method -> "Holonomic"]

In[29]:= Integrate[BesselJ[0, x]/(1 + x^2), x, Method -> "Holonomic"]
Out[29]= Integrate[BesselJ[0, x]/(1 + x^2), x, Method -> "Holonomic"]

In[30]:= Integrate[x Sin[x], x, Method -> "Holonomic"]
Out[30]= Integrate[x Sin[x], x, Method -> "Holonomic"]
```

These declines have different causes:

- \(\int xJ_1\,dx\) involves the Struve function \(\mathbf H_0\), and
  \(\int J_0^2\,dx\) is a \({}_2F_3\). Neither antiderivative lies in the
  Bessel module, so the linear system has no solution.
- \(1/(1+x^2)\) has poles away from \(0\). The ansatz allows only Laurent
  coefficients, so the integrand is rejected at `PowerTerms`.
- \(x\sin x\) has no Bessel or Airy head, so the C gate turns it away.

!!! note "A decline is not a proof of non-existence"
    This stage never sets `Integrate::nonelem`, and its declines prove nothing.
    Even within the module the decline is not conclusive, because `hi` is
    heuristic (§4): a solution with coefficients of higher degree than the
    window would be missed. A complete version would need Barkatou's
    super-reduction at \(\infty\). The non-elementarity certificates in the
    cascade come from the Risch, Trager and Bronstein stages. They cover
    elementary towers and do not include Bessel kernels at all.

---

## 7. Interaction with neighbouring methods

The automatic indefinite cascade passes a Bessel or Airy integrand through
these stages in order:

- **Linearity (stage 09)** splits a sum first, so `Holonomic` usually sees one
  product at a time.
- **CRC table (14)** answers the textbook single-kernel cases first, which is
  how `In[5]` returns \(-J_0\) and not the \(\{J_1,J_2\}\) form.
- **PolyLogLadder (14b)** runs immediately before this stage. Its gate
  matches \(R(x)\log(ax+b)^k\) and polynomial-times-trigonometric rationals,
  not Bessel or Airy products.
- **Holonomic (14c)** is the first stage that can return a product of Bessel
  functions.
- **BesselHypergeometric (14d)** runs next. When the antiderivative is not in
  the module, it writes it as a \({}_pF_q\) or Meijer \(G\). Because of this
  order, an antiderivative that can be written in Bessel functions is always
  written that way:

```mathematica
In[31]:= Integrate[x BesselJ[1, x], x]
Out[31]= 1/6 x^3 HypergeometricPFQ[{3/2}, {2, 5/2}, -1/4 x^2]

In[32]:= Integrate[BesselJ[0, x]^2, x]
Out[32]= x HypergeometricPFQ[{1/2, 1/2}, {1, 1, 3/2}, -x^2]
```

The page on [BesselHypergeometric](bessel-hypergeometric.md) covers these
answers. **Definite integrals** reach this stage through Newton–Leibniz, which
calls the indefinite cascade and takes the limits at the endpoints:

```mathematica
In[33]:= Integrate[x BesselJ[0, x]^2, {x, 0, 1}]
Out[33]= 1/2 (BesselJ[0, 1]^2 + BesselJ[1, 1]^2)
```

---

## 8. Scope and how it fits the cascade

- **Pinning.** `Integrate[f, x, Method -> "Holonomic"]` runs only this stage,
  without the cascade before or after it. The name has no synonyms, and the
  stage is indefinite-only. Its stage label is **14c Holonomic**. It sits
  among the special-function stages, after the transcendental Risch stage
  (13), the CRC table (14) and the polylogarithm ladder (14b), and well before
  the 08b/08c/16/17/17b/18 algebraic and tower tail.
- **Budget.** The stage has no budget of its own and no resumption. The
  indefinite `TimeConstraint` (default 3 s) limits only the
  DerivativeDivides kernel search. A typical call takes a few milliseconds.
  The Wronskian route takes about a second, almost all of it in the nested
  `Integrate` and `Simplify` calls.
- **Gate.** At least one Bessel or Airy head must appear. The package checks
  again: `Ansatz` requires a `"bessel"` or `"airy"` kernel, and both routes
  need linear arguments \(bx\).
- **Correctness.** Every answer is exact by construction and re-checked by
  `Simplify`. The answers use only the integrand's own kernel families, at
  orders \(\nu_0\) and \(\nu_0+1\).
- **Declines.**
    - arguments that are not of the form \(bx\) (\(J_0(x^2)\), \(J_0(x+1)\));
    - coefficients with poles away from \(0\);
    - antiderivatives outside the module (Struve, hypergeometric);
    - more than one Wronskian pair;
    - a \(g(1,t)\) that is not elementary;
    - solutions beyond the heuristic `hi` window.
- **Known limits.** There is no general holonomic machinery: no annihilator
  computation, no creative telescoping, and no families beyond the eight
  heads. The degree bound at \(\infty\) is heuristic. The output basis is
  fixed by the lowest order present (`In[4]`).

The test suite is `tests/test_integrate_holonomic.c`. It differentiates every
answer numerically at a point with \(\nu = 7/4\) and \(\mu = 5/6\), and pins
the declines shown above.

---

Next: **[Bessel integrals in hypergeometric and Meijer-G form](bessel-hypergeometric.md)** · [All integration methods](index.md)
