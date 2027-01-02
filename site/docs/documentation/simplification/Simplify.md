# Simplify

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Simplify[expr]`**

performs a sequence of algebraic and other transformations on expr and returns the simplest form it finds.

**`Simplify[expr, assum]`**

does simplification using assumptions assum.

<details>
<summary>Notes</summary>

Options: Assumptions (default $Assumptions) -- facts assumed while simplifying. ComplexityFunction (default: leaf count plus integer-digit count, matching Mathematica) -- ranks candidate forms; the lowest-scoring form is returned. TransformationFunctions (default Automatic) -- the functions applied to try to transform parts of expr. Automatic uses the built-in collection; {f1, f2, ...} uses only the fi; {Automatic, f1, ...} uses the built-in functions together with the fi. TimeConstraint (default Infinity) -- a per-sub-expression wall-clock budget in seconds; when a sub-expression's search exceeds it, the best form found so far is returned instead of continuing. A list {tLoc, ...} uses tLoc as the per-sub-expression budget. The built-in collection tries Together, Cancel, Expand, Factor, FactorSquareFree, Apart, TrigExpand, TrigFactor, and a TrigToExp/ExpToTrig roundtrip, keeping the smallest result. Under positivity / reality assumptions Simplify also applies Log/Power identities -- Log\[a b\] -\> Log\[a\] + Log\[b\], (a b)^c -\> a^c b^c, (a^p)^q -\> a^(p q), Log\[a^p\] -\> p Log\[a\] and the like -- whenever the operand-domain conditions are provable from the assumption set. Assumptions can be equations, inequalities, domain specifications such as Element\[x, Integers\], or logical combinations of these. Lists of assumptions are converted to conjunctions. Simplify automatically threads over lists, equations, inequalities, and logic functions.

</details>

## Examples (46)

Every input below was run against the current Mathilda build and its output recorded.

### Scope (28)

```mathematica
In[1]:= Simplify[(x - 1)(x + 1)(x^2 + 1) + 1]
Out[1]= x^4

In[2]:= Simplify[3/(x + 3) + x/(x + 3)]
Out[2]= 1

In[3]:= Simplify[a x + b x + c]
Out[3]= c + (a + b) x

In[4]:= Simplify[Sin[x]^2 + Cos[x]^2]
Out[4]= 1

In[5]:= Simplify[2 Tan[x]/(1 + Tan[x]^2)]
Out[5]= Sin[2 x]

In[6]:= Simplify[(E^x - E^(-x))/Sinh[x]]
Out[6]= 2

In[7]:= Simplify[{Sin[x]^2 + Cos[x]^2, 3/(x + 3) + x/(x + 3)}]
Out[7]= {1, 1}

In[8]:= Simplify[Sqrt[2] Sqrt[3]]
Out[8]= Sqrt[6]

In[9]:= Simplify[Sqrt[6] - Sqrt[2] Sqrt[3]]
Out[9]= 0

In[10]:= Simplify[1 - (-1)^(1/3) + (-1)^(2/3)]
Out[10]= 0

In[11]:= Simplify[1 - (-1)^(1/5) + (-1)^(2/5) - (-1)^(3/5) + (-1)^(4/5)]
Out[11]= 0

In[12]:= Simplify[Sqrt[3 + 2 Sqrt[2]] - (1 + Sqrt[2])]
Out[12]= 0

In[13]:= Simplify[Sin[ArcCos[x]] - Sqrt[1 - x^2]]
Out[13]= 0

In[14]:= Simplify[ArcSin[x] + ArcCos[x] - Pi/2]
Out[14]= 0

In[15]:= Simplify[Log[72] - 3 Log[2] - 2 Log[3]]
Out[15]= 0

In[16]:= Simplify[4 Sin[x]^2 Cos[x]^2 + 4 Sin[x] Cos[x] + 1]
Out[16]= (Cos[x] + Sin[x])^4

In[17]:= Simplify[2 x - 4 y + 6 z - 10 == -8]
Out[17]= x + 3 z == 1 + 2 y

In[18]:= Simplify[-2 x < 4]
Out[18]= x > -2

In[19]:= Simplify[Abs[Sin[x]], 0 < x < Pi/2]
Out[19]= Sin[x]

In[20]:= Simplify[Abs[Tan[x]] + Tan[x], Pi/2 < x < Pi]
Out[20]= 0

In[21]:= Simplify[Sqrt[x^2], x > 0]
Out[21]= x

In[22]:= Simplify[Sqrt[x^2], Element[x, Reals]]
Out[22]= Abs[x]

In[23]:= Simplify[Log[a b], a > 0 && b > 0]
Out[23]= Log[a] + Log[b]

In[24]:= Simplify[(a^p)^q, a > 0 && Element[p, Reals]]
Out[24]= a^(p q)

In[25]:= Simplify[Sqrt[x^2 y^2], x > 0 && y < 0]
Out[25]= -x y

In[26]:= Simplify[Cos[k Pi], Element[k, Integers]]
Out[26]= (-1)^k

In[27]:= Simplify[Log[E^(x + y)], {Element[x, Reals], Element[y, Reals]}]
Out[27]= x + y

In[28]:= Simplify[x > 0, x > 0]
Out[28]= True
```

### Options (4)

```mathematica
In[29]:= Simplify[1/(x - 1) + 1/(1 - x), TransformationFunctions -> {Together}]
Out[29]= 0

In[30]:= Simplify[Sin[x]^2 + Cos[x]^2, TransformationFunctions -> {Together}]
Out[30]= Cos[x]^2 + Sin[x]^2

In[31]:= Simplify[Sin[x]^2 + Cos[x]^2, TransformationFunctions -> {Automatic, Together}]
Out[31]= 1

In[32]:= Simplify[a + b, TransformationFunctions -> {(# /. a -> 0 &)}]
Out[32]= b
```

### Worked examples (4)

```mathematica
In[33]:= Simplify[Root[1+#^4&,2]^3 + Root[1+#^4&,2]]
Out[33]= I Sqrt[2]

In[34]:= Simplify[D[Integrate[Sqrt[Tan[x]], x], x] - Sqrt[Tan[x]]]
Out[34]= 0

In[35]:= Simplify[Gamma[x+2]/Gamma[x]]
Out[35]= x (1 + x)

In[36]:= Simplify[Beta[a, 1 - a]]
Out[36]= Pi Csc[a Pi]
```

### Applications (10)

Rational cancellation through the SHAPE_RATIONAL fast path

```mathematica
In[37]:= Simplify[(x^2 - 1)/(x - 1)]
Out[37]= 1 + x
```

Constant-phase angle expansion proves the triple-tangent identity

```mathematica
In[38]:= Simplify[Tan[x] + Tan[x + Pi/3] + Tan[x + 2 Pi/3] - 3 Tan[3 x]]
Out[38]= 0
```

Trig at rational multiples of Pi is folded as an exact algebraic number

```mathematica
In[39]:= Simplify[Tan[Pi/7] Tan[2 Pi/7] Tan[3 Pi/7]]
Out[39]= Sqrt[7]
```

Machin's formula, certified by exp(i e) == 1 in qqbar

```mathematica
In[40]:= Simplify[4 ArcTan[1/5] - ArcTan[1/239] - Pi/4]
Out[40]= 0
```

Integer-assumption rules: parity, roots of unity, floor division, Gamma ratios, coprimality

```mathematica
In[41]:= Simplify[{(-1)^(n^2), I^(4 n + 2), Floor[n/2] + Ceiling[n/2], Gamma[n + 2]/Gamma[n], GCD[n, n + 1]}, Element[n, Integers]]
Out[41]= {(-1)^n, -1, n, n (1 + n), 1}
```

The Reduce-backed sign oracle resolves both absolute values

```mathematica
In[42]:= Simplify[Abs[x - 2] + Abs[x + 3], 0 < x < 1]
Out[42]= 5
```

Multiple-angle collapse, emitted only after Reduce proves it on the region

```mathematica
In[43]:= Simplify[ArcCos[1 - 2 x^2], 0 < x < 1]
Out[43]= 2 ArcSin[x]
```

Branch-gated power fold: Im of the exponent stays in the principal strip

```mathematica
In[44]:= Simplify[Sqrt[E^(2 I x)], -Pi/2 < x < Pi/2]
Out[44]= E^(I x)
```

Honest decline: Cos changes sign at Pi/2

```mathematica
In[45]:= Simplify[Abs[Cos[x]], 0 < x < Pi]
Out[45]= Abs[Cos[x]]
```

A scalar TimeConstraint bounds the whole call

```mathematica
In[46]:= Simplify[Expand[(x + y)^20]/(x + y)^18, TimeConstraint -> 5]
Out[46]= (x + y)^2
```

## Options & behaviour

### Specialised transformations

Beyond the generic algebraic transforms, `Simplify` reaches a number of
canonical forms that the generic pipeline alone does not:

- **Cross-base radical fusion** — distinct positive-integer radicals sharing an
  exponent are combined inside a `Times`.
- **Roots of unity** — `(-1)^(p/q)` and `E^(I p Pi/q)` atoms are reduced modulo
  the relevant cyclotomic polynomial.
- **Exact trig at rational multiples of Pi** — `Sin`/`Cos`/`Tan`/`Cot`/`Sec`/`Csc`
  of `r Pi` (`r` rational) is an algebraic number (built from the root of unity
  `exp(I pi r)`), extending exact closed forms past the small-denominator tables.
  A variable-free product or combination folds to its exact value:
  `Cos[Pi/7] Cos[2 Pi/7] Cos[3 Pi/7] -> 1/8`,
  `Tan[Pi/7] Tan[2 Pi/7] Tan[3 Pi/7] -> Sqrt[7]`, and `RootReduce[Sin[Pi/7]]`
  is an exact `Root[...]`.
- **Special functions** (`src/simp/simp_sf_engine.c`; derivations in
  [`docs/design/simp_special_functions.md`](https://github.com/stblake/mathilda/blob/main/docs/design/simp_special_functions.md)).
  Special functions whose shift arguments differ by integers form *families*
  tied by exact recurrences. Each family is rewritten onto one basis:
  `{C[m]}` for Gamma-type families, `{C[m], C[m+1]}` for three-term families.
  Canonical generators, reflections and Wronskian pairs are applied too. A
  rewrite is kept when it strictly lowers the complexity, or when it eliminates
  special-function kernels at a bounded score cost. Covered:
  - **Bessel J/Y/I/K** contiguous orders (DLMF 10.6.1, 10.29.1). For an order
    outside `1/2 + Z` this is a complete zero test. Also:
    - the Casoratians `J[m+1] Y[m] - J[m] Y[m+1] = 2/(Pi z)` and
      `I[m+1] K[m] + I[m] K[m+1] = 1/z`
    - `BesselK` evenness
    - integer-order reflection under `Element[n, Integers]`.
  - **Gamma** and the ratio heads **Pochhammer, Beta, Binomial, Factorial**
    (onto Gamma), incomplete **Gamma[a, z]**, **LogGamma** and **BarnesG**.
    Also Euler reflection and Gauss multiplication. , , and Pascal's rule
    closes. Factorial-only input is left to the FactorialRules pass.
  - **PolyGamma** (integer order), **HarmonicNumber**, **HurwitzZeta**,
    **Zeta[s, a]**, **LerchPhi**: shift recurrences, PolyGamma reflection and
    multiplication, and the Riemann functional equation.
  - **PolyLog**: reflection and duplication. Landen needs `u < 1` and inversion
    needs `u < 0` proved, because both fail on a real half-line.
  - **Erf/Erfc/Erfi**, Erf[z0, z1], **InverseErf/InverseErfc**,
    **ExpIntegralE** (order recurrence), **LogIntegral/ExpIntegralEi**,
    **Si/Ci/Shi/Chi** and **Fresnel S/C**. `CosIntegral[-x]` and
    `CoshIntegral[-x]` reflect under `x > 0`.

  - **Orthogonal polynomials**: three-term recurrences in the degree, valid at
    non-integer degree, for **LegendreP/Q** (and associated P), **ChebyshevT/U**,
    **HermiteH** and **LaguerreL**. Generalized LaguerreL uses a 2-D (n, a)
    lattice. Also:
    - the Legendre P/Q Casoratian `1/(n+1)`
    - `T = (U[n] - U[n-2])/2` and the Laguerre `a = 0` embedding (so the
      Chebyshev and Laguerre ODEs close)
    - class-preserving reflections, and integer parity under assumptions.
  - **Airy** Wronskian `Ai Bi' - Ai' Bi = 1/Pi`, the **StruveH** inhomogeneous
    recurrence and ODE, **WhittakerM/W** k-recurrences, and **Fibonacci/LucasL**
    (numbers and polynomials, every n) with `F[n+1] L[n] - F[n] L[n+1] = 2 Cos[Pi n]`.

  - **Hypergeometric** 2F1/1F1/0F1 (through `HypergeometricPFQ`) and
    **HypergeometricU**. Covered:
    - the parameter lists are canonically ordered
    - contiguous lattices: 2F1 in a, b and c, 1F1 in a and b, 0F1 in b, U in a.
      Their shift matrices are derived from the ODE and the raising operators in
      θ = z d/dz, so the hypergeometric ODEs and the Gauss relations close
    - Kummer for 1F1 and for U
    - Euler and Pfaff for 2F1, under `z < 1`.
  - **EllipticK/E**: Legendre's relation (`... = Pi/2`, at any m).
  - **ProductLog**: `W E^W = z`, `E^(k W) = (z/W)^k`, `Log[W] = Log[z] - W`, and
    `ProductLog[u E^u] = u` for u real, `u >= -1`.
  - **QPochhammer**: the n-shift `(a; q)_{n+1} = (a; q)_n (1 - a q^n)`.

  Every identity is checked numerically at real and complex points by the
  `tests/test_simp_sf_*.c` suites, with at least 50 cases per family.
  `MATHILDA_NO_SF_ENGINE=1` disables the pass for A/B comparison.
- **Radical denesting** — `Sqrt[A + Sqrt[B]]` and cube-root towers collapse via
  the half-sum identity when the result is cleaner.
- **Inverse trig / hyperbolic identities** — standard relations such as
  `Sin[ArcCos[x]] == Sqrt[1 - x^2]` reduce, and the complementary-angle pairs
  `ArcSin[x]+ArcCos[x]`, `ArcTan[x]+ArcCot[x]`, `ArcSec[x]+ArcCsc[x]` all fold to
  `Pi/2`.
- **Inverse-trig rational-angle combinations** — a `Z`-linear combination of
  `ArcTan`/`ArcSin`/`ArcCos` of constants plus a rational multiple of `Pi` that
  is identically zero is decided exactly: `exp(I e)` is built from the Euler
  closed forms and proven to equal `1` over the algebraic numbers (so
  `e == 0 mod 2 Pi`), with a numeric screen only selecting the `2 Pi` branch.
  Machin-type identities reduce — `4 ArcTan[1/5] - ArcTan[1/239] - Pi/4 -> 0`,
  `ArcSin[3/5] + ArcSin[5/13] - ArcSin[56/65] -> 0`. A constant factor over the
  sum is distributed first, and the rational-multiple-of-`Pi` fold applies to
  every constant sum inside the expression, not only to the whole:
  `FullSimplify[2 (ArcTan[1/2] + ArcTan[2])] = Pi`,
  `FullSimplify[3 (ArcTan[1/3] + ArcTan[3]) + 1] = 1 + 3 Pi/2`. The hyperbolic constant
  combinations (`ArcSinh`/`ArcCosh`/`ArcTanh`) reduce likewise via `e^e == 1`.
- **Conditional identities under `Assumptions`** — identities true only on a
  region/domain reduce when the assumptions establish it, via general machinery
  (never ad-hoc), with a `Reduce`/CAD entailment bridge for the sign/domain
  conditions the lightweight provers cannot settle:
  - radical-product combine `Sqrt[a] Sqrt[b] -> Sqrt[a b]` when a base is
    provably non-negative (`Simplify[Sqrt[x-1] Sqrt[x+1] - Sqrt[x^2-1], x>1] -> 0`)
  - inverse-of-forward `ArcTanh[Tanh[x]] -> x` (`x in Reals`), the hyperbolic
    analogue of `ArcTan[Tan[x]] -> x` on `-Pi/2 < x < Pi/2`; also `ArcSinh[Sinh]`,
    `ArcCsch[Csch]`, `ArcCoth[Coth]` (real argument) and `ArcCosh[Cosh[x]] -> |x|`,
    `ArcSech[Sech[x]] -> |x|` (sign from the assumptions)
  - **hyperbolic sign oracle** — the odd hyperbolics are sign-preserving, so
    `sign(Sinh[u]) = sign(Tanh[u]) = sign(Coth[u]) = sign(Csch[u]) = sign(u)` and
    `Sech[u] > 0`, feeding the principal-root / `Abs` collapse: `Sqrt[Cosh[x]^2-1]
    -> Sinh[x]` and `Sqrt[1-Sech[x]^2] -> Tanh[x]` on `x>0`, with the mirror sign
    flips on `x<0` (`Sqrt[Sinh[x]^2] -> -Sinh[x]`); and the half-angle
    `Sqrt[(Cosh[x]+1)/2] -> Cosh[x/2]`
  - **imaginary-period phase** — the hyperbolic functions have an imaginary
    period, so `Sinh[x + 2 n Pi I] -> Sinh[x]`, `Tanh[x + n Pi I] -> Tanh[x]`,
    `Cosh[n Pi I] -> (-1)^n` for a symbolic integer `n` (a real multiple of `Pi`
    is correctly *not* a period). These, with the complex-component and
    inverse-hyperbolic cases above, form the assumed-hyperbolic stress corpus
    (`tests/test_hyp_assume_simplify.c`), the sibling of the assumed-trig corpus.
  - `Abs[z]^2` / `Re` / `Im` via `ComplexExpand` when the variables are real
  - inverse-function **addition** identities on a region, e.g.
    `ArcTan[x]+ArcTan[y]-ArcTan[(x+y)/(1-x y)] -> 0` on `-1<x<1 && -1<y<1`, and the
    `ArcTanh`/`ArcSinh`/`ArcCosh` analogues — decided by a derivative-constancy
    engine (gradient `== 0`, branch-cut-free on the connected region by `Reduce`,
    value `0` at a sample point) or a pointwise forward-function recognizer.
    These are sound: nothing reduces without the region established (a wrong or
    too-large region, e.g. crossing `x y = 1`, is left unchanged).
- **Logarithm simplification** — `Log` of a positive rational is decomposed over
  its prime factors, and linear combinations of logs are fused
  (`Sum c_i Log[a_i] -> Log[Prod a_i^c_i]`).
- **Log-power symmetry under positivity** — `base^exp -> Exp[exp Log[base]]`
  when the base and every single-arg `Log` argument in the exponent are provably
  positive, exposing the symmetry `x^Log[y] = y^Log[x]` so it cancels
  (`Simplify[x^Log[y] - y^Log[x], x>0 && y>0] -> 0`). Kept only on a strict
  complexity win, so a standalone `x^Log[x]` is left unchanged; the two-sided
  positivity gate is required — a one-sided assumption (only `y>0`) correctly
  does **not** reduce, since the identity fails at `x<=0`.
- **Constant complex powers** — a variable-free `Power[c1, c2]` whose base is not
  a positive real folds to its principal value `Exp[c2 Log[c1]]`:
  `Simplify[I^I - E^(-Pi/2)] -> 0`, `Simplify[(-1)^I E^Pi] -> 1`. Taken only on a
  whole-expression complexity win, so `2^I`, standalone `I^I`, and surds such as
  `(-1)^(1/3)` are preserved.
- **Inverse-function logarithmic forms** — `ArcCos` joins `ArcSin`/`ArcSinh`/
  `ArcTanh` in the `TrigToExp`/`ExpToTrig` table, so
  `Log[x + I Sqrt[1-x^2]] = I ArcCos[x]` is recognised (principal-value general,
  unconditional). `ArcCosh[u] = Log[u + Sqrt[u^2-1]]` is recognised **under
  `u >= 1`** — the combined radical is branch-correct only there, so the gate is
  mandatory (it is left unreduced for `u <= -1`).
- **Range-gated inverse-of-direct trig** — `ArcSin[Sin[x]] -> x` on
  `-Pi/2 <= x <= Pi/2`, `ArcCos[Cos[x]] -> x` on `0 <= x <= Pi`,
  `ArcCot[Cot[x]] -> x` on `0 < x < Pi` (each inverse is a bijection from exactly
  that strip; mirrors the existing `ArcTan[Tan[x]]`). Off-range inputs are left
  unchanged.
- **Root-of-unity powers under integer assumptions** — a root of unity raised to
  an integer-valued exponent is reduced modulo the base's order. The exponent is
  reduced by a Boolean-ring mod-2 reduction (`F2[g]/(g^2-g)`: coefficients mod 2,
  `g^e -> g`, like-monomials XOR — sound because `g^e == g (mod 2)` for integer
  `g`), with `I = (-1)^(1/2)`, `-I = (-1)^(-1/2)` and `E^(I Pi X) = (-1)^X` routed
  to the same engine. So for integer `n, m`: `(-1)^(2n+1) -> -1`, `(-1)^(3n) ->
  (-1)^n`, `(-1)^(n^2) -> (-1)^n`, `(-1)^(n(n+1)) -> 1`, `I^(4n) -> 1`,
  `I^(2n) -> (-1)^n`, `(-I)^(2n) -> (-1)^n`, `(-1)^Mod[n,2] -> (-1)^n`, and
  `(-1)^(n-m) -> (-1)^(n+m)`. It declines (leaves the power unevaluated) on any
  exponent it cannot express as a polynomial in provably-integer generators, and
  off the integer assumption (e.g. `(-1)^(2n)` does **not** fold for real `n`).
- **Pi-periodicity with a compound integer coefficient** — `Sin[K Pi] -> 0`,
  `Cos[K Pi] -> (-1)^K`, and the shift `Sin[t + K Pi] -> (-1)^K Sin[t]` fire for
  any provably-integer `K` (not only a bare symbol), so e.g.
  `Sin[(n+m) Pi] -> 0` and `Cos[(n+m) Pi] - (-1)^(n+m) -> 0`. A factored
  coefficient that is not itself an integer is split into its integer part and
  a residual (v0.6142): `Cos[(n - 1/2) Pi] -> 0`, `Sin[(2n+1) Pi/2] -> (-1)^n`,
  `Sin[(n + 1/3) Pi] -> (-1)^n Sqrt[3]/2`, `Sin[(n + x) Pi] -> (-1)^n Sin[Pi x]`
  `(n/2 + 1/2) Pi`, with no integer term, is left alone. The emitted
  `(-1)^K` is then canonicalised by the root-of-unity reducer above. Also
  `E^(2 I Pi n + z) -> E^z` and `E^(I Pi n + z) -> (-1)^n E^z`.
- **Symbolic GCD/LCM and orthogonal-polynomial values under integer
  assumptions** — for integer `a, b, n`: `GCD[a,a] = Abs[a]`, `GCD[a,1] = 1`,
  `LCM[a,1] = Abs[a]`, `GCD[a,b] = 1` when `|a-b| = 1` (so `GCD[n,n+1] = 1`), and
  `LegendreP[n,-1] = (-1)^n` (`LegendreP[n,1] = 1` is unconditional). The core
  GCD/LCM evaluators are unchanged, so these fire only under the assumption.
- **Gamma / factorial / combinatorics ratios under integer assumptions** — the
  Factorial-ratio engine first converts `Gamma[z] -> Factorial[z-1]`,
  `Pochhammer[a,m] -> Factorial[a+m-1]/Factorial[a-1]`, and
  `Binomial[p,q] -> Factorial[p]/(Factorial[q] Factorial[p-q])` (restoring the
  Gamma form on output), so for integer `n, k`: `Gamma[n+1] = n!`,
  `Gamma[n+2]/Gamma[n] = n(n+1)`, `Binomial[n,k] = Binomial[n,n-k]`, Pascal's
  rule, `Pochhammer[1,n] = n!`, and `Factorial2[2n] = 2^n n!`. The conversion is
  gated on an active integer-assumption context so unassumed `Simplify` and the
  Sum engine are unaffected.
- **Rounding and modular reductions under integer assumptions** — for integer
  `n`: `Floor[n] -> n`, `Ceiling[n] -> n`, `Round[n] -> n`,
  `FractionalPart[n] -> 0`, `Mod[n, 1] -> 0`; integer-shift extraction
  `Floor[n + x] -> n + Floor[x]` (and `Ceiling`/`Round`/`FractionalPart`)
  floor-division `Floor[P/d] -> (P - Mod[P,d])/d` so
  `Floor[n/2] + Ceiling[n/2] -> n`; divisibility `Mod[n m, m] -> 0`; and
  parity-preserving `Mod[n^2, 2] -> Mod[n, 2]`. Each declines off the integer
  assumption (`Floor[n]` and `Mod[n,1]` are left alone for real `n`).
- **Branch-gated power of an exponential** — `(E^w)^r -> E^(r w)` when `Im[w]` is
  provably in `(-Pi, Pi]` (so the principal `Log` recovers `w`), e.g.
  `Sqrt[E^(2 I x)] -> E^(I x)` under `-Pi/2 < x < Pi/2`. This is the sound,
  assumption-gated counterpart of `PowerExpand`'s unconditional collapse, so it
  does **not** reduce off the strip.
- **Pythagorean completion and reduction** for trig and hyperbolic squares.
- **Exact trig/exp zero-recognition** — a `Plus` that is a rational function of a
  single exponential kernel `t = E^(I x)` and is identically zero (canonically a
  Risch antiderivative diff-back `D[G] - f`) is proven `0` by exact rational
  point-evaluation on a Nullstellensatz grid — no numeric sampling, no slow
  `Together`. When that rigorous test declines — because of bare polynomial
  dependence on the kernel variable (e.g. the `x` in the `x E^x Sin[x]`
  diff-back) or mixed real+imaginary exponential kernels
  (`E^((1+I) x) = E^x E^(I x)`) — an exact `TrigToExp`-collapse fallback catches
  the identity: `Simplify[D[Integrate[x E^x Sin[x], x], x] - x E^x Sin[x]] -> 0`,
  and angle-addition identities such as
  `Sin[x] Cos[y] + Cos[x] Sin[y] - Sin[x + y] -> 0` collapse too. A circular trig
  head with an affine argument `k x + c Pi` (`c` rational) is handled by
  expanding the constant phase out of the kernel (the `c Pi` part contributes
  exact root-of-unity coefficients), so `Tan[Pi/2 - x] - Cot[x] -> 0`,
  `Tan[x] + Tan[x + Pi/3] + Tan[x + 2 Pi/3] - 3 Tan[3 x] -> 0`, and
  `Sin[x] Sin[Pi/3 - x] Sin[Pi/3 + x] - 1/4 Sin[3 x] -> 0` (and `PossibleZeroQ`
  agrees). The same applies to a hyperbolic head with an affine *imaginary*
  phase `k x + i c Pi` (`Cosh[i c Pi] = Cos[c Pi]`, `Sinh[i c Pi] = i Sin[c Pi]`
  fold to the same root-of-unity coefficients), so `Tanh[x + I Pi] - Tanh[x]
  -> 0`, `Tanh[I Pi/2 - x] + Coth[x] -> 0`, and `Tanh[x] + Tanh[x + I Pi/3] +
  Tanh[x + 2 I Pi/3] - 3 Tanh[3 x] -> 0`.
- **Trig / radical-trig rational normal form** — rational functions of trig and
  hyperbolic kernels are reduced to a canonical fraction modulo the Pythagorean
  ideal. A quadratic radical of a kernel (e.g. `Sqrt[Tan[x]]`, `Tan[x]^(3/2)`) is
  carried as an algebraic generator `l` with `l^2 = g`, so rational functions of
  `Sqrt[Tan[x]]` reduce too — `Simplify[Tan[x]/Sqrt[Tan[x]]] -> Sqrt[Tan[x]]`,
  and `D[Integrate[Sqrt[Tan[x]], x], x] // Simplify -> Sqrt[Tan[x]]`. Radicands
  that are rational with an *odd* generator in the denominator (`Cot = Cos/Sin`,
  `Csc = 1/Sin`) are handled too: the inverse odd-generator powers the relation
  injects are cleared before the denominator is rationalised, so
  `Simplify[Cot[x]/Sqrt[Cot[x]]] -> Sqrt[Cot[x]]`.
- **Radical function-field normal form** (radical function-field work,
  `nfrat_radical_normal_form` in `src/poly/nfrat.c`, called first by
  `simp_algebraic_field`). An expression rational in variables `x1..xm`, in
  constant algebraic numbers and in radicals `B^(p/q)` of non-constant radicands
  `B` in `K(x)` is an element of `L = K(x)[h_1..h_r]/(h_i^Q_i - R_i)`, `K` the
  number field of the constants (`Q` when there is none):
  - *the tower*: one generator per radicand class, a class being a radicand up
    to a positive rational factor (`(2 x)^(1/3) = 2^(1/3) x^(1/3)` holds for
    principal values, since `arg(2 x) = arg(x)`). `Q_i` is the lcm of the
    class's indices, and `B^(p/q) = g^(p Q/q)` with `g = B^(1/Q)`: an integer
    power of one principal radical is always exact, so
    `(8 + x^3)^(5/3) = (8 + x^3) g^2`. A rational radicand `N/D` is rescaled to
    the integral `h = D g`, `h^Q = N D^(Q - 1)` (every generator's variable is
    fixed before any `R` is built; until v0.6962 a later generator aliased the
    first variable and `Sqrt[1 + 1/x^2]` beside `Sqrt[1 + x^2]` got `R = 0`, so
    `Simplify[(2 + 3/x^4)^(5/4) - (3 + 2 x^4)^(5/4)/x^5]` was `0`, false
    outside `|Arg[x]| < Pi/4`). A bare-symbol radicand `s` is
    eliminated, `s = t^Q` with `t` transcendental (exact on every branch, no
    dimension). No other identification is made: `Sqrt[a] Sqrt[b] -> Sqrt[a b]`
    and `(-B)^(1/2) -> I B^(1/2)` fail on part of the plane, so dependent
    radicands keep separate generators.
  - *arithmetic*: an element is `A / P_1^e_1 .. P_s^e_s`, `A` reduced modulo the
    relations and the `P_j` generator-free monic polynomials over `K`.
    Denominators are rationalised by the norm: per generator, the traces
    `Tr(A^k) = Q [h^0] A^k` give the characteristic polynomial of
    multiplication by `A` (Newton's identities), and Cayley-Hamilton gives
    `A adj = Norm(A)`. The identity holds in any commutative ring, so the
    rewrite is exact; a zero norm (a zero divisor, `(x^2)^(1/2) - x`) declines.
    The content is cancelled over `K` with certified gcds.
  - *canonical form and zero test*: the form is canonical when `L` is a field,
    which Kummer theory decides (each radicand has a squarefree factor, of
    multiplicity prime to its index, coprime to every other radicand). A zero
    normal form is a proof of zero in every case.
  - *read-back*: `Sum c_m(x) y^m`, each `c_m` factored over `K` and written in
    the caller's own constant radicals, with a radicand factor absorbed into its
    radical when that shortens the term
    (`c y^2/(8 + x^3) = c (8 + x^3)^(-1/3)`). The sum, the sum over one
    denominator and the dual `1/nf(1/nf)` are scored, and the lowest is kept
    when it beats the input; the generator engine below is the fallback
    (nested radicals, transcendental atoms).

  The reported `D[Integrate`GeneralisedGoursat[(x - 1 - Sqrt[3] I)/((x + 1 +
  Sqrt[3] I) (x^3 + 8)^(1/3)), x], x]` (902 leaves, constants `(-1)^(1/3)`,
  `2^(1/3)`, `(-2)^(1/3)`, `(-1/2)^(1/3)`, `Sqrt[3]`) took 3.3 s (7.4 s on a
  loaded machine) and returned about 15 unsimplified fractions; `Simplify` now
  gives `(-2 (-1)^(1/3) + x)/((2 (-1)^(1/3) + x) (8 + x^3)^(1/3))`, the integrand
  (`2 (-1)^(1/3) = 1 + I Sqrt[3]`), in 0.15 s. Branch traps stay as they are:
  `Simplify[Sqrt[x] Sqrt[1 + x] - Sqrt[x + x^2]]`, `Simplify[Sqrt[-x] - I Sqrt[x]]`,
  `Simplify[(x^3)^(1/3) - x]` and `Simplify[(-8 - x^3)^(1/3) + (8 + x^3)^(1/3)]`
  are unchanged. Caps: dimension 64 (eliminated radicands free), 6 classes,
  16 variables, the nfrat term budget, and an a-priori bound on `[K:Q]` (read
  off the prime factors of rational radicands, the root-of-unity orders and the
  index of each nested radical; at most 32 for the rational part), because the
  primitive element of a degree-54 field takes ~25 s to build. When the field
  takes an input of more than 1000 leaves the generator engine is skipped, and
  on a result of more than 150 leaves neither the re-dispatch polish nor
  `simp_dispatch`'s second pass over a kernel-free result runs: they work in
  the same field and never improved the form there, and on an 89k-leaf Trager
  derivative they were whole Simplify searches on every sub-node (3 s).

  On a 146-case sample of benchmark 265 (`Simplify[D[F, x]]`, `F` the
  `GeneralisedGoursat` answer) the integrand or a form no larger comes back in
  134 cases, against 105 before; total time 1148 s -> 230 s. On 118 `Trager`
  answers, 96 against 89. No case got worse. The misses are `RootSum` answers
  (not a radical field), two forms one and three leaves larger, the
  degree-54 field, and timeouts in both binaries.
- **Algebraic-function-field canonical form** (v0.6117, `simp_algebraic_field`
  in `src/simp/radrat.c`) — a rational function of radicals with a symbolic radicand
  gets the `RootReduce` canonical form over the field its radicals generate (any
  number of radicals, parameters and nesting levels; see `RootReduce` in
  `algebra.md`). The denominator is rationalised by one linear solve over
  `Q(params)`, and radicand factors are absorbed back into the radicals. The pass
  runs as a top-level fast path, before the per-subnode descent, and in
  `simp_dispatch`. Its result is adopted only when the score strictly improves, and
  it is then polished by the assumption-aware bottom-up pass. It returns a
  re-differentiated algebraic antiderivative to its integrand in milliseconds:
  `Simplify[D[Integrate[1/(x^4 + 1)^(1/4), x, Method -> "Trager"], x]] ->
  1/(1 + x^4)^(1/4)` (3 ms; was left as an unreduced quotient), and
  `Simplify[D[Integrate[x^(4/3)/(a Sqrt[x] + b)^(2/3), x], x]] ->
  x^(4/3)/(b + a Sqrt[x])^(2/3)` (5 ms; was unreduced). Algebraic dimension is
  capped at 64 and input size at 20000 leaves.
  **Transcendental atoms** (v0.6585). Simplify's call builds the field over
  `Q(params, T_1..T_k)(radicals)`. Each atom `T_i` the algebra cannot see into is
  a free parameter:
  - a kernel (`Log[x]`, `f[x]`, `BesselJ[0, x]`)
  - a power with a symbolic exponent, split into integer powers of one generator.
    `E^(3x)` and `E^(6x)` become `g^3` and `g^6` with `g = E^x`, and
    `E^(-I x)` becomes `(E^(I x))^-1`. A radical of a generator reads back as
    that radical: `Sqrt[g]` is `Sqrt[E^x]`, never `E^(x/2)`, since
    `(E^z)^(p/q) = E^(p z/q)` holds only for `-Pi < Im[z] <= Pi` (v0.6962
    `Simplify[Sqrt[E^x] - E^(x/2)]` was `0`). Rational coefficients of one
    exponent monomial share one generator `b^(m/L)`, `L` the lcm of their
    denominators, after a numeric coefficient is distributed over a sum:
    `E^x`, `E^(x/2)` and `E^((1 + x)/2)` are `g^2`, `g` and `E^(1/2) g` with
    `g = E^(x/2)` (v0.6962). Before, `E^(x/2)` and `E^((1 + x)/2)` were
    generators independent of `E^x`, and the dual form of
    `Sqrt[E^(1 + x)] + E^((1 + x)/2)` divided by the hidden zero
    `E g1 - g0^2`, so Simplify returned `0`. Generators that still share a
    monomial (an `I`-rational or irrational coefficient) make the layer
    decline.

  The layer runs only when a radicand outside the kernels holds an atom
  (`Sqrt[a + E^(3x)]`, `Sqrt[a + Log[x]]`). An atom next to radicals with plain
  radicands (`U Erf[..]/(Sqrt[1/nu] Sqrt[nu])`) leaves the engine declining as
  before, so the general search, which the fast path would otherwise pre-empt,
  keeps those inputs. The layer has its own budget: dimension ≤ 8 and ≤ 6
  parameters. Once it runs, the imaginary unit enters as the root of unity `omega`
  (`omega^2 + 1 = 0`), ordered below every radical. This is sound: an identity in independent
  indeterminates survives substituting each atom's value. A numeric-constant
  kernel (`Root[..]`, `Sin[Pi/7]`) is not generic, so it declines. When the input
  has circular or hyperbolic heads, Simplify also reduces `TrigToExp[input]`, reads
  it back with `ExpToTrig`, and keeps the lower-scoring form. Trig atoms are
  related (`Sin^2 + Cos^2 = 1`), and over `E^(I x)` the field sees that relation.
  Examples:
  - `Simplify[D[Integrate[1/Sqrt[E^(3x) + a], x, Method -> "Bronstein"], x]] ->
    1/Sqrt[a + E^(3 x)]` (was `-1/Sqrt[a] - E^(3 x)/(a Sqrt[a + E^(3 x)] -
    Sqrt[a] (a + E^(3 x)))`)
  - `... Cos[x]/Sqrt[3 + Sin[x]] ... -> Cos[x]/Sqrt[3 + Sin[x]]`
  - `... 1/(x Log[x] Sqrt[a + Log[x]]) ...` round-trips.

  RootReduce and the Together/Cancel zero test keep the plain field. The
  out-of-sample sweep `tools/simplify_atoms/gen.m` covers 300 random integrands
  in 15 families, 3 seeds and the Bronstein and Automatic methods. 285 are
  decided, all recovered: 279 as the integrand itself, and 6 with the numeric
  content of a radicand pulled out (`Sqrt[4 + y]/Sqrt[2]` for `Sqrt[2 + y/2]`).
- **Square-root generator reduction** (`simp_algebraic`): up to four distinct
  `Sqrt` bases become generators `g_i` with `g_i^2 = u_i`, the expression is
  reduced over `Q(vars)[g_1, ..., g_n]` and its denominator rationalised by
  conjugation. The pass engages only when every surd sits in a polynomial
  position -- reached through `Plus`, `Times` and the base of an integer or
  half-integer power. A surd inside an exponent, a function argument or the base
  of a symbolic power (`x^((1 + Sqrt[5])/2)`, `Log[Sqrt[x]]`,
  `(1 + Sqrt[x])^a`) is outside its ring, and the input is left to the other
  transforms (before, `Simplify[(Sqrt[x] + 1)^a/(Sqrt[x] - 1)]` printed
  `CoefficientList::poly` naming the internal generator, and `Check[]` took its
  failure branch).
- **Multi-generator radical rational normal form** — a rational function of two
  or more distinct radical bases (e.g. `a^(1/3)` and `(a+b x)^(1/3)`) is reduced
  in the quotient ring `K[g_1, ..., g_n] / <g_k^{q_k} - base_k>`: each base is
  carried as an algebraic generator, the terms are combined over a common
  denominator, reduced modulo the generator relations, and the denominator is
  rationalised, before the radicals are substituted back. This recovers cross-base
  cancellations the single-generator `Together`/`Cancel` path cannot — e.g.
  `D[Integrate[1/(x^3 (a+b x)^(1/3)), x], x] // Simplify -> 1/(x^3 (a+b x)^(1/3))`.
  **Algebraic *constant* radicals** such as `Sqrt[2]` are collected as generators
  too (with the relation `s^q - c`, e.g. `s^2 - 2`), so a rational function of `x`,
  one `x`-dependent radical, and a constant radical in its coefficients — the shape
  of an antiderivative re-differentiated against its integrand — reduces too:
  `D[Integrate[(x^2+1)/(x^3 Sqrt[2x^4-2x^2+1]), x], x] - integrand // Simplify ->
  0` (previously this fell into the algebraic-field `Together` over
  `Q(x)[R]/(R^2-q)` and did not terminate). The pass engages only when at least
  one base carries a free symbol — a purely numeric radical identity is left to the
  `RootReduce`/qqbar pass — and the result is adopted only when its `SimplifyCount`
  strictly improves, so it never regresses a case.
- **Equation / inequality rebalancing** — a binary relation is normalised by
  dividing through the GCD of integer coefficients and partitioning terms across
  the relation; the rebalanced form is kept when its `SimplifyCount` is lower.
  Strict inequalities flip when divided by a negative.

### Assumptions

`Simplify[expr, assum]` simplifies under `assum`, which may be equations,
inequalities, domain specifications such as `Element[x, Integers]`, or logical
combinations of these. A list `{a1, a2, ...}` is treated as the conjunction
`And[a1, a2, ...]`. Under provable positivity / reality, `Simplify` applies
`Log`/`Power` identities — `Log[a b] -> Log[a] + Log[b]`, `(a b)^c -> a^c b^c`,
`(a^p)^q -> a^(p q)`, `Log[a^p] -> p Log[a]` and the like — whenever the
operand-domain conditions follow from the assumption set. The reverse
direction, fusing `Sum[c_i Log[a_i]]` into one `Log`, needs every `a_i > 0`
and either integer ratios `c_i/c_1` (fused as `c_1 Log[Product[a_i^(c_i/c_1)]]`)
or every `c_i` real. A positivity that the reduction-based entailment or
`Refine` derives counts only when every variable of `a_i` is known to be real,
since both read `a > 0` with real variables. So `Log[2 + x^2] + Log[3 + x^2]`
and `x Log[2] + x^2 Log[3]` are left alone with no assumptions (each fusion
is off by `2 Pi I` at `x = 1 + 2 I`), and are fused under
`Element[x, Reals]`. Per-symbol sign facts
drive `Sqrt[x^2] -> x` / `-x` / `Abs[x]`, and integer facts drive the
`Sin[n Pi] -> 0`, `Cos[n Pi] -> (-1)^n` family.

**Radicals of sums under assumptions (v0.6963).**
- **When it applies:** a power `b^e` whose base is a sum, with `e` not provably an
  integer. Often the sum is a quotient in disguise, `1 + 1/x^2 = (1 + x^2)/x^2`.
- **The rewrite:** the base is brought to its factored rational normal form
  (`Together`, then `FactorList` over Q), `b = c Π f_i^(k_i)`. Every factor provably
  positive under the assumptions splits out as `f_i^(k_i e)`, and the rest stays
  together inside one power.
- **Soundness:** for `P > 0`, `(P R)^e = P^e R^e` on the principal branch for any
  `R` and `e`.
- **Even powers:** a real factor to an even power splits as `|f|^(k e)`. So
  `(x^6)^(1/3) → x^2` and `Sqrt[x^2 + 2 x y + y^2] → Abs[x + y]` for real `x, y`.
- **Examples:** `Simplify[(1 + 1/x^2)^(3/2) - (1 + x^2)^(3/2)/x^3, x > 0]` and
  `Simplify[Sqrt[(x - 1)/(x^2 - 1)] - 1/Sqrt[x + 1], x > 1]` are 0.
- **When the factors are not provably positive:** they are left inside one power.
  `Sqrt[(x - 2) (x - 3)]` is not split for `x > 0`, where both factors can be
  negative.
- **Cost:** one `Together` and one `FactorList`, only under assumptions and only
  for a sum or even-power base.

A **deep sign oracle** extends `Abs[g] -> ±g` and `Sqrt[g^2] -> ±g` to an
*arbitrary* real `g` whose sign is fixed on the assumed region — not just bare
symbols. It layers the structural provers, a decomposition of the pole-bearing
trig family (`sign[Tan] = sign[Sin] sign[Cos]`, `sign[Sec] = sign[Cos]`, …), and
a sound Reduce/CAD base case (a sign is proved only when the opposite strict
inequality is unsatisfiable on the region). It declines — leaving `Abs`/`Sqrt`
intact — wherever the sign is not constant (e.g. `Abs[Cos[x]]` on `0 < x < Pi`,
which flips at `Pi/2`, or an unbounded region).

When no positional assumption and no `Assumptions` option are given, `Simplify`
reads the current value of `$Assumptions`.

A predicate that appears literally among the assumed facts folds to `True`:

### Options

- **`Assumptions`** (default `$Assumptions`) — the facts assumed while
  simplifying. An explicit `Assumptions -> X` overrides `$Assumptions`; a
  positional assumption is conjoined with `$Assumptions`.
- **`ComplexityFunction`** (default the built-in `SimplifyCount` measure) — ranks
  candidate forms; `Simplify` returns the lowest-scoring one. A custom function
  `f` must return an integer or bigint for `f[candidate]`; otherwise the default
  is used. `ComplexityFunction -> Automatic` is a synonym for the default and
  takes the fast native scoring path. Compared with the default, `LeafCount`
  drops the integer-digit penalty.
- **`TransformationFunctions`** (default `Automatic`) — the functions applied to
  try to transform parts of `expr` (see [TransformationFunctions](#transformationfunctions)).
- **`TimeConstraint`** (default `Infinity`) — a budget in seconds of **CPU time**
  (process CPU, `mth_cpu_seconds`), not elapsed time: it bounds how much of the
  search is tried, so it decides which form comes back, and an elapsed-time budget
  stopped the search earlier on a busy machine.
  A scalar `t` bounds the **whole call**: the budget is honoured on every path —
  the heuristic search, the specialised rational/polynomial/log-exp pipelines
  (including the SHAPE_RATIONAL input that dispatches straight to a pipeline),
  the bottom-up descent, and the seed phase — so the entire `Simplify[expr, …]`
  returns the best form found so far once `t` is exhausted. A list
  `{tLoc, tTot}` additionally caps each individual sub-expression's search at
  `tLoc` while the whole call is capped at `tTot` (matching `FullSimplify`); a
  one-element `{tLoc}` sets the per-sub-expression budget only. The check is
  synchronous between search steps, so it fails gracefully with no memory leak,
  but it does **not** interrupt a single long-running kernel call mid-flight (a
  pathological single `Together`/`Factor` is instead bounded by the poly engine's
  own degree/size guards). `Infinity` (the default) imposes no limit.

**Inverse-trig folding to rational multiples of π (v0.6491).** A sum of
ArcTan/ArcSin/ArcCos/ArcCot terms whose value is (p/q)π, with q ≤ 360, folds to
that value only when the inverse-function decider proves the difference zero:
`Simplify[4 ArcTan[1/5] - ArcTan[1/239]] = Pi/4`.

**Kummer-field denesting and Root objects (v0.6493).**
- A pure radical constant with a nested radical r^(1/n) is denested when
  r^(1/n) = c^(1/n) u with c rational and u in the Kummer field of r's
  radicals. The candidate is found by lattice reduction and proved exactly:
  `Simplify[(2^(1/3) - 1)^(1/3)] = (3^(1/3) - 6^(1/3) + 12^(1/3))/3`.
- A Root of a composed binomial or quadratic q(x^m) is given in radicals.

**Wave 5 (2026-11).** An And/Or of real comparisons in one variable with exact polynomial sides is decided by the univariate real solver: `Simplify[x < 2 && x > 3]` is `False`, `Simplify[x > 3 && x > 2]` is `x > 3`. `Max`/`Min` are refined under the assumptions (`Simplify[Max[x, y], x > y]` is `x`). Wrong argument counts give `Simplify::argt` / `::nonopt`.

**Relations merged under assumptions and per variable (2026-12-29).** The
merge also runs when assumptions are given, and on an And/Or that mentions
several variables it merges each variable's operands separately:
`Simplify[1 < t && 2 < t, t > 0]` is `t > 2`, and
`Simplify[x > 1 && y > 0 && x > 2 && y > 3]` is `x > 2 && y > 3`. Operands
that couple variables (`x + y > 0`) are kept as they are. Each merge is an
equivalence over the Reals, so it holds under any assumptions. With
assumptions, Simplify also simplifies the unmerged form relation by relation
and returns the smaller of the two: `Simplify[t > -1 && t < 5, t > 0]` is
`t < 5`, not the merged `-1 < t < 5`.

## Implementation notes

**Algorithm.** Simplify is a complexity-weighted, memoized candidate-set search
over the existing battery of algebraic transforms. `builtin_simplify`
(`simp_builtins.c`) parses options — a positional or `Assumptions ->`
assumption (combined into the `$Assumptions` default with `And`), a
`ComplexityFunction`, and `TransformationFunctions` — builds an `AssumeCtx` of
normalised facts, then drives the search. Inexact inputs are rationalised on
entry and numericalised on exit (`internal_rationalize_then_numericalize`).
`Equal`/`Less`/`And`/... heads are threaded manually (with a relational
rebalancing candidate). The head carries only `Protected`. A `List`
argument is simplified as one expression, except inexact input, which
`simplify_thread_list` threads element by element so that numeric
contagion does not cross list boundaries.

The core driver is `simp_bottomup` (`simp_bottomup.c`), which descends into
every `Plus`/`Times`/`Power` child (memoizing each result in a `SimpMemo` hash
table) and dispatches each node through `simp_dispatch` → `simp_search`.
`simp_classify` routes pure-polynomial/rational shapes to dedicated pipelines
(`simp_pipeline_polynomial`/`_rational`/`_logexp`) and there are top-level fast
paths: a `SHAPE_RATIONAL` shortcut that runs `Together`/`Cancel`/`Factor` once
at the top, an algebraic-tower `Together[expr, Extension -> Automatic]` collapse,
and a `simp_trig_rational` substitution that maps trig/opaque subtrees to ground
symbols and works in the quotient ring.

`simp_search` is the heuristic engine. It seeds a `CandSet` with the input plus
the output of a long list of correctness-preserving rewriters (assumption rules,
log/exp identities, `SimpLogRules`, trig roundtrip, ExpToTrig, Pythagorean
square-completion / reduction / canonicalisation, trig-at-rational-Pi, tan-
addition, half-angle, radical product combine, sqrt/cube-root/algebraic
denesting, roots-of-unity, factorial decomposition, per-variable Collect). It
then runs `SIMP_ROUNDS` (= 2) rounds in which every seed is fed through the
`SIMP_TRANSFORMS` table — `Together, Cancel, Expand, ExpandNumerator,
ExpandDenominator, Factor, FactorSquareFree, FactorTerms, Apart, TrigExpand,
TrigFactor, TrigReduce, TrigToExp` — plus chained Pythagorean/radical/trig-Pi
passes. Each transform call is gated by `transform_can_fire` (cheap precondition
check) and the running best is updated by `update_best` against the complexity
score; candidates strictly worse than their parent are dropped from the next
round (with a loosened `2*parent + 8` bound for TrigExpand and the seed-phase
blow-up guard). A short-circuit (`simp_best_is_zero`) exits as soon as a literal
`0` is reached. Final polish passes apply `simp_lift_common_factor`,
`transform_pythag_reduce`, and `canon_negate_pairs`.

After the search, `builtin_simplify` runs a fixed tail of exact folds, each kept
only when it does not raise the score: a constant-algebraic fold
(`flint_qqbar_is_constant_algebraic` / `flint_qqbar_reduce_coeffs`, which treats
trig at any rational multiple of `Pi` as an algebraic number through the root of
unity `exp(i pi r)`, so `Tan[Pi/7] Tan[2 Pi/7] Tan[3 Pi/7]` becomes `Sqrt[7]`);
`simp_const_cpow_fold` (principal value of a constant power with a
non-positive-real base, so `I^I - E^(-Pi/2)` goes to `0`); `simp_invtrig_combo_is_zero` /
`simp_invhyp_combo_is_zero` (a Z-combination of inverse trig/hyperbolic
functions of constants is proved a multiple of `2 Pi` by checking `exp(i e) == 1`
in qqbar, then a numeric screen picks the branch, as in Machin's formula); and, under
assumptions, `simp_invhyp_addition_is_zero` and `simp_region_identity_is_zero`,
which prove an inverse-function identity on a box region from
derivative constancy. Every partial derivative must be exactly 0, every
branch-sensitive subterm is shown by `Reduce` to stay off its cut, and the
value at a `FindInstance` point must be exactly 0. Last comes a confluence
post-pass. When the result still holds a rounding or `Mod` head, it runs
`apply_assumption_rules` to a fixpoint, so `Simplify[Floor[n], n ∈ Integers]`
agrees with `Refine`. A `transform_trigexp_vanish` fast path ahead of the
bottom-up descent proves rational functions of trig/exp kernels identically
zero (`E^(k I x) -> t^k`, exact numerator test), so they never reach the
per-node search.

**Assumption engine.** `AssumeCtx` facts feed two layers. The first is the fast
structural provers (`prov_pos`, `prov_int`, `prov_re`, …) and
`assume_structural_rewrite` (`simp_assume_rewrite.c`). That file holds the
integer-assumption rules: the Boolean-ring parity reduction `simp_reduce_mod2`
and `canon_neg1_pow` route every root of unity `(-1)^Y`, `I^Y` and
`E^(I Pi Y)` to a reduced sign. `trig_pi_shift_symbolic` gives
`Sin[t + k Pi] -> (-1)^k Sin[t]` for a provably-integer `k`. It also holds the
floor-division and `Mod` reductions, `GCD`/`LCM`/`LegendreP[n,-1]` folds,
Gamma/Binomial/Pochhammer ratios via `simp_factorial`, and inverse-of-forward
collapses on a known branch: `invtrig_branch_reduce` takes a two-sided numeric
interval and verifies it lies in a single branch. `invtrig_multiangle_reduce`
emits `ArcCos[1-2x^2] -> 2 ArcSin[x]` only on a `Reduce` proof. The same file
also holds the Schwarz reflection `Conjugate[H[z]] -> H[Conjugate[z]]` for
branch-cut-free `H`. The second layer
is a `Reduce`/CAD entailment oracle (`assume_reduce_entails`, as used by
`Refine`). A fact `P` holds if `Reduce[A && !P]` is `False`. Behind it,
`assume_sign_nonneg_deep` / `assume_sign_nonpos_deep` decide the sign of an
arbitrary subterm, splitting `Tan`/`Sec`/`Csc` into `Sin`/`Cos` signs first. That
is what resolves `Abs[g] -> ±g` and `Sqrt[g^2] -> ±g` (`simp_logexp_abs.c`,
with `sqrt_prepare_radicand` turning `1 + Cos[2 u]` into `2 Cos[u]^2` inside a
radical). Assumption-gated power rules (`transform_powbase_to_exp_assuming`,
`simp_radical_combine_assuming`, `(a^p)^q -> a^(p q)` only when `p` is
provably real) complete the set. Every gated rule declines off its
assumption, and no assumption path uses `PossibleZeroQ`.

**TimeConstraint.** A scalar `TimeConstraint -> t` (or `{tLoc, tTot}`) arms a
whole-call deadline, `g_simp_call_deadline` (`simp_arm_call_deadline`). It is
checked in `simp_dispatch`, the specialised pipelines, `simp_bottomup`, the seed
phase and the round loop. A nested `Simplify` can only tighten the deadline. The
check is synchronous: it cannot interrupt a single running kernel call. The poly
layer's degree-monotonicity guards (`pseudo_rem_standard`) cover that case.

**Complexity scorer.** Candidates are ranked by `score_with_func`: with no user
`ComplexityFunction` this is `simp_default_complexity` (the SimplifyCount metric
— LeafCount with integers contributing their decimal-digit count) plus a
`nested_radical_penalty` (+3 per truly-nested radical). A user function is
evaluated as `f[candidate]`; an Integer result is used directly, a BigInt scores
`SIMP_SCORE_INF`, anything else falls back to the default. Lower wins; ties
favour the form that reached the score plateau first (force-take semantics let
assumption/log/factorial rewrites win even on a tie).

**Data structures.** `CandSet` (dynamic `Expr*` array, dedup via `expr_eq`, capped
at `SIMP_CAND_CAP` = 12); `SimpMemo` (256-bucket chained hash of input→best for
the bottom-up driver); `AssumeCtx` (flat fact array from `assume_ctx_from_expr`);
a per-Simplify `FactorMemo` shared by Factor/Trig* so duplicate subexpression
work hits the cache. Each transform is invoked as `f[candidate]` through the real
evaluator (`traced_call_unary`), so Simplify composes the same builtins exposed
in the REPL.

**Limits.** Simplify is not a complete decision procedure. The `Reduce`
entailment is capped by variable count, and a decline leaves the subterm
alone, so wins under assumptions depend on what the provers and CAD can
settle. Because the search is scored, a correct rewrite that does not lower
`SimplifyCount` can be dropped. On `Pi/2 < x < Pi`, `ArcSin[Sin[x]]` stays
as it is, while `Refine` returns `Pi - x`. Simplify is symbolic and has no
NDArray or `Compile[]` path.

- `Protected`. **Not** `Listable`: a `List` in the assumption position is a
  conjunction of facts (see below), not a threading axis.
- The built-in transformation collection tries `Together`, `Cancel`, `Expand`,
  `Factor`, `FactorSquareFree`, `Apart`, `TrigExpand`, `TrigFactor`, a
  `TrigToExp`/`ExpToTrig` roundtrip, and per-variable `Collect`, keeping the
  smallest result.
- **Circular and hyperbolic forms are kept.** No candidate may introduce an
  exponential that the input of the `Simplify` call lacks: none at all when the
  input has no `E^u`, and no complex `E^(I u)` when it has only real ones.
  `TrigToExp` still seeds the search, so an exponential intermediate that
  collapses to an exponential-free form still wins
  (`Simplify[Log[Cosh[x] + Sinh[x]] - x, x > 0]` is 0, and so is
  `Simplify[Log[E^(I x)] - Log[Cos[x] + I Sin[x]]]`). The roundtrip may not
  fold an exponential factor into a complex trig argument either. So
  `Simplify[Cos[x] + I Sin[x]]`, `Simplify[Cosh[x] + Sinh[x]]` and
  `Simplify[ExpToTrig[E^(I x)]]` are left as they are, as in the reference,
  even though the exponential form is smaller. `Simplify[E^(-t) (Cos[2 t] + I
  Sin[2 t])]` is `(Cos[t] + I Sin[t])^2/E^t`. Mixed inputs still convert:
  `(Cosh[x] + Sinh[x])/E^x -> 1`, `E^(2 x) + Cosh[x] + Sinh[x] -> E^x + E^(2 x)`.
  `FullSimplify` offers `TrigToExp` as one of its own transformation functions,
  so `FullSimplify[Cos[x] + I Sin[x]]` is `E^(I x)` and
  `FullSimplify[Cosh[x] - Sinh[x]]` is `E^(-x)`.
- The default complexity measure is `SimplifyCount` — total subexpression count
  plus the decimal-digit count of integer leaves — so `100 Log[2]` is preferred
  over its expanded `Log[2^100]` form.
- **`Root[...]` objects** are treated as the constant algebraic numbers they are:
  a qqbar pre-pass canonicalises constant-algebraic subexpressions
  (`Simplify[Root[1+#^4&,2]^3 + Root[1+#^4&,2]]` → `I Sqrt[2]`), and an expression
  whose coefficients are `Root` objects is simplified without the multivariate
  blow-up that treating each `Root` as a polynomial generator once caused. A
  rational-function identity with `Root` coefficients collapses to `0` when the
  `Root`s are radical-expressible (degree ≤ 4, or a binomial); e.g.
  `Simplify[D[Integrate[Sqrt[Tan[x]], x], x] - Sqrt[Tan[x]]]` → `0`.
- Threads manually over `List`, `Equal`, `Unequal`, `Less`, `LessEqual`,
  `Greater`, `GreaterEqual`, `And`, `Or`, and `Not`, carrying any options through
  into each sub-call.

**Attributes:** `Protected`.

## References

**See also:** [Csc](../../elementary-functions/Csc/), [Sech](../../elementary-functions/Sech/), [Csch](../../elementary-functions/Csch/), [Chop](../../elementary-functions/Chop/), [Re](../../arithmetic/Re/), [Im](../../arithmetic/Im/), [Conjugate](../../arithmetic/Conjugate/), [Abs](../../arithmetic/Abs/)

- Joel S. Cohen, *Computer Algebra and Symbolic Computation: Mathematical Methods* (A K Peters, 2003).
- Source: [`src/simp/simp_builtins.c`](https://github.com/stblake/mathilda/blob/main/src/simp/simp_builtins.c)
- Specification: [`docs/spec/builtins/simplification.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/simplification.md)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)
- Tests: [`tests/test_assuming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assuming.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)

## Notes & additional examples

### Notes

- **Search, not rewriting.** `Simplify` seeds a candidate set with the input
  and the output of many exact rewriters. It then runs `Together`, `Cancel`,
  `Expand`, `Factor`, `Apart`, `TrigExpand`, `TrigReduce`, `TrigToExp` and
  related transforms on each candidate, and returns the lowest-scoring form
  (`SimplifyCount` by default, or any `ComplexityFunction`). A correct
  rewrite that does not lower the score can still lose: on
  `Pi/2 < x < Pi`, `Simplify[ArcSin[Sin[x]]]` stays as it is, while
  `Refine` returns `Pi - x`.
- **Assumptions.** The assumption argument is a positional second argument
  or `Assumptions -> …`; a positional one is conjoined with `$Assumptions`
  (and with `Assuming`). The rules that depend on assumptions are sound by
  construction. Each needs its assumption proved, by the structural provers
  or a `Reduce`/CAD entailment, and declines otherwise: `(-1)^(2 n)` does not
  reduce for real `n`, and `Abs[Cos[x]]` on `0 < x < Pi` is left alone.
  `(a^p)^q -> a^(p q)` needs both `a > 0` and `p` real. Integer-only folds such as `Gamma[n + 2]/Gamma[n] -> n (1 + n)` fire only
  under an integer assumption.
- **Not a decision procedure for predicates.** `Simplify[x > 0, x > 1]`
  stays `x > 0`. Use `Refine` (or `Reduce`) to decide a relation under
  assumptions.
- **TimeConstraint.** A scalar `t` caps the whole call. `{tLoc, tTot}` is
  also accepted, with `tTot` as the whole-call cap. The default is
  `Infinity`.
- **Threading.** `Simplify` threads over lists, equations and logical
  connectives itself. Its only attribute is `Protected`. Inexact input is rationalised, simplified, and
  numericalised again.
- **No numeric surfaces.** This head is symbolic, with no NDArray or
  `Compile[]` path.
- See also: `FullSimplify`, `Refine`, `PossibleZeroQ`, `Together`, `Factor`,
  `TrigReduce`, `Assuming`.
