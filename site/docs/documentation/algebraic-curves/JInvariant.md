# JInvariant

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JInvariant[c]`**

gives the j-invariant of the genus-1 plane curve c, a rational number. The curve c is an AlgebraicCurve object or the two arguments f, {x, y}. For a curve y^2 = q(x) with q of degree 3 or 4 the classical invariants are used, j = 6912 I^3/(4 I^3 - J^2) with I = 12ae - 3bd + c^2 and J = 72ace + 9bcd - 27ad^2 - 27eb^2 - 2c^3 for q = a x^4 + b x^3 + c x^2 + d x + e, so no rational point is needed. No rational point is needed either for (i) a curve of degree 2 in y (or in x), a y^2 + b y + c: completing the square gives w^2 = b^2 - 4 a c, whose squarefree part is a cubic or quartic with the same j (x^2 y^2 - x^2 - y^2 - 3 = 0 has no rational point and j = 2048/3); (ii) a plane cubic: the Aronhold invariants s, t of F = z^3 f(x/z, y/z) from the Hessian pencil -- with H = Hess(F), the l^2 m coefficient of Hess(l F + m H) is s F and the l m^2 coefficient is t F - s H -- and j = 1728 \* 4 a^3/(4 a^3 + 27 b^2) with a = -s/576, b = t/41472 (Selmer's 3 x^3 + 4 y^3 + 5 = 0 has no rational point and j = 0). Otherwise the curve is brought to v^2 = u^3 + A u + B by WeierstrassForm (option "Point" as there) and j = 1728 \* 4 A^3/(4 A^3 + 27 B^2); without a rational place this gives ::norat. Genus other than 1 gives ::genus. Corresponds to Maple's algcurves\[j\_invariant\]. The same as c\["JInvariant"\].

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= JInvariant[y^2 + y - x^3 + x, {x, y}]
Out[1]= 110592/37
```

Selmer: no rational point

```mathematica
In[2]:= JInvariant[3 x^3 + 4 y^3 + 5, {x, y}]
Out[2]= 0
```

```mathematica
In[3]:= JInvariant[x^2 y^2 - x^2 - y^2 - 3, {x, y}]
Out[3]= 2048/3
```

### Applications (8)

The two special values: j = 1728 (automorphism group Z/4) and j = 0 (Z/6)

```mathematica
In[4]:= {JInvariant[y^2 - x^3 + x, {x, y}], JInvariant[y^2 - x^3 - 1, {x, y}]}
Out[4]= {1728, 0}
```

A curve y^2 = quartic: the classical invariants I, J, with no rational point needed

```mathematica
In[5]:= JInvariant[y^2 - x^4 + x^2 - 2, {x, y}]
Out[5]= 125000/49
```

A projective cubic of the Hesse pencil, through the Aronhold invariants

```mathematica
In[6]:= JInvariant[AlgebraicCurve[x^3 + y^3 + z^3 - 5 x y z, {x, y, z}]]
Out[6]= 4956477625/941192
```

The Hesse-pencil formula for x^3 + y^3 + z^3 = 3 m x y z agrees

```mathematica
In[7]:= With[{m = 5/3}, 27 m^3 (m^3 + 8)^3/(m^3 - 1)^3]
Out[7]= 4956477625/941192
```

A quintic of degree 2 in x: the discriminant 1 + 4 y^3 is a cubic with j = 0

```mathematica
In[8]:= JInvariant[x^2 y^3 - x - 1, {x, y}]
Out[8]= 0
```

The Aronhold route agrees with the Weierstrass model

```mathematica
In[9]:= f = x^3 + y^3 + 2 x y - 1; JInvariant[Subtract @@ First[WeierstrassForm[f, {x, y}, {u, v}]], {u, v}] == JInvariant[f, {x, y}]
Out[9]= True
```

An analytic check: j(τ) from theta constants at the curve's own period ratio reproduces the exact value to 30 digits

```mathematica
In[10]:= c = AlgebraicCurve[y^2 + y - x^3 + x, {x, y}]; tau = c["RiemannMatrix", WorkingPrecision -> 30][[1, 1]]; q = Exp[Pi I tau]; {N[c["JInvariant"], 30], 32 (EllipticTheta[2, 0, q]^8 + EllipticTheta[3, 0, q]^8 + EllipticTheta[4, 0, q]^8)^3/(EllipticTheta[2, 0, q] EllipticTheta[3, 0, q] EllipticTheta[4, 0, q])^8}
Out[10]= {2988.97297297297297297297297297, 2988.97297297297297297297297297}
```

Genus 2: ::genus

```mathematica
In[11]:= JInvariant[y^2 - x^5 - 1, {x, y}]
Out[11]= JInvariant[-1 - x^5 + y^2, {x, y}]
```

## Implementation notes

**Algorithm.** `prop_jinvariant` requires geometric genus 1 (`::genus` otherwise) and tries four routes in order. Only the last one needs a rational point.

1. **y² = q(x) with deg q ≤ 4.** This route reads the `ac_bpoly_t` shape directly. For q = ax⁴ + bx³ + cx² + dx + e, it computes the classical invariants of the binary quartic, I = 12ae − 3bd + c² and J = 72ace + 9bcd − 27ad² − 27eb² − 2c³. Then j = 6912 I³/(4I³ − J²). A cubic q is treated as a quartic with a = 0.
2. **Degree 2 in y (or, on a second pass, in x).** The curve is a(x)y² + b(x)y + c(x). Completing the square gives w² = b² − 4ac. Squares are removed from its factorisation, and if the squarefree part s(x) is a cubic or quartic, then j is the I/J formula applied to s. Over the algebraic closure, a twist by a constant does not change j.
3. **Plane cubics** (total degree 3). These use the Aronhold invariants from the Hessian pencil. With F the homogenised cubic and H = Hess(F), the λ²μ-coefficient of Hess(λF + μH) is sF and the λμ²-coefficient is tF − sH. Here s is read off by `Together` and t by `SolveAlways`. On y²z = x³ + axz² + bz³ these are s = −576a and t = 41472b, so j = 1728·4a³/(4a³ + 27b²) with a = −s/576 and b = t/41472. The ratio is projectively invariant.
4. **Otherwise**, `weierstrass` (the engine behind `WeierstrassForm`) produces v² = u³ + Au + B at a rational place, and j = 1728·4A³/(4A³ + 27B²). Without a rational place the result is `::norat`.

A route's answer is accepted only if it is an exact rational number (`is_rational_expr`). If not, the next route is tried.

**Data structures.** The routes read the coefficients from the curve's `ac_bpoly_t` (`fmpz_poly` coefficients in x). The invariant formulas are evaluated as exact `Expr` arithmetic (`CoefficientList`, `FactorList`, `Det` of the Hessians). The result is a rational number.

**Complexity / limits.** Routes 1 to 3 cost one factorisation, or two 3 × 3 symbolic determinants, so they are effectively instant, and they need no rational point. Selmer's cubic 3x³ + 4y³ + 5 = 0 gives j = 0 without one. Route 4 costs a `WeierstrassForm` and is the only route that can fail for lack of a rational place. The answer is j of the Jacobian, an invariant of the curve over Q̄. It does not distinguish twists, and it says nothing about whether the curve has a rational point.

- `Protected`. Correspond to Maple's `algcurves[Weierstrassform]` and
  `algcurves[j_invariant]`.
- The Weierstrass form is built as follows:
  - u ∈ L(2P) and v ∈ L(3P);
  - the single linear relation among 1, u, v, u², uv, u³, v² in L(6P) is
    read off exact Laurent coefficients at P;
  - the long form is then made monic and short;
  - the inverse map comes from a Laurent linear system.
- Both maps are verified on the curve.
- `JInvariant` needs no rational point in three cases:
  - y² = quartic: the classical I and J invariants;
  - any curve of degree 2 in y (or in x), a y² + b y + c: the squarefree part of
    b² − 4ac is a cubic or quartic with the same j;
  - a plane cubic: the Aronhold invariants s, t from the Hessian pencil (with
    H = Hess(F), Hess(λF + μH) has λ²μ-coefficient s F and λμ²-coefficient
    t F − s H), and j = 1728·4a³/(4a³ + 27b²) with a = −s/576, b = t/41472.

  Otherwise it goes through `WeierstrassForm`, which needs a rational place.

**Attributes:** `Protected`.

## References

**See also:** [WeierstrassForm](../../algebraic-curves/WeierstrassForm/), [Protected](../../expression-information/Protected/)

- M. van Hoeij, An algorithm for computing the Weierstrass normal form, Proc. ISSAC '95, 90-95.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package algcurves, in Computational Approach to Riemann Surfaces, LNM 2013, Springer (2011) 67-123.
- Source: [`src/alg_curves/ac_forms.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_forms.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)

## Notes & additional examples

### Notes

- `JInvariant[c]` is the exact rational j-invariant of a genus-1 curve, which is
  the j of its Jacobian. Two curves have the same j exactly when they are
  isomorphic over the algebraic closure. Twists, and whether the curve has a
  rational point, are not visible in j.
- No rational point is needed for y² = (cubic or quartic) (classical I, J), for
  any curve of degree 2 in y or in x (discriminant model), or for any plane cubic
  (Aronhold invariants s, t). Every other curve goes through `WeierstrassForm`,
  and accepts that function's `"Point" -> {x0, y0}` option. Without a rational
  place it gives `::norat`.
- The formulas are j = 6912 I³/(4I³ − J²) for a binary quartic, and
  j = 1728·4A³/(4A³ + 27B²) for v² = u³ + Au + B.
- Analytic counterpart: with τ the 1 × 1 matrix `c["RiemannMatrix"]`,
  j = 32(θ₂⁸ + θ₃⁸ + θ₄⁸)³/(θ₂θ₃θ₄)⁸ at the nome q = e^{iπτ}. This identity is how
  the period computation is checked.
- Attributes: `Protected`. Same as `c["JInvariant"]`. Corresponds to Maple's
  `algcurves[j_invariant]`.
- See also: `WeierstrassForm`, `PeriodMatrix`, `AlgebraicCurveGenus`,
  `EllipticTheta`, `WeierstrassInvariants`.
