# RiemannRochBasis

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RiemannRochBasis[c, D]`**

gives a basis of the Riemann-Roch space L(D) = {h : div(h) + D \>= 0} of the divisor D on the absolutely irreducible plane curve c, as a list of rational functions in x and y (defined modulo the curve equation). The curve c is an AlgebraicCurve object or the two arguments f, {x, y}; D is a CurveDivisor of c, or an Association (or list of rules) of rational smooth points -\> integer multiplicities in the form CurveDivisor accepts. A divisor of negative degree gives {}. Algorithm (Brill-Noether residue theorem): for the least degree m \>= d - 3 for which one exists, an adjoint form B of degree m, not divisible by f, vanishing on the positive part of D is chosen; then L(D) = {A/B : A adjoint of degree m with v\_P(A) \>= v\_P(B) - D(P) at every place P}, modulo multiples of f. The adjoint series of degree m \>= d - 3 is complete (Noether), which makes this exact. Every place of the intersection of the curve with B, and of the negative part of D, is reached through Duval's rational Puiseux branches over exact number fields; the conditions are exact rational linear equations solved in the monomial basis. When deg D \> 2g - 2 the dimension is checked against the Riemann-Roch theorem, deg D - g + 1 (::intern on a mismatch). The same as c\["RiemannRochBasis", D\] and D\["RiemannRochBasis"\]; D\["Dimension"\] gives the dimension.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Table[RiemannRochBasis[y^2 - x^3 - x, {x, y}, <|{0, 1, 0} -> k|>], {k, 0, 4}]
Out[1]= {{1}, {1}, {1, x}, {1, x, y}, {1, x, y, x^2}}

In[2]:= RiemannRochBasis[y^2 - x^5 - 1, {x, y}, <|{0, 1, 0} -> 5|>]
Out[2]= {1, x, y, x^2}
```

### Applications (10)

An elliptic curve, with origin O = (0 : 1 : 0)

```mathematica
In[3]:= e = AlgebraicCurve[y^2 - x^3 - 1, {x, y}];
```

Functions with a pole of order at most 3 at O that vanish at (2, 3): l = deg D - g + 1 = 2

```mathematica
In[4]:= RiemannRochBasis[e, <|{0, 1, 0} -> 3, {2, 3} -> -1|>]
Out[4]= {-2 + x, -3 + y}
```

A principal divisor: D = div(x), so L(D) is spanned by 1/x

```mathematica
In[5]:= RiemannRochBasis[e, <|{0, 1} -> 1, {0, -1} -> 1, {0, 1, 0} -> -2|>]
Out[5]= {1/x}
```

2 (-1, 0) - 2 O is principal because (-1, 0) is a 2-torsion point

```mathematica
In[6]:= RiemannRochBasis[e, <|{-1, 0} -> 2, {0, 1, 0} -> -2|>]
Out[6]= {1/(1 + x)}
```

Degree 0 but not principal: (2, 3) has order 6, not 2

```mathematica
In[7]:= RiemannRochBasis[e, <|{2, 3} -> 1, {2, -3} -> -1|>]
Out[7]= {}
```

The property form, with a CurveDivisor

```mathematica
In[8]:= e["RiemannRochBasis", CurveDivisor[e, <|{0, 1, 0} -> 2|>]]
Out[8]= {1, x}
```

Large multiplicities stay cheap: l(40 O) = 40

```mathematica
In[9]:= Length[RiemannRochBasis[e, <|{0, 1, 0} -> 40|>]]
Out[9]= 40
```

The Klein quartic at its flex (0, 0): gaps 1, 2, 4, so it is a Weierstrass point

```mathematica
In[10]:= Table[Length[RiemannRochBasis[x^3 y + y^3 + x, {x, y}, <|{0, 0} -> k|>]], {k, 0, 8}]
Out[10]= {1, 1, 1, 2, 2, 3, 4, 5, 6}
```

At the hyperflex (1, 0), 4 P is a canonical divisor: l = g = 3

```mathematica
In[11]:= RiemannRochBasis[x^4 + y^4 - 1, {x, y}, <|{1, 0} -> 4|>]
Out[11]= {1/(-1 + x), x/(-1 + x), y/(-1 + x)}
```

At the cusp, x = t^2 and y = t^3: the basis has poles t^-2 and t^-1

```mathematica
In[12]:= RiemannRochBasis[y^2 - x^3, {x, y}, <|{0, 0} -> 2|>]
Out[12]= {1/x, y/x^2, 1}
```

## Implementation notes

**Algorithm.** The Brill–Noether residue theorem (as in Haché's algorithm and Singular's `brnoeth`), not Hess's ideal-theoretic method. `prop_rr` accepts a `CurveDivisor` of the same curve (`::curve` otherwise) or an Association of places, parsed by `places_parse` with the same validation as `CurveDivisor`. `rr_basis` reads the genus (absolute irreducibility is required) and returns `{}` at once for deg D < 0. Otherwise, for m = d − 3, d − 2, … (up to d + deg D⁺ + 8), it tries:

1. Denominator. Collect the adjoint conditions of degree m (`ac_adjoint_conditions`, the conductor conditions at every singular point, shared with `HolomorphicDifferentials`). Add, for each place P with D(P) > 0, vanishing to order D(P) along its branch (`rr_place_rows`, which at a unibranch singular place adds the conductor exponent v_T(G_v) − (e − 1)). Take the nullspace. `quotient_columns` discards the multiples f·x^a y^b and picks the first remaining solution as B, an adjoint form of degree m, not divisible by f, with div(B) ≥ D⁺.
2. Numerators. `ac_common_branches` enumerates every Duval branch of the curve at every point of C ∩ B, affine and at infinity. At each, `rr_common_branch` imposes v_T(A) ≥ v_T(B) − D(P). Places of D⁻ where B does not vanish get the condition v(A) ≥ −D(P) through `rr_place_rows`. All conditions are exact rational rows ([F : Q] rows per number-field equation).
3. Quotient. The solutions A are reduced modulo the forms f·x^a y^b of degree ≤ m (`quotient_columns`, one incremental exact semi-echelon basis `QEchelon`). Each surviving A gives `Cancel[A/B]`.
4. Certificate. If deg D > 2g − 2, the dimension must be deg D − g + 1 (Riemann–Roch), or the call gives `::intern`.

The adjoint series of degree m ≥ d − 3 is complete (Noether's theorem), so L(D) = {A/B} modulo f is exact at the first m where a suitable B exists.

**Data structures.** Monomials of degree ≤ m in graded order (`mi`, `mj`, with `mono_index` giving the position of x^i y^j). Conditions accumulate in an `AcQRows` dense rational matrix, and nullspaces come back as `fmpq_mat`. B is stored in all three charts (`Baff`, `BY`, `BX`, via `ac_charts_at_infinity_deg`) so it can be evaluated along branches at infinity. The quotient by f uses `QEchelon`, rows with a unit pivot, grown one vector at a time.

**Complexity / limits.** The linear algebra has (m + 1)(m + 2)/2 unknowns, with m ≈ d + deg D⁺. The incremental echelon replaced a full RREF per candidate, which took l(60P) on an elliptic curve from 7.5 s to 0.1 s. Branch expansions over C ∩ B run over the residue fields of those intersection points, which can be large when B is generic. Supported places are rational points that carry one place, smooth or unibranch singular. When deg D ≤ 2g − 2 the dimension is not checked against a formula (it depends on the points, as for Weierstrass gaps), and correctness rests on the exactness of the construction. `::fail` means no suitable B turned up in the degree search or a local computation failed.

- `Protected`.
- Algorithm: the Brill–Noether residue theorem.
  - B is an adjoint of degree m ≥ d − 3 that vanishes on D⁺.
  - Then L(D) = {A/B : A adjoint of degree m, v_P(A) ≥ v_P(B) − D(P) at
    every place}, modulo multiples of f. The adjoint series is complete, by
    Noether's theorem.
- Checked against Riemann–Roch, ℓ(D) = deg D − g + 1, whenever
  deg D > 2g − 2.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- W. Fulton, Algebraic Curves: An Introduction to Algebraic Geometry, W. A. Benjamin 1969 (reprinted 2008), ch. 8 (divisors, the Brill-Noether residue theorem, Riemann-Roch).
- J. Böhm, W. Decker, S. Laplagne, G. Pfister, Local to global algorithms for the Gorenstein adjoint ideal of a curve, arXiv:1505.05040.
- M. van Hoeij, Rational parametrizations of algebraic curves using a canonical divisor, J. Symbolic Comput. 23 (1997) 209-227.
- D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154.
- Source: [`src/alg_curves/ac_divisor.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_divisor.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)

## Notes & additional examples

### Notes

- L(D) = {h ∈ K(C) : div(h) + D ≥ 0} ∪ {0}. The basis is a list of rational
  functions in x and y, defined modulo the curve equation. For D = Σ m_P P a
  function in L(D) may have a pole of order at most m_P at P where m_P > 0,
  and must vanish to order at least −m_P where m_P < 0.
- D is a `CurveDivisor` of the same curve (`::curve` otherwise) or an
  Association or list of rules in the form `CurveDivisor` accepts, with the
  same messages (`::place`, `::pt`, `::notpt`, `::sing`). A divisor of
  negative degree gives `{}` at once.
- Algorithm: the Brill–Noether residue theorem. For the least degree
  m ≥ d − 3 at which one exists, choose an adjoint form B of degree m, not
  divisible by f, that vanishes on the positive part of D. Then
  L(D) = {A/B : A adjoint of degree m, v_P(A) ≥ v_P(B) − D(P) at every place P},
  modulo multiples of f. Noether's theorem (the adjoint series of degree
  m ≥ d − 3 is complete) makes this exact.
- Certificate: when deg D > 2g − 2 the dimension must be deg D − g + 1
  (Riemann–Roch), or the call gives `::intern`. Below that bound, ℓ(D)
  depends on the points (the Weierstrass gap example above). The certificate
  does not apply there, and the answer rests on the exactness of the
  construction.
- The curve must be absolutely irreducible, since the genus is needed.
  `::fail` means the construction could not complete, for example when no
  suitable adjoint B turned up within the degree search.
- The same as `c["RiemannRochBasis", D]` and `D["RiemannRochBasis"]`.
  `D["Dimension"]` gives ℓ(D).
- Attributes: `Protected`.
- See also: `CurveDivisor`, `HolomorphicDifferentials`, `AlgebraicCurveGenus`,
  `AlgebraicCurveIntersections`.
