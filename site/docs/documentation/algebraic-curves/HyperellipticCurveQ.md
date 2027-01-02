# HyperellipticCurveQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HyperellipticCurveQ[c]`**

gives True if the plane curve c is hyperelliptic -- of genus g \>= 2 with a map of degree 2 to the projective line -- and False otherwise (in particular for genus 0 and 1). The curve c is an AlgebraicCurve object or the two arguments f, {x, y}, absolutely irreducible. Every genus-2 curve is hyperelliptic. For g \>= 3 the test is Noether's theorem: the products w\_i w\_j of a basis of the holomorphic differentials span a space of dimension 3g - 3 on a non-hyperelliptic curve and 2g - 1 on a hyperelliptic one; the products of the adjoint polynomials are compared exactly, modulo multiples of f. Corresponds to Maple's algcurves\[is\_hyperelliptic\]. The same as c\["HyperellipticQ"\].

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= HyperellipticForm[3 y^2 - 12 x^6 - 1, {x, y}, {u, v}]
Out[1]= {v^2 == 3 + 36 u^6, {u -> x, v -> 3 y}}
```

### Applications (7)

A curve already in hyperelliptic form, genus 3

```mathematica
In[2]:= HyperellipticCurveQ[y^2 - x^7 - 1, {x, y}]
Out[2]= True
```

A smooth plane quartic is its own canonical model, so it is never hyperelliptic

```mathematica
In[3]:= HyperellipticCurveQ[x^4 + y^4 - 1, {x, y}]
Out[3]= False
```

A hidden hyperelliptic curve of genus 3, not quadratic in either variable

```mathematica
In[4]:= HyperellipticCurveQ[(x^2 + y^2 - 1)^2 - x^7, {x, y}]
Out[4]= True
```

Genus 1 is excluded by definition, genus 2 is always True, a trigonal genus-4 curve is False

```mathematica
In[5]:= Table[{AlgebraicCurveGenus[f, {x, y}], HyperellipticCurveQ[f, {x, y}]}, {f, {y^2 - x^3 - x, x^4 + y^3 + x y, y^3 - x^5 + x, y^2 - x^8 - 1}}]
Out[5]= {{1, False}, {2, True}, {4, False}, {3, True}}
```

The Klein quartic; note the property name

```mathematica
In[6]:= AlgebraicCurve[x^3 y + y^3 + x, {x, y}]["HyperellipticQ"]
Out[6]= False
```

The 36 even theta characteristics of genus 3

```mathematica
In[7]:= ev = Select[Tuples[{0, 1/2}, {2, 3}], EvenQ[4 #[[1]] . #[[2]]] &]; Length[ev]
Out[7]= 36
```

An analytic cross-check: a hyperelliptic genus-3 curve has exactly one vanishing even theta constant, a non-hyperelliptic one has none

```mathematica
In[8]:= Table[Count[ev, ch_ /; Abs[SiegelTheta[ch, AlgebraicCurve[f, {x, y}]["RiemannMatrix"], {0., 0., 0.}]] < 10^-8], {f, {y^2 - x^8 + 1, x^3 y + y^3 + x}}]
Out[8]= {1, 0}
```

## Implementation notes

**Algorithm.** `prop_hyperelliptic_q` reads the geometric genus g. It returns `False` for g ≤ 1, since by definition hyperelliptic means g ≥ 2, and `True` for g = 2, since every genus-2 curve has a canonical map of degree 2. For g ≥ 3 the test is Noether's theorem on the canonical ring: the quadrics in the holomorphic differentials, the products ω_iω_j, span a space of dimension 3g − 3 on a non-hyperelliptic curve and 2g − 1 on a hyperelliptic one. The differentials come from `HolomorphicDifferentials` (Brill–Noether adjoints P_k with ω_k = P_k dx/f_y). Their numerators are the adjoint polynomials P_k of degree ≤ d − 3. On the curve, the products P_iP_j are compared modulo multiples of f, because a product of adjoints vanishing on C is zero as a section. `product_rank` writes the products and the multiples m·f (m a monomial, deg m ≤ 2(d − 3) − d) as rows of a rational coefficient matrix over the monomials of degree ≤ 2(d − 3). It row-reduces the full stack and subtracts the rank of the f-multiples alone. The answer is `True` if the rank equals 2g − 1 and `False` if it equals 3g − 3. Any other rank is an internal inconsistency (`::intern`).

**Data structures.** The adjoints are converted to `fmpz_mpoly` in the 2-variable context `ac_mctx2()` and multiplied there. The rank computation is an `fmpq_mat_rref` on a dense matrix with g(g + 1)/2 + #(multiples of f) rows and (m + 1)(m + 2)/2 columns, where m = 2(d − 3). Monomials are indexed by `MONO_IDX`.

**Complexity / limits.** The cost is the holomorphic differentials (cached per curve) plus one exact rref of about g²/2 rows by (d − 2)² columns. It runs in milliseconds for the curves in the test corpus, genus up to about 10. The test is exact and needs no point or numerics. It certifies, but does not construct. `HyperellipticForm` builds the degree-2 map. The curve must be absolutely irreducible, since the genus is defined only then.

- `Protected`. Correspond to Maple's `algcurves[is_hyperelliptic]`.
- The test is Noether's theorem: the products of the holomorphic
  differentials span 2g − 1 dimensions on a hyperelliptic curve and 3g − 3
  otherwise. Genus 2 is always hyperelliptic.
- u is a ratio of two differentials, a function of degree 2. A coordinate of
  degree 2 over Q(u) then gives v from its discriminant, with the square
  parts (the constant included) removed.

**Attributes:** `Protected`.

## References

**See also:** [HyperellipticForm](../../algebraic-curves/HyperellipticForm/), [True](../../control-flow/True/), [Protected](../../expression-information/Protected/)

- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package algcurves, in Computational Approach to Riemann Surfaces, LNM 2013, Springer (2011) 67-123.
- M. van Hoeij, Rational parametrizations of algebraic curves using a canonical divisor, J. Symbolic Comput. 23 (1997) 209-227.
- J. Böhm, W. Decker, S. Laplagne, G. Pfister, Local to global algorithms for the Gorenstein adjoint ideal of a curve, arXiv:1505.05040.
- Source: [`src/alg_curves/ac_forms.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_forms.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)

## Notes & additional examples

### Notes

- Hyperelliptic means genus g ≥ 2 together with a map of degree 2 to the
  projective line. The answer is `False` for g = 0 and g = 1, and `True` for every
  genus-2 curve.
- For g ≥ 3 the test is exact, by Noether's theorem: the products ω_iω_j of the
  holomorphic differentials span 2g − 1 dimensions if the curve is hyperelliptic
  and 3g − 3 otherwise. The adjoint numerators are compared modulo f. No
  numerics or rational points are involved.
- A smooth plane quartic (genus 3) is canonically embedded and is never
  hyperelliptic. Hyperelliptic genus-3 plane models are therefore singular.
- The analytic cross-check in the examples is the theta-characteristic criterion.
  For genus 3 the curve is hyperelliptic exactly when one of the 36 even theta
  constants θ[a, b](Ω, 0) vanishes.
- Attributes: `Protected`. Same as `c["HyperellipticQ"]` (the property name has no
  `Curve`). Corresponds to Maple's `algcurves[is_hyperelliptic]`.
- See also: `HyperellipticForm`, `HolomorphicDifferentials`,
  `AlgebraicCurveGenus`, `SiegelTheta`.
