# HomogenizeCurve

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HomogenizeCurve[c, z]`**

gives the projective closure of the affine curve c, the AlgebraicCurve \[F, {x, y, z}\] with F(x, y, z) = z^d f(x/z, y/z), d the total degree of f. HomogenizeCurve\[f, {x, y}, z\] does the same for a polynomial f (validated as AlgebraicCurve\[f, {x, y}\] is). z must be a symbol different from x and y (::sym, ::var). The inverse is c\["AffineCurve"\], the chart z = 1. The same as c\["Homogenize", z\].

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= HomogenizeCurve[y^2 - x^3 - x, {x, y}, z]
Out[1]= AlgebraicCurve[-x^3 + y^2 z - x z^2, {x, y, z}]
```

### Applications (7)

The lemniscate of Bernoulli as a projective quartic in x, y, w

```mathematica
In[2]:= HomogenizeCurve[(x^2 + y^2)^2 - (x^2 - y^2), {x, y}, w]
Out[2]= AlgebraicCurve[-w^2 x^2 + x^4 + w^2 y^2 + 2 x^2 y^2 + y^4, {x, y, w}]
```

The input is first canonicalised, so the form has integer coefficients

```mathematica
In[3]:= HomogenizeCurve[y^2/2 - x^3 + 1/3, {x, y}, z]
Out[3]= AlgebraicCurve[-6 x^3 + 3 y^2 z + 2 z^3, {x, y, z}]
```

The Weierstrass cubic and its projective closure

```mathematica
In[4]:= c = AlgebraicCurve[y^2 - x^3 - x, {x, y}]; h = HomogenizeCurve[c, z]
Out[4]= AlgebraicCurve[-x^3 + y^2 z - x z^2, {x, y, z}]
```

The chart z = 1 inverts it, and the property form agrees

```mathematica
In[5]:= {h["AffineCurve"] === c, c["Homogenize", z] === h, h["ProjectiveQ"], h["Degree"]}
Out[5]= {True, True, True, 3}
```

A smooth affine curve can be singular at infinity: y z^4 = x^5 has a point of multiplicity 4 at (0 : 1 : 0)

```mathematica
In[6]:= AlgebraicCurveSingularities[HomogenizeCurve[y - x^5, {x, y}, z]]
Out[6]= {<|"Point" -> {0, 1, 0}, "Multiplicity" -> 4, "Delta" -> 6, "Branches" -> 1|>}
```

Invariants are those of the projective closure either way

```mathematica
In[7]:= {AlgebraicCurveGenus[h], AlgebraicCurveGenus[c]}
Out[7]= {1, 1}
```

On a projective curve, its chart z = 1 is homogenised again in the new variable

```mathematica
In[8]:= HomogenizeCurve[h, w]
Out[8]= AlgebraicCurve[-w^2 x - x^3 + w y^2, {x, y, w}]
```

## Implementation notes

**Algorithm.** `HomogenizeCurve` is the `"Homogenize"` property registered with a head, so the call goes through `builtin_ac_head` and `ac_curve_from_args`, which validates `f, {x, y}` exactly as the constructor does. `prop_homogenize` checks that the extra argument is a symbol (`::sym`) distinct from x and y (`::var`). `ac_bpoly_homogenize` then forms F(x, y, z) = z^d f(x/z, y/z), d the total degree, in the three-variable lexicographic `fmpz_mpoly` context `ac_mctx3`: each term c x^i y^j goes to c x^i y^j z^(d − i − j). `ac_mpoly3_to_expr` converts F back to an expression, and the result is evaluated as `AlgebraicCurve[F, {x, y, z}]`. It canonicalises, and caches, as a projective curve.

**Data structures.** The input is the cached affine `ac_bpoly_t` of the curve, dense in y with `fmpz_poly` coefficients, and the output passes through one `fmpz_mpoly` in three variables. Because the canonical f is already primitive, F is primitive too, and the constructor's irreducibility test on F succeeds without reporting anything.

**Complexity / limits.** Linear in the number of terms of f, plus the cost of canonicalising the projective result, which repeats the factorisation over Q for a curve not yet in the cache. A projective curve's record stores its chart z = 1, so applying `HomogenizeCurve` to a projective curve homogenises that chart again in the new variable, which amounts to renaming z. The inverse map is the `"AffineCurve"` property (`prop_affine_curve`), which re-wraps the stored chart.

- `Protected`. Corresponds to Maple's `algcurves[homogeneous]`. The inverse is
  `c["AffineCurve"]`.
- z must be a symbol different from x and y (`::var`).

**Attributes:** `Protected`.

## References

**See also:** [AlgebraicCurve](../../algebraic-curves/AlgebraicCurve/), [Protected](../../expression-information/Protected/)

- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123.
- Source: [`src/alg_curves/ac_object.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_object.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_object.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_object.c)

## Notes & additional examples

### Notes

- F(x, y, z) = z^d f(x/z, y/z), where d is the total degree of f. The result is
  a canonical `AlgebraicCurve[F, {x, y, z}]`, so the curve's invariants
  (genus, singular points at infinity, differentials) can be read from either
  object.
- `HomogenizeCurve[f, {x, y}, z]` validates f exactly as `AlgebraicCurve[f, {x, y}]`
  does, with the same messages (`::poly`, `::ydeg`, `::irred`). These are
  reported under the head `HomogenizeCurve`.
- z must be a symbol (`::sym`) different from x and y (`::var`).
- Given a projective curve, `HomogenizeCurve` does not complain. It takes the
  affine chart z = 1 and homogenises it in the new variable, so in effect it
  renames the third variable.
- `c["Homogenize", z]` is the same computation. The inverse is
  `c["AffineCurve"]`, with `c["AffinePolynomial"]` for the polynomial alone.
- Corresponds to Maple's `algcurves[homogeneous]`.
- Attributes: `Protected`.
- See also: `AlgebraicCurve`, `AlgebraicCurveSingularities`,
  `AlgebraicCurveIntersections`.
