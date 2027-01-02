# AlgebraicCurveGenus

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AlgebraicCurveGenus[c]`**

gives the geometric genus of the absolutely irreducible plane curve c: the genus of its normalisation, the compact Riemann surface of the function field Q(x)\[y\]/(f). The curve c is an AlgebraicCurve\[f, {x, y}\] (affine) or AlgebraicCurve\[F, {x, y, z}\] (projective) object; equivalently the curve may be given as the two arguments f, {x, y} (or F, {x, y, z}), where f is a polynomial with rational coefficients, irreducible over the rationals and of positive degree in y. The curve must be irreducible over the algebraic closure (c\["AbsolutelyIrreducibleQ"\]); otherwise ::absirr is issued and the call stays unevaluated. Option Method: Automatic (default) computes the genus by both independent methods below and returns it only if they agree (an internal inconsistency gives ::intern and no answer); "RiemannHurwitz" uses the ramification of the projection (x, y) -\> x only, 2g - 2 = -2n + sum over all places over P^1 of (e - 1), n the degree in y; "Plucker" uses the singularities only, g = (d - 1)(d - 2)/2 - sum of delta invariants, d the total degree. Each method is also the head AlgebraicCurveGenus\`RiemannHurwitz / AlgebraicCurveGenus\`Plucker. A simple branch point (a factor dividing the discriminant exactly once) is recognised without any number-field computation. The same as c\["Genus"\]; c\["GenusCertificate"\] returns both values.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

Klein quartic

```mathematica
In[1]:= AlgebraicCurveGenus[x^3 y + y^3 + x, {x, y}]
Out[1]= 3
```

### Options (1)

```mathematica
In[2]:= AlgebraicCurveGenus[(y^2 - x^3)^2 - x^7, {x, y}, Method -> "Plucker"]
Out[2]= 0
```

### Applications (10)

A hyperelliptic curve of genus 2

```mathematica
In[3]:= AlgebraicCurveGenus[y^2 - x^5 - 1, {x, y}]
Out[3]= 2
```

Y^2 = x^n + 1 has genus Floor[(n - 1)/2]

```mathematica
In[4]:= Table[AlgebraicCurveGenus[y^2 - x^n - 1, {x, y}], {n, 1, 10}]
Out[4]= {0, 0, 1, 1, 2, 2, 3, 3, 4, 4}
```

Smooth Fermat curves: (n - 1)(n - 2)/2

```mathematica
In[5]:= Table[AlgebraicCurveGenus[x^n + y^n - 1, {x, y}], {n, 2, 8}]
Out[5]= {0, 1, 3, 6, 10, 15, 21}
```

The four-leaved rose: a sextic whose singularities absorb all ten double points

```mathematica
In[6]:= AlgebraicCurveGenus[(x^2 + y^2)^3 - 4 x^2 y^2, {x, y}]
Out[6]= 0
```

A projective curve

```mathematica
In[7]:= AlgebraicCurveGenus[x^4 + y^4 - z^4, {x, y, z}]
Out[7]= 3
```

Ramification of (x, y) -> x only

```mathematica
In[8]:= AlgebraicCurveGenus`RiemannHurwitz[y^3 + 2 x^3 y - x^7, {x, y}]
Out[8]= 2
```

Delta invariants only: 15 - 13

```mathematica
In[9]:= AlgebraicCurveGenus`Plucker[y^3 + 2 x^3 y - x^7, {x, y}]
Out[9]= 2
```

A superelliptic curve, (5 - 1)(4 - 1)/2 = 6

```mathematica
In[10]:= AlgebraicCurveGenus[y^5 - x^4 - 1, {x, y}, Method -> "RiemannHurwitz"]
Out[10]= 6
```

Both methods side by side

```mathematica
In[11]:= AlgebraicCurve[y^3 + 2 x^3 y - x^7, {x, y}]["GenusCertificate"]
Out[11]= <|"RiemannHurwitz" -> 2, "Plucker" -> 2|>
```

Two conjugate lines have no single genus: ::absirr

```mathematica
In[12]:= Check[AlgebraicCurveGenus[x^2 + y^2, {x, y}], "not absolutely irreducible"]
Out[12]= "not absolutely irreducible"
```

## Implementation notes

**Algorithm.** Two independent methods, both built on the exact Newton–Puiseux engine (`ac_local.c`). `prop_genus`, for `Method -> Automatic`, runs both and returns the genus only when they agree. A disagreement is `::intern`. Each method first calls `require_abs_irred`, which reads the `"AbsolutelyIrreducibleQ"` property, and stops with `::absirr` if it is not `True`.

- `genus_riemann_hurwitz` (``AlgebraicCurveGenus`RiemannHurwitz``, `prop_genus_rh`) calls `curve_walk` with only ramification requested. For each irreducible factor p of D(x) = disc_y(f)·lc_y(f), `fibre_walk` analyses the finite multiple roots of f(α, y) and, when at least two roots escape (deg f(α, y) ≤ n − 2), the fibre at y = ∞ (`ac_loc_from_bpoly_inf`: v^n f(α, 1/v)). The local ramification Σ(e − 1) counts deg p times. A factor dividing the discriminant once and not lc_y(f) is a simple branch point and adds deg p with no field arithmetic. The fibre over x = ∞ is the same walk applied to x^dx f(1/x, y) at x = 0. Then g = R/2 − n + 1, from 2g − 2 = −2n + R.
- `genus_plucker` (``AlgebraicCurveGenus`Plucker``, `prop_genus_plucker`) calls `curve_walk` with only singular points requested: the affine ones, plus those on the line at infinity found in the charts F(t, 1, z) and F(1, y, z). It takes g = (d − 1)(d − 2)/2 − Σ deg p · deg r · δ over the singular classes (see `AlgebraicCurveSingularities`).

The method heads are registered with `ac_register_method`, so `Method -> "RiemannHurwitz"`, the head ``AlgebraicCurveGenus`RiemannHurwitz`` and `c["Genus", Method -> "RiemannHurwitz"]` all reach the same function. `"GenusCertificate"` (`prop_genus_routes`) returns both values without comparing them.

**Data structures.** One `AcWalk` per run, holding the accumulated ramification, n = deg_y f, the total degree d and the list of singular classes. Number fields are `AcNF` objects (FLINT `gr` over `nf`), with towers collapsed to one simple field by `ac_nf_extend`. Only the `Automatic` value is cached, in `AC_SLOT_GENUS`.

**Complexity / limits.** For a generic curve almost every factor of the discriminant is simple, and the genus costs one discriminant and one factorisation over Q. A smooth sextic takes under 1 ms. Singular fibres cost a Newton–Puiseux recursion over their residue fields. On the benchmark curves y² = x¹⁰¹ + 1 and y⁵⁰ = x⁴⁹ + 1, the dominant cost was once the absolute-irreducibility test. That test now uses a smooth or unibranch rational point as a certificate when one exists (59 ms for y² = x¹⁰¹ + 1). The two methods share only the local engine and the discriminant factorisation, so a bug in the δ bookkeeping or in the ramification count shows up as a disagreement. The result is the geometric genus. Curves that are not absolutely irreducible give `::absirr`, and coefficients must be rational.

- `Protected`. Corresponds to Maple's `algcurves[genus]`.
- `Method`:

  | Setting | What it computes |
  |---|---|
  | `Automatic` (default) | both methods; the genus is returned only if they agree, otherwise `::intern` |
  | `"RiemannHurwitz"` | 2g − 2 = −2n + Σ(e − 1) over every place above P¹ₓ, including x = ∞ and y = ∞ |
  | `"Plucker"` | g = (d − 1)(d − 2)/2 − Σ δ_P over the singular points |

  Each setting is also a head: ``AlgebraicCurveGenus`RiemannHurwitz``,
  ``AlgebraicCurveGenus`Plucker``.
- A factor of the discriminant that occurs exactly once (and does not divide
  lc_y) is a simple branch point and is counted without any number-field
  arithmetic. A smooth sextic takes under 1 ms.
- A curve that is not absolutely irreducible gives `::absirr` and stays
  unevaluated.
- `c["GenusCertificate"]` returns both values as
  `<|"RiemannHurwitz" -> g1, "Plucker" -> g2|>`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Method](../../expression-information/Method/), [Automatic](../../expression-information/Automatic/)

- D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123.
- Source: [`src/alg_curves/ac_singular.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_singular.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)
- Tests: [`tests/test_alg_curves_object.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_object.c)
- Tests: [`tests/test_trager_general_curve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_trager_general_curve.c)

## Notes & additional examples

### Notes

- The geometric genus: the genus of the normalisation, which is the compact
  Riemann surface of the function field Q(x)[y]/(f). It is not the arithmetic
  genus (d − 1)(d − 2)/2 of the plane model.
- `Method`:
  - `Automatic` (the default) runs both methods below and returns the genus
    only if they agree. A disagreement gives `::intern` and no answer.
  - `"RiemannHurwitz"` (also the head ``AlgebraicCurveGenus`RiemannHurwitz``):
    2g − 2 = −2n + Σ_P (e_P − 1) for the projection (x, y) ↦ x of degree
    n = deg_y f. The sum runs over every place over every point of the
    projective x-line: the roots of disc_y(f)·lc_y(f), the fibre at y = ∞ in
    each of them, and x = ∞. It never looks at the singular points.
  - `"Plucker"` (also the head ``AlgebraicCurveGenus`Plucker``):
    g = (d − 1)(d − 2)/2 − Σ_P δ_P over the singular points of the projective
    closure, d the total degree. It never looks at the ramification over x = ∞.
- The two methods share the Newton–Puiseux engine but use disjoint data, so
  their agreement is a real check. A factor of the discriminant that divides it
  exactly once, and does not divide lc_y(f), is a simple branch point. It is
  counted without any number-field arithmetic.
- The curve must be irreducible over the algebraic closure. Otherwise the call
  gives `::absirr` and stays unevaluated. An unknown `Method` gives `::method`.
  A `Method` option passed to a method head is ignored.
- The same as `c["Genus"]`. The value is cached on the curve.
  `c["GenusCertificate"]` returns `<|"RiemannHurwitz" -> g1, "Plucker" -> g2|>`.
  Corresponds to Maple's `algcurves[genus]`.
- Attributes: `Protected`, for the head and both method heads.
- See also: `AlgebraicCurveSingularities`, `HolomorphicDifferentials`,
  `PuiseuxSeries`, `RiemannRochBasis`.
