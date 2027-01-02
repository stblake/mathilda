# AlgebraicCurve

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AlgebraicCurve[f, {x, y}]`**

represents the affine plane algebraic curve f(x, y) = 0; AlgebraicCurve\[F, {x, y, z}\] represents the projective plane curve F(x, y, z) = 0, F homogeneous. f (or F) must be a polynomial with rational coefficients in exactly the listed symbols (::poly; ::hom for an inhomogeneous F), of positive degree in y, the second variable, since invariants are computed through the projection (x, y) -\> x (::ydeg), and irreducible over the rationals (::irred, which names the factorisation); an invalid specification stays unevaluated after its message. A valid curve evaluates to a canonical normal form: denominators and integer content cleared, and the coefficient of the highest power of y (within it, of x) positive. Irreducibility over the algebraic closure is not required here; it is the property "AbsolutelyIrreducibleQ", and the invariants that need it check it. Properties are read with c\["name", args...\]: "Polynomial", "Variables", "Degree" (total degree of the projective closure), "ProjectiveQ", "AffinePolynomial" (F(x, y, 1) for a projective curve), "AffineCurve", "AbsolutelyIrreducibleQ", "Homogenize" (with a variable z), "Singularities", "Genus", "GenusCertificate" (both genus methods), "NewtonPolygon" (with {x, x0}), "PuiseuxSeries" (with {x, x0, n}); c\["Properties"\] lists them all. A property that has its own head (Genus -\> AlgebraicCurveGenus, ...) accepts the same arguments and options, including Method -\> name. Unknown properties give ::nomthd, wrong argument counts ::pargs. Computed invariants are cached per curve.

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= c = AlgebraicCurve[2 y^2 - 2 x^3 - 2 x, {x, y}]
Out[1]= AlgebraicCurve[-x - x^3 + y^2, {x, y}]

In[2]:= {c["Degree"], c["AbsolutelyIrreducibleQ"]}
Out[2]= {3, True}

In[3]:= AlgebraicCurve[x^2 - 2 y^2, {x, y}]["AbsolutelyIrreducibleQ"]
Out[3]= False
```

### Applications (10)

Denominators and integer content are cleared, and the leading y-coefficient is made positive

```mathematica
In[4]:= c = AlgebraicCurve[x^3/2 + y^2/3 - x y/6 - 1/2, {x, y}]
Out[4]= AlgebraicCurve[-3 + 3 x^3 - x y + 2 y^2, {x, y}]
```

Every property the object answers; most of them are also top-level heads

```mathematica
In[5]:= c["Properties"]
Out[5]= {"AbelMap", "AbsolutelyIrreducibleQ", "AdjointPolynomials", "AffineCurve", "AffinePolynomial", "Degree", "Genus", "GenusCertificate", "HolomorphicDifferentials", "Homogenize", "HomologyBasis", "HyperellipticForm", "HyperellipticQ", "IntegralBasis", "IntegralBasisData", "Intersections", "JInvariant", "LaurentCoefficients", "LPolynomial", "MonodromyGroup", "NewtonPolygon", "Parametrization", "PeriodMatrix", "PlaceCounts", "Polynomial", "ProjectiveQ", "PuiseuxSeries", "RiemannMatrix", "RiemannRochBasis", "Singularities", "TuitmanBadPrimes", "TuitmanLastFail", "TuitmanLPolynomialData", "Variables", "WeierstrassForm"}
```

Basic properties of the canonical object

```mathematica
In[6]:= {c["Degree"], c["ProjectiveQ"], c["Variables"], c["AbsolutelyIrreducibleQ"]}
Out[6]= {3, False, {x, y}, True}
```

Every head accepts the object or the raw pair f, {x, y}, and each head is also a property

```mathematica
In[7]:= {AlgebraicCurveGenus[c], AlgebraicCurveGenus[x^3/2 + y^2/3 - x y/6 - 1/2, {x, y}], c["Genus"]}
Out[7]= {1, 1, 1}
```

A projective curve, given by a form in three variables, and its chart z = 1

```mathematica
In[8]:= p = AlgebraicCurve[x^4 + y^4 - z^4, {x, y, z}]; {p["ProjectiveQ"], p["Degree"], p["AffineCurve"]}
Out[8]= {True, 4, AlgebraicCurve[-1 + x^4 + y^4, {x, y}]}
```

The projective closure, by property or by head

```mathematica
In[9]:= c["Homogenize", z] === HomogenizeCurve[c, z]
Out[9]= True
```

Irreducible over Q is enough to build the object: x^2 + y^2 splits over Q(I), x^2 + y^2 + 1 does not

```mathematica
In[10]:= {AlgebraicCurve[x^2 + y^2, {x, y}]["AbsolutelyIrreducibleQ"], AlgebraicCurve[x^2 + y^2 + 1, {x, y}]["AbsolutelyIrreducibleQ"]}
Out[10]= {False, True}
```

Both genus methods, computed independently

```mathematica
In[11]:= AlgebraicCurve[(y^2 - x^3)^2 - x^7, {x, y}]["GenusCertificate"]
Out[11]= <|"RiemannHurwitz" -> 0, "Plucker" -> 0|>
```

Adjoints of degree at most d - 3 = 4: the numerators of the holomorphic differentials

```mathematica
In[12]:= AlgebraicCurve[y^3 + 2 x^3 y - x^7, {x, y}]["AdjointPolynomials", 4]
Out[12]= {x y, x^3}
```

Sophie Germain's identity splits x^4 + 4 y^4 over Q, so ::irred is issued

```mathematica
In[13]:= Check[AlgebraicCurve[x^4 + 4 y^4, {x, y}], "reducible over Q"]
Out[13]= "reducible over Q"
```

## Algorithm

ac_object.c ----------- The AlgebraicCurve object: canonicalisation and validation, the property registry, the c["Prop"] dispatch and the dual top-level API.

```text
CANONICAL FORM.  AlgebraicCurve[f, {x, y}] (affine) or
```

AlgebraicCurve[F, {x, y, z}] (projective, F homogeneous) evaluates to the same head with f replaced by its canonical representative:

```text
  - a polynomial with rational coefficients in exactly the listed symbols;
  - cleared of denominators and content (primitive over Z), with the
    coefficient of the highest y power (and within it, the highest x power)
    positive;
  - of degree >= 1 in y (the package projects onto the x-line);
  - irreducible over Q.  A curve is a variety: a reducible f is a union of
    curves, reported with ::irred, and left unevaluated.
```

Absolute irreducibility (over Qbar) is NOT required at construction -- it is the property "AbsolutelyIrreducibleQ", and the invariants that need it (genus, ...) check it.

The canonical form is a normal form: it evaluates to itself, cheaply (a cache probe, see ac_cache.c).

## Implementation notes

**Algorithm.** `builtin_algebraic_curve` rejects an option argument by name (`::extn` for `Extension`, `::optx` otherwise), then probes the invariant cache. A curve that is already canonical is found by `ac_cache_contains` and returned unchanged, so re-evaluating the object costs one hash and one structural comparison. Otherwise `ac_canonicalize` runs:

1. `vars_ok` checks for two or three distinct symbols (`::vars`).
2. The polynomial is converted to the bivariate kernel type. An affine f goes through `ac_bpoly_from_expr`. A projective F goes through `projective_to_bpoly`, which reads F as an `fmpq_mpoly` in three variables, checks that every term has the same total degree (`::hom`), clears denominators and dehomogenises to the chart z = 1. Both paths finish in `ac_bpoly_primitive`: integer content removed, and the coefficient of the highest y power (within it, the highest x power) made positive.
3. Positive degree in y is required (`::ydeg`). Every invariant is computed through the projection (x, y) ↦ x.
4. `bpoly_irreducible_q` factors f with FLINT's `fmpz_mpoly_factor`. A nontrivial factorisation is reported with `Factor`'s output in `::irred`.
5. The canonical expression is rebuilt (`ac_bpoly_to_expr`, or `ac_bpoly_homogenize` followed by `ac_mpoly3_to_expr` for a projective curve) and inserted into the cache with `ac_curve_new`.

Property access `c["name", args...]` is routed from the evaluator's compound-head dispatch to `ac_apply`. It looks the name up in a static registry filled by each module's `ac_*_register` (`ac_register_property`, `ac_register_method`). `call_prop_method` strips a trailing `Method -> m` and dispatches to the registered method function. The same registry backs each top-level head: `builtin_ac_head` calls `ac_curve_from_args`, which accepts either the object or the pair `f, {x, y}`, then the same property function. `"AbsolutelyIrreducibleQ"` delegates to `IrreduciblePolynomialQ[f, Extension -> All]`. For a bivariate rational polynomial that test picks an integer specialisation x = a with f(a, y) squarefree and factors f over the field of one root of f(a, y). A smooth point lies on exactly one absolutely irreducible component, and that component is defined over the field of the point, so f is absolutely reducible exactly when it factors there (`irr_absolute_multivariate` in `src/poly/irrpolyq.c`).

**Data structures.** An `ac_bpoly_t` is f in Z[x][y], dense in y: an array of `fmpz_poly` coefficients in x. FLINT `fmpz_mpoly` views of it (`ac_mctx2`, `ac_mctx3`) are used for factorisation, resultants and homogenisation. The cache (`ac_cache.c`) holds one refcounted `AcCurve` per canonical curve: the canonical key, the borrowed variable symbols, the affine `ac_bpoly_t`, the total degree, and lazily filled `Expr` slots (`AC_SLOT_ABS_IRRED`, `AC_SLOT_SINGULARITIES`, `AC_SLOT_GENUS`, `AC_SLOT_INTEGRAL_BASIS`, `AC_SLOT_DIFFERENTIALS`, `AC_SLOT_MONODROMY`, `AC_SLOT_HOMOLOGY`), plus four extension pointers with destructors for later modules' private caches. It is an LRU of `AC_CACHE_SIZE` = 32 records keyed on `(expr_hash, expr_eq)`. Eviction drops only the cache's reference, so a record in use by a running computation that re-enters the package stays alive. A projective curve is stored as the `ac_bpoly_t` of its chart z = 1. The symbol z is kept for the canonical form and `"ProjectiveQ"`.

**Complexity / limits.** Canonicalisation is dominated by the factorisation over Q of a bivariate integer polynomial, and a cache hit is O(size of the expression). Coefficients must be rational. Curves over number fields (`Extension -> ...`) are not supported yet. Irreducibility over Q is required at construction, while absolute irreducibility is checked only by the invariants that need it (genus, differentials, Riemann–Roch). A curve evicted from the 32-entry cache is revalidated, and its invariants recomputed, the next time it is used. Without FLINT every head is registered but stays unevaluated with `::noflint`.

- `Protected`. The object evaluates to a canonical form, which is a normal
  form: a canonical curve evaluates to itself (a cache probe):
  - the denominators and the integer content are cleared;
  - the coefficient of the highest power of y (and, within it, of the highest
    power of x) is positive.
- Validation:
  - f must be a polynomial with rational coefficients in exactly the listed
    symbols (`::poly`, and `::hom` for an inhomogeneous projective F);
  - f must have positive degree in y, because the package projects onto the
    x-line (`::ydeg`);
  - f must be irreducible over Q (`::irred`, which names the factorisation).
  - An invalid specification stays unevaluated after its message.
- f only has to be irreducible over Q, not over the algebraic closure.
  Absolute irreducibility is the property `"AbsolutelyIrreducibleQ"`.
- Properties (`c["Properties"]` lists them):

  | Property | Value |
  |---|---|
  | `"Polynomial"` | the canonical defining polynomial |
  | `"Variables"` | the variable list |
  | `"Degree"` | the total degree, which is the degree of the projective closure |
  | `"ProjectiveQ"` | `True` for a curve given in `{x, y, z}` |
  | `"AffinePolynomial"` | f(x, y), or F(x, y, 1) for a projective curve |
  | `"AffineCurve"` | the affine chart z = 1 as an `AlgebraicCurve` |
  | `"AbsolutelyIrreducibleQ"` | irreducible over the algebraic closure; decided exactly |
  | `"Homogenize"` | `c["Homogenize", z]`, the same as `HomogenizeCurve[c, z]` |
- An unknown property gives `AlgebraicCurve::nomthd`. A property called with
  the wrong number of arguments gives `AlgebraicCurve::pargs`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [True](../../control-flow/True/)

- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123.
- Source: [`src/alg_curves/ac_object.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_object.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)

## Notes & additional examples

### Notes

- Canonical form. The defining polynomial is made primitive over Z, with the
  coefficient of the highest power of y (and, within it, of the highest power
  of x) positive. The canonical object evaluates to itself through a cache
  probe, so it can flow through expressions at no cost. Two specifications of
  the same curve that differ by a rational factor give identical objects.
- Validation messages: `::vars` (not two or three distinct symbols), `::poly`
  (not a polynomial over Q in exactly those symbols), `::hom` (a projective F
  that is not homogeneous), `::ydeg` (no y: the package projects onto the
  x-line), `::irred` (reducible over Q; the message prints the factorisation),
  and `::extn` (an `Extension ->` option: curves over number fields are not
  supported yet). An invalid specification stays unevaluated.
- Irreducibility over Q is required, irreducibility over the algebraic closure
  is not. `"AbsolutelyIrreducibleQ"` decides the latter exactly. The genus,
  the holomorphic differentials and the Riemann–Roch spaces need it and give
  `::absirr` otherwise. Singular points, Newton polygons, Puiseux series, the
  integral basis and intersections do not need it.
- A projective curve `AlgebraicCurve[F, {x, y, z}]` is stored through its chart
  z = 1. Every invariant is an invariant of the projective closure, so the
  affine and projective objects of the same curve give the same genus,
  singular points (including those at infinity) and differentials.
- Property access: `c["name", args...]`. An unknown name gives
  `AlgebraicCurve::nomthd`, a wrong number of arguments `AlgebraicCurve::pargs`.
  A property with its own head (`"Genus"` → `AlgebraicCurveGenus`) accepts the
  same arguments and options, including `Method`.
- Properties with no head of their own: `"Polynomial"`, `"Variables"`,
  `"Degree"` (the total degree, which is the degree of the projective closure),
  `"ProjectiveQ"`, `"AffinePolynomial"`, `"AffineCurve"`,
  `"AbsolutelyIrreducibleQ"`, `"GenusCertificate"` (both genus methods, as an
  Association) and `"AdjointPolynomials"` (with a degree m: a basis of the
  adjoint polynomials of degree ≤ m, which satisfy the conductor conditions at
  every singular point).
- Computed invariants are cached per curve, in a 32-entry LRU cache keyed on the
  canonical form. Querying the singularities and then the genus does not repeat
  the local analysis.
- Attributes: `Protected`. Requires FLINT; without it every head of the
  package stays unevaluated with `::noflint`.
- See also: `AlgebraicCurveQ`, `HomogenizeCurve`, `AlgebraicCurveGenus`,
  `AlgebraicCurveSingularities`, `CurveDivisor`.
