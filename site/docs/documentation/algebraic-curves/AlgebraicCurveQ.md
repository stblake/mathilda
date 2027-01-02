# AlgebraicCurveQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AlgebraicCurveQ[c]`**

gives True if c is a valid AlgebraicCurve object in canonical form -- AlgebraicCurve\[f, {x, y}\] or AlgebraicCurve\[F, {x, y, z}\] with f a rational polynomial in exactly those symbols, of positive degree in y and irreducible over the rationals (F homogeneous) -- and False for anything else. It never issues a message: the validation it runs is silent.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A valid curve, in canonical form after evaluation

```mathematica
In[1]:= AlgebraicCurveQ[AlgebraicCurve[y^2 - x^3 - x, {x, y}]]
Out[1]= True
```

Affine and projective objects pass; a bare polynomial is not a curve object

```mathematica
In[2]:= AlgebraicCurveQ /@ {AlgebraicCurve[x^2 + y^2, {x, y}], AlgebraicCurve[x^4 + y^4 - z^4, {x, y, z}], y^2 - x^3, "curve"}
Out[2]= {True, True, False, False}
```

Only the canonical form counts; held unevaluated, this one still carries its content 2

```mathematica
In[3]:= AlgebraicCurveQ[Unevaluated[AlgebraicCurve[2 y^2 - 2 x^3 - 2 x, {x, y}]]]
Out[3]= False
```

The validation probe is silent, so Check sees no message

```mathematica
In[4]:= Check[AlgebraicCurveQ[Unevaluated[AlgebraicCurve[x^2 - y^2, {x, y}]]], "a message was issued"]
Out[4]= False
```

Filter candidate polynomials; Quiet silences the constructor's ::irred and ::ydeg

```mathematica
In[5]:= Quiet[Select[{y^2 - x^3, x^2 - y^2, x^2 + y^2, x^2 - 3, x y - 1}, AlgebraicCurveQ[AlgebraicCurve[#, {x, y}]] &]]
Out[5]= {-x^3 + y^2, x^2 + y^2, -1 + x y}
```

Guard a computation over a mixed list

```mathematica
In[6]:= Quiet[AlgebraicCurveGenus /@ Select[AlgebraicCurve[#, {x, y}] & /@ {y^2 - x^5 - 1, x^2 - y^2, x^4 + y^4 - 1, y^3 - x}, AlgebraicCurveQ]]
Out[6]= {2, 3, 0}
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

**Algorithm.** `builtin_algebraic_curve_q` checks the argument count, then tests the argument structurally with `ac_is_curve_expr`: the head `AlgebraicCurve` with a polynomial and a list of variables. A structural match that is already in the invariant cache is a validated canonical curve, so `ac_cache_contains` answers `True` from one hash probe. Otherwise it reruns `ac_canonicalize`, the constructor's validation (variable list, polynomial over Q, homogeneity for a projective form, positive y-degree, irreducibility over Q), with the package flag `ac_quiet` set. It answers `True` only if canonicalisation succeeds and returns an expression structurally equal to the argument, so a valid but non-canonical spelling, such as one with integer content, is `False`.

**Data structures.** No state of its own. It reads the `AcCurve` cache shared by the whole package. A successful revalidation inserts the curve into that cache, which makes later tests and property queries on the same object hash probes.

**Complexity / limits.** O(1) on a cached curve, and one factorisation over Q otherwise. `ac_quiet` is passed to `mth_message_v` as the funnel's internal-probe mute, so the messages of the probe are suppressed for the screen and for `Check` alike. Messages issued while the argument itself evaluates, before `AlgebraicCurveQ` runs, are not affected. The test is about validity of the object. Absolute irreducibility is not required and has its own property.

- `Protected`. It never emits a message: its own validation probe runs
  muted.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [AlgebraicCurve](../../algebraic-curves/AlgebraicCurve/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/)

- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123.
- Source: [`src/alg_curves/ac_object.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_object.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_object.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_object.c)

## Notes & additional examples

### Notes

- `AlgebraicCurveQ[e]` is `True` exactly when e is an `AlgebraicCurve[f, {x, y}]`
  or `AlgebraicCurve[F, {x, y, z}]` that passes the constructor's validation and
  is already in canonical form. A cached canonical object is recognised by a
  hash probe. Anything else is revalidated with messages muted.
- It is a structural and validity test, not a geometric one. `x^2 + y^2` is a
  valid curve (irreducible over Q) even though it is not absolutely
  irreducible. Use `c["AbsolutelyIrreducibleQ"]` for that.
- `AlgebraicCurveQ` itself never issues a message and is invisible to `Check`.
  Its argument is evaluated first, though: `AlgebraicCurveQ[AlgebraicCurve[x^2 - y^2, {x, y}]]`
  prints the constructor's `AlgebraicCurve::irred` before `AlgebraicCurveQ`
  sees the unevaluated object and answers `False`.
- A wrong argument count gives `AlgebraicCurveQ::argx`.
- Attributes: `Protected`.
- See also: `AlgebraicCurve`, `HomogenizeCurve`.
