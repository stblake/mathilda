### Worked examples

```mathematica
In[1]:= AlgebraicCurveQ[AlgebraicCurve[y^2 - x^3 - x, {x, y}]]  (* a valid curve, in canonical form after evaluation *)
```

```mathematica
In[1]:= AlgebraicCurveQ /@ {AlgebraicCurve[x^2 + y^2, {x, y}], AlgebraicCurve[x^4 + y^4 - z^4, {x, y, z}], y^2 - x^3, "curve"}  (* affine and projective objects pass; a bare polynomial is not a curve object *)
```

```mathematica
In[1]:= AlgebraicCurveQ[Unevaluated[AlgebraicCurve[2 y^2 - 2 x^3 - 2 x, {x, y}]]]  (* only the canonical form counts; held unevaluated, this one still carries its content 2 *)
```

```mathematica
In[1]:= Check[AlgebraicCurveQ[Unevaluated[AlgebraicCurve[x^2 - y^2, {x, y}]]], "a message was issued"]  (* the validation probe is silent, so Check sees no message *)
```

```mathematica
In[1]:= Quiet[Select[{y^2 - x^3, x^2 - y^2, x^2 + y^2, x^2 - 3, x y - 1}, AlgebraicCurveQ[AlgebraicCurve[#, {x, y}]] &]]  (* filter candidate polynomials; Quiet silences the constructor's ::irred and ::ydeg *)
```

```mathematica
In[1]:= Quiet[AlgebraicCurveGenus /@ Select[AlgebraicCurve[#, {x, y}] & /@ {y^2 - x^5 - 1, x^2 - y^2, x^4 + y^4 - 1, y^3 - x}, AlgebraicCurveQ]]  (* guard a computation over a mixed list *)
```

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
