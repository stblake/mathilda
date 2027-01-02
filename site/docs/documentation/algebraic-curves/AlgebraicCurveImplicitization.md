# AlgebraicCurveImplicitization

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AlgebraicCurveImplicitization[{X(t), Y(t)}, t, {x, y}]`**

gives the plane curve parametrized by the rational functions X(t), Y(t) with rational coefficients, as an AlgebraicCurve\[f, {x, y}\] object: the irreducible factor of Res\_t(den(X) x - num(X), den(Y) y - num(Y)) involving x or y. A parametrization that is not proper (traces the curve k times) gives the same curve; a constant pair gives ::fail. Corresponds to Maple's algcurves\[implicitize\]; the inverse of AlgebraicCurveParametrization.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The rational parametrization of the unit circle

```mathematica
In[1]:= AlgebraicCurveImplicitization[{(1 - t^2)/(1 + t^2), 2 t/(1 + t^2)}, t, {x, y}]
Out[1]= AlgebraicCurve[-1 + x^2 + y^2, {x, y}]
```

Both t = 1 and t = -1 map to the origin, so the image has a node there

```mathematica
In[2]:= n = AlgebraicCurveImplicitization[{t^2 - 1, t^3 - t}, t, {x, y}]
Out[2]= AlgebraicCurve[-x^2 - x^3 + y^2, {x, y}]
```

The node: two branches, δ = 1, which accounts for all of the cubic's arithmetic genus

```mathematica
In[3]:= AlgebraicCurveSingularities[n]
Out[3]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>}
```

The round trip returns the same parametrization

```mathematica
In[4]:= AlgebraicCurveParametrization[n, t]
Out[4]= {x -> -1 + t^2, y -> -t + t^3}
```

A Chebyshev curve: T2(x) = T6(t) = T3(y)

```mathematica
In[5]:= AlgebraicCurveImplicitization[{ChebyshevT[3, t], ChebyshevT[2, t]}, t, {x, y}]
Out[5]= AlgebraicCurve[1 - 2 x^2 - 3 y + 4 y^3, {x, y}]
```

An improper parametrization traces y = x^2 twice; the curve is returned once

```mathematica
In[6]:= AlgebraicCurveImplicitization[{t^2, t^4}, t, {x, y}]
Out[6]= AlgebraicCurve[-x^2 + y, {x, y}]
```

Any pair of symbols names the coordinates; t = ±1 meet at the node (2, 0)

```mathematica
In[7]:= AlgebraicCurveImplicitization[{t^2 + 1, t^3 - t}, t, {u, v}]
Out[7]= AlgebraicCurve[4 - 8 u + 5 u^2 - u^3 + v^2, {u, v}]
```

The folium x^3 + y^3 = x y; every rationally parametrized curve has genus 0

```mathematica
In[8]:= AlgebraicCurveGenus[AlgebraicCurveImplicitization[{t/(t^3 + 1), t^2/(t^3 + 1)}, t, {x, y}]]
Out[8]= 0
```

Transcendental components are refused with ::fail

```mathematica
In[9]:= AlgebraicCurveImplicitization[{Sin[t], Cos[t]}, t, {x, y}]
Out[9]= AlgebraicCurveImplicitization[{Sin[t], Cos[t]}, t, {x, y}]
```

## Algorithm

ac_forms.c ---------- Normal forms (wave W3): AlgebraicCurveParametrization (genus 0), AlgebraicCurveImplicitization, WeierstrassForm and JInvariant (genus 1), HyperellipticCurveQ and HyperellipticForm (genus >= 2).

Everything is built on the Riemann-Roch spaces of ac_divisor.c and on exact Laurent expansions at a rational place (ac_place_laurent): - genus 0 (van Hoeij 1997, rational-point case): L(P) = <1, h> for a

```text
   rational place P, and h : C -> P^1 is birational; its inverse comes from
   the resultants Res_y(f, num(h) - t den(h)) (linear in x) and
   Res_x(...) (linear in y).
```

- genus 1 (van Hoeij 1995): u in L(2P), v in L(3P) with poles exactly 2

```text
   and 3 at P; the seven functions 1, u, v, u^2, uv, u^3, v^2 lie in the
   6-dimensional L(6P), and their one linear relation -- read off the Laurent
   coefficients at P of orders -6..0, which determine an element of L(6P) --
   is a Weierstrass equation, made monic and short by the usual
   substitutions.  The inverse map x = (a(u) + b(u) v)/c(u) is the unique
   solution of a linear system on Laurent coefficients at P.
```

- hyperelliptic test (Noether / Petri): the products of the g holomorphic

```text
   differentials span a space of dimension 3g - 3 on a non-hyperelliptic
   curve and 2g - 1 on a hyperelliptic one.
```

Every result is verified by substitution before it is returned.

## Implementation notes

**Algorithm.** `builtin_implicitization` takes `{X(t), Y(t)}, t, {x, y}`. It brings X = p/q and Y = r/s to lowest terms with `Together` and first checks that p, q, r, s are polynomials in t. Without that check, `Resultant` of a transcendental input such as `Sin[t]` would stay unevaluated and be wrapped as a "curve". Elimination is one resultant, R(x, y) = Res_t(q·x − p, s·y − r). `FactorList` splits R, and the single irreducible factor that involves x or y is the curve. When the map t ↦ (X, Y) has degree k onto its image (an improper parametrization), R is that factor to the k-th power times constants, so the same curve comes back. The factor is passed through `ac_canonicalize`, which applies the same validation and normal form as `AlgebraicCurve[...]`: rational coefficients, positive y-degree, irreducibility over Q, cleared content, and a positive leading coefficient. A bad input therefore produces a message and an unevaluated call, not an inert object.

**Data structures.** The elimination is ordinary `Expr` code (`Together`, `Resultant`, `FactorList`). The result is a canonical `AlgebraicCurve[f, {x, y}]`, which is cached like any other curve, so later property queries reuse it.

**Complexity / limits.** There is a single Sylvester resultant in t, of size about deg X + deg Y, followed by one bivariate factorization. It is fast for the degrees that occur in practice. The parametrization must be rational over Q. Algebraic coefficients, and a constant pair (no curve), give `::fail`, and a malformed call gives `::args`. The Gröbner fallback mentioned in the plan is not implemented. If more than one factor of R involves x or y, the result is `::fail` rather than a guess.

- `Protected`. Corresponds to Maple's `algcurves[implicitize]`.
- The curve is the irreducible factor of
  Res_t(den X·x − num X, den Y·y − num Y). A parametrization that is not
  proper (it traces the curve more than once) gives the same curve.

**Attributes:** `Protected`.

## References

**See also:** [AlgebraicCurve](../../algebraic-curves/AlgebraicCurve/), [Protected](../../expression-information/Protected/)

- J. R. Sendra, F. Winkler, S. Pérez-Díaz, Rational Algebraic Curves: A Computer Algebra Approach, Springer (2008), ch. 4.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package algcurves, in Computational Approach to Riemann Surfaces, LNM 2013, Springer (2011) 67-123.
- Source: [`src/alg_curves/ac_forms.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_forms.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)

## Notes & additional examples

### Notes

- The curve is the irreducible factor of
  Res_t(den X · x − num X, den Y · y − num Y) that involves x or y. It is
  returned as a validated, canonical `AlgebraicCurve`.
- A parametrization of degree k onto its image (k > 1) gives the same curve as a
  proper one. `AlgebraicCurveParametrization` of the result is always proper,
  because it has degree 1.
- X and Y must be rational functions of t with rational coefficients. Otherwise
  the result is `::fail`. A constant pair also gives `::fail`. A call of the
  wrong shape gives `::args`.
- Attributes: `Protected`. Corresponds to Maple's `algcurves[implicitize]`. The
  inverse operation is `AlgebraicCurveParametrization`.
- See also: `AlgebraicCurveParametrization`, `AlgebraicCurve`, `Resultant`,
  `GroebnerBasis`.
