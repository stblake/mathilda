# AlgebraicCurveParametrization

!!! warning "Status: Partial"
    implemented with documented limitations or caveats; some argument forms fall through to symbolic/unevaluated output.

## Description

**`AlgebraicCurveParametrization[c, t]`**

gives a rational parametrization {x -\> X(t), y -\> Y(t)} of the genus-0 plane curve c, birational onto the curve, with X, Y rational functions of t over the rationals. The curve c is an AlgebraicCurve object or the two arguments f, {x, y}; t must be a symbol. Option "Point" -\> {x0, y0} (or projective {x0, y0, z0}) fixes the rational place used; without it the curve's points at infinity and then affine points of small height are searched (::norat when none is found -- a genus-0 curve without rational points needs a quadratic extension, not yet supported). Algorithm (van Hoeij 1997, rational-point case): L(P) for a rational place P is spanned by 1 and a function h of degree 1, which is a birational map to the line; its inverse is read off the factors linear in x of Res\_y(num(h) - t den(h), f), and in y of Res\_x(...). The result is verified by substitution. A curve of positive genus gives ::genus. Corresponds to Maple's algcurves\[parametrization\]. The same as c\["Parametrization", t\].

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= AlgebraicCurveParametrization[(x^2 + y^2)^2 - (x^2 - y^2), {x, y}, t]
Out[1]= {x -> (1 - t^4)/(1 + 6 t^2 + t^4), y -> (-2 t + 2 t^3)/(1 + 6 t^2 + t^4)}
```

### Applications (10)

The nodal cubic, from its place at infinity; here t = y/x, the slope of the line through the node

```mathematica
In[2]:= AlgebraicCurveParametrization[y^2 - x^3 - x^2, {x, y}, t]
Out[2]= {x -> -1 + t^2, y -> -t + t^3}
```

The option "Point" chooses the place, which goes to t = Infinity

```mathematica
In[3]:= AlgebraicCurveParametrization[y^2 - x^3 - x^2, {x, y}, t, "Point" -> {3, 6}]
Out[3]= {x -> (1 + 4 t + 3 t^2)/t^2, y -> (1 + 6 t + 11 t^2 + 6 t^3)/t^3}
```

The cardioid: three cusps (the origin and the two circular points) take the genus of a quartic from 3 to 0

```mathematica
In[4]:= AlgebraicCurveParametrization[(x^2 + y^2 + 4 y)^2 - 16 (x^2 + y^2), {x, y}, t]
Out[4]= {x -> (64 t^3)/(256 + 32 t^2 + t^4), y -> (128 t^2 - 8 t^4)/(256 + 32 t^2 + t^4)}
```

A cusp has one branch, so it is a valid place; it goes to t = Infinity

```mathematica
In[5]:= AlgebraicCurveParametrization[y^4 - x^3, {x, y}, t, "Point" -> {0, 0}]
Out[5]= {x -> 1/t^4, y -> 1/t^3}
```

The folium of Descartes

```mathematica
In[6]:= p = AlgebraicCurveParametrization[x^3 + y^3 - 3 x y, {x, y}, t]
Out[6]= {x -> (3 t^2 - 3 t^3)/(1 - 3 t + 3 t^2), y -> (3 t - 6 t^2 + 3 t^3)/(1 - 3 t + 3 t^2)}
```

Substitution certifies the result, as the function itself does before returning

```mathematica
In[7]:= Together[(x^3 + y^3 - 3 x y) /. p]
Out[7]= 0
```

Implicitization inverts it

```mathematica
In[8]:= AlgebraicCurveImplicitization[{x, y} /. p, t, {x, y}]
Out[8]= AlgebraicCurve[x^3 - 3 x y + y^3, {x, y}]
```

The property form on a curve object

```mathematica
In[9]:= AlgebraicCurve[x^2 + y^2 - 1, {x, y}]["Parametrization", s]
Out[9]= {x -> -(2 s)/(1 + s^2), y -> (1 - s^2)/(1 + s^2)}
```

No rational point exists (3 is not a sum of two rational squares), so ::norat and no parametrization over Q

```mathematica
In[10]:= AlgebraicCurveParametrization[x^2 + y^2 - 3, {x, y}, t]
Out[10]= AlgebraicCurveParametrization[-3 + x^2 + y^2, {x, y}, t]
```

A curve of genus 1 has no rational parametrization: ::genus

```mathematica
In[11]:= AlgebraicCurveParametrization[y^2 - x^3 - x, {x, y}, t]
Out[11]= AlgebraicCurveParametrization[-x - x^3 + y^2, {x, y}, t]
```

## Implementation notes

**Algorithm.** `prop_parametrization` is the rational-point case of van Hoeij's method. It first requires geometric genus 0 (the cached `Genus` property; otherwise `::genus`). `chosen_place` then fixes a rational place P. That is either the `"Point"` option, accepted only when `ac_rational_place_ok` finds a rational point with a single branch, or the result of `find_rational_place`. The search tries the points at infinity first: [t : 1 : 0] for each rational root t of the leading form F_d(t, 1), and then [1 : 0 : 0]. After that it tries affine points with x₀ = ±num/den in lowest terms and num + den ≤ 13, solving f(x₀, y) = 0 for rational y. `rr_multiple` asks the Riemann–Roch engine (`ac_riemann_roch`, Brill–Noether residue theorem) for L(P). On a genus-0 curve this space is ⟨1, h⟩, and h : C → P¹ has degree 1, so it is birational. The inverse comes from two resultants, Res_y(num h − t·den h, f) and Res_x(num h − t·den h, f). `solve_linear_factor` picks the irreducible factor that is linear in x (respectively y) and solves it. The pair is accepted only if `PossibleZeroQ[Together[f(X(t), Y(t))]]` holds. All of this runs in a private parameter, ``Internal`ACParameter``, which is renamed to the user's symbol at the end. A parameter that shares a name with a curve variable therefore cannot be substituted away.

**Data structures.** The curve is the canonical `AcCurve`, whose defining polynomial is an `ac_bpoly_t` (a dense polynomial in y with `fmpz_poly` coefficients in x). Places are keyed by `{x0, y0}` or projective `{x0, y0, z0}` lists. L(P) comes back from the divisor layer as a `List` of rational functions. The elimination and the verification run as ordinary `Expr` code (`Resultant`, `FactorList`, `Together`).

**Complexity / limits.** The cost is dominated by the Riemann–Roch computation of L(P), an exact linear system on adjoint polynomials, and by two resultants of degree about d in t. Plane curves of moderate degree finish in milliseconds. Unlike van Hoeij's full algorithm, the anticanonical-divisor route that may need a quadratic extension is not implemented. A genus-0 curve with no rational point of small height, or whose only rational points are multi-branch singularities, therefore gives `::norat`. The four-leaved rose (x² + y²)³ = 4x²y² is an example: its only rational point is the 4-fold point at the origin. For a conic with no rational point at all (x² + y² = 3), no parametrization over Q exists and `::norat` is the correct answer.

- `Protected`. Corresponds to Maple's `algcurves[parametrization]`.
- Option `"Point" -> P` chooses the rational place. Otherwise the points at
  infinity and then affine points of small height are searched.
- L(P) = ⟨1, h⟩, and h is inverted through the factors of
  Res(num(h) − t·den(h), f) that are linear in x and in y.
- The result is verified by substitution.
- Not yet supported (`::norat`): genus-0 curves with no rational place of
  small height. That case needs the anticanonical divisor.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- M. van Hoeij, Rational parametrizations of algebraic curves using a canonical divisor, J. Symbolic Comput. 23 (1997) 209-227.
- M. van Hoeij, Computing parametrizations of rational algebraic curves, Proc. ISSAC '94, 187-190.
- J. R. Sendra, F. Winkler, S. Pérez-Díaz, Rational Algebraic Curves: A Computer Algebra Approach, Springer (2008).
- Source: [`src/alg_curves/ac_forms.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_forms.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)

## Notes & additional examples

### Notes

- The result `{x -> X(t), y -> Y(t)}` is birational onto the curve. Its inverse is
  the degree-1 function h with L(P) = ⟨1, h⟩, where P is the place used. That place
  is sent to t = ∞.
- The parametrization is over Q. Points come from the `"Point" -> {x0, y0}` option
  (or projective `{x0, y0, z0}`), or from a search: points at infinity first, then
  affine points of small height.
- A point given with `"Point"` must be rational and have a single branch, so a
  node is refused (`::pt`) but a cusp is accepted. For example,
  `"Point" -> {0, 0}` on y² = x³ + x² is refused.
- Messages: `::genus` (genus ≠ 0), `::norat` (no usable rational place found),
  `::pt` (bad `"Point"`), `::par` (the parameter is not a symbol), `::fail`.
- Not yet supported: curves whose only rational places are multi-branch
  singularities, or have large height. The four-leaved rose
  (x² + y²)³ = 4x²y² gives `::norat`. This case needs the anticanonical-divisor
  route of van Hoeij (1997).
- Attributes: `Protected`. Same as `c["Parametrization", t]`. Corresponds to
  Maple's `algcurves[parametrization]`.
- See also: `AlgebraicCurveImplicitization`, `AlgebraicCurveGenus`,
  `RiemannRochBasis`, `WeierstrassForm`.
