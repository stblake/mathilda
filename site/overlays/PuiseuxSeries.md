### Worked examples

```mathematica
In[1]:= PuiseuxSeries[y^3 + 2 x^3 y - x^7, {x, y}, {x, 0, 7}]  (* two Galois classes: an unramified branch y ~ x^4/2 and a class of two conjugate branches with e = 2 *)
```

```mathematica
In[1]:= PuiseuxSeries[y^3 + 2 x^3 y - x^7, {x, y}, {x, 0, 5}, t]  (* Duval's rational parametrizations: no square roots are needed *)
```

```mathematica
In[1]:= PuiseuxSeries[y^5 - x^2 y - x^3, {x, y}, {x, 0, 3}]  (* five roots in three classes: y ~ -x, y^2 ~ x and y^2 ~ -x *)
```

```mathematica
In[1]:= PuiseuxSeries[y^2 + y + x^3 + 1, {x, y}, {x, 0, 4}]  (* two conjugate unramified branches through (0, (-1 +- I Sqrt[3])/2): one representative *)
```

```mathematica
In[1]:= PuiseuxSeries[x y^3 - y + 1, {x, y}, {x, 0, 2}]  (* branches with y -> Infinity are included, with negative exponents *)
```

```mathematica
In[1]:= PuiseuxSeries[y^2 - x^3 - 1, {x, y}, {x, -1, 3}]  (* at a simple branch point: a series in (x + 1)^(1/2) *)
```

```mathematica
In[1]:= PuiseuxSeries[y^2 - x^3 - 1, {x, y}, {x, Infinity, 5}, t]  (* at infinity, x = 1/t^2: one place with e = 2 *)
```

```mathematica
In[1]:= f = (y^2 - x^3)^2 - x^7; f /. PuiseuxSeries[f, {x, y}, {x, 0, 4}, t]  (* back-substitution leaves only the truncation order *)
```

```mathematica
In[1]:= AlgebraicCurve[y^2 - x^3 - x, {x, y}]["PuiseuxSeries", {x, 0, 4}]  (* the property form on a curve object *)
```

### Notes

- Branches are grouped into Galois classes over Q, following Duval. One series
  is returned per class, a representative whose exact coefficients (rationals,
  radicals or `Root` objects) are all taken at one fixed embedding of the
  class's number field. A class of k conjugate places appears once, not k
  times. Its denominator e (the `SeriesData` denominator) is the ramification
  index of each place.
- The order n counts powers of x − x0: every term with exponent below n is
  returned. In parametric form the y-series in t is truncated at t^(n e).
- `PuiseuxSeries[c, {x, x0, n}, t]` returns `{x -> x0 + γ t^e, y -> series in t}`.
  Its coefficients lie in the residue field of the class and involve no e-th
  roots. The x-series form is obtained from it by t = γ^(−1/e) (x − x0)^(1/e),
  taking the principal root, which is where the radicals in the x-series form
  come from. At x0 = `Infinity` the parametrization is x → 1/(γ t^e).
- Every branch over x = x0 is returned: those through each finite point
  (x0, y0), y0 a root of f(x0, y), and those with y → ∞, as Laurent series.
  At `Infinity` the result is `SeriesData[1/x, 0, ...]`, which prints in
  powers of 1/x.
- x0 must be an exact rational or `Infinity`. An irrational algebraic x0 gives
  `::alg`, since it needs a choice of embedding. `NewtonPolygon` already
  accepts algebraic x0. Other messages: `::spec` (not `{x, x0, n}` with x the
  first variable and n a positive integer), `::par` (the parameter is not a
  symbol), `::proj` (a projective curve: use `c["AffineCurve"]`), `::fail`.
- The same as `c["PuiseuxSeries", {x, x0, n}]`. It covers Maple's
  `algcurves[puiseux]` and `algcurves[algfun_series_sol]`.
- Attributes: `Protected`.
- See also: `NewtonPolygon`, `AlgebraicCurveSingularities`, `IntegralBasis`,
  `Series`.
