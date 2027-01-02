# PuiseuxSeries

!!! warning "Status: Partial"
    implemented with documented limitations or caveats; some argument forms fall through to symbolic/unevaluated output.

## Description

**`PuiseuxSeries[c, {x, x0, n}]`**

gives the Puiseux expansions of all branches of the curve c over x = x0: the fractional power series y(x) with f(x, y(x)) = 0, to order (x - x0)^n. The curve c is an affine AlgebraicCurve\[f, {x, y}\], or the two arguments f, {x, y}; x must be its first variable, x0 an exact rational or Infinity (series in 1/x, SeriesData\[1/x, 0, ...\]), and n a positive integer. The branches are grouped into Galois classes (Duval's rational Puiseux expansions): one series is returned per class, a representative with exact algebraic coefficients (radicals or Root objects at one fixed embedding), so a class of conjugate branches appears once. Branches through finite points (x0, y0) for every root y0 of f(x0, y), and branches with y -\> Infinity (Laurent terms in (x - x0)^(1/e)), are all included; each series has denominator e, its ramification index. PuiseuxSeries\[c, {x, x0, n}, t\] returns instead each class as Duval's rational parametrization {x -\> x0 + gamma t^e, y -\> series in t}, whose coefficients lie in the residue field of the class with no e-th roots (x -\> 1/(gamma t^e) at Infinity). Algorithm: Duval's rational Newton-Puiseux recursion over exact number fields (towers kept as one simple field by primitive elements), each regular leaf solved as a power series by Newton iteration, then composed back through the substitutions u = xi^v' U^q, v = U^m (xi^u' + V). Covers Maple's algcurves\[puiseux\] and algcurves\[algfun\_series\_sol\]. The same as c\["PuiseuxSeries", {x, x0, n}\]. Messages: ::spec (bad {x, x0, n}), ::par (parameter not a symbol), ::alg (algebraic x0, not yet supported), ::proj (use the affine chart), ::fail.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= PuiseuxSeries[y^2 - x^2 - x^3, {x, y}, {x, 0, 3}]
Out[1]= {x + 1/2 x^2 + O[x]^3, -x - 1/2 x^2 + O[x]^3}

In[2]:= PuiseuxSeries[y^2 + 2 x^3, {x, y}, {x, 0, 3}, t]
Out[2]= {{x -> -1/2 t^2, y -> -1/2 t^3 + O[t]^6}}
```

### Applications (9)

Two Galois classes: an unramified branch y ~ x^4/2 and a class of two conjugate branches with e = 2

```mathematica
In[3]:= PuiseuxSeries[y^3 + 2 x^3 y - x^7, {x, y}, {x, 0, 7}]
Out[3]= {1/2 x^4 + O[x]^7, -I Sqrt[2] x^(3/2) - 1/4 x^4 + ((-3/32*I) x^(13/2))/Sqrt[2] + O[x]^7}
```

Duval's rational parametrizations: no square roots are needed

```mathematica
In[4]:= PuiseuxSeries[y^3 + 2 x^3 y - x^7, {x, y}, {x, 0, 5}, t]
Out[4]= {{x -> t, y -> 1/2 t^4 + O[t]^5}, {x -> -1/2 t^2, y -> -1/2 t^3 - 1/64 t^8 + O[t]^10}}
```

Five roots in three classes: y ~ -x, y^2 ~ x and y^2 ~ -x

```mathematica
In[5]:= PuiseuxSeries[y^5 - x^2 y - x^3, {x, y}, {x, 0, 3}]
Out[5]= {-x + O[x]^3, Sqrt[x] + 1/4 x - 5/32 x^(3/2) + 5/32 x^2 - 385/2048 x^(5/2) + O[x]^3, -I Sqrt[x] + 1/4 x + (-5/32*I) x^(3/2) - 5/32 x^2 + (385/2048*I) x^(5/2) + O[x]^3}
```

Two conjugate unramified branches through (0, (-1 +- I Sqrt[3])/2): one representative

```mathematica
In[6]:= PuiseuxSeries[y^2 + y + x^3 + 1, {x, y}, {x, 0, 4}]
Out[6]= {1/2 (-1 + I Sqrt[3]) + (I x^3)/Sqrt[3] + O[x]^4}
```

Branches with y -> Infinity are included, with negative exponents

```mathematica
In[7]:= PuiseuxSeries[x y^3 - y + 1, {x, y}, {x, 0, 2}]
Out[7]= {1 + x + O[x]^2, 1/Sqrt[x] - 1/2 - 3/8 Sqrt[x] - 1/2 x - 105/128 x^(3/2) + O[x]^2}
```

At a simple branch point: a series in (x + 1)^(1/2)

```mathematica
In[8]:= PuiseuxSeries[y^2 - x^3 - 1, {x, y}, {x, -1, 3}]
Out[8]= {Sqrt[3] Sqrt[x + 1] - 1/2 Sqrt[3] (x + 1)^(3/2) + (x + 1)^(5/2)/(8 Sqrt[3]) + O[x + 1]^3}
```

At infinity, x = 1/t^2: one place with e = 2

```mathematica
In[9]:= PuiseuxSeries[y^2 - x^3 - 1, {x, y}, {x, Infinity, 5}, t]
Out[9]= {{x -> 1/t^2, y -> 1/t^3 + 1/2 t^3 - 1/8 t^9 + O[t]^10}}
```

Back-substitution leaves only the truncation order

```mathematica
In[10]:= f = (y^2 - x^3)^2 - x^7; f /. PuiseuxSeries[f, {x, y}, {x, 0, 4}, t]
Out[10]= {O[t]^18, O[t]^18}
```

The property form on a curve object

```mathematica
In[11]:= AlgebraicCurve[y^2 - x^3 - x, {x, y}]["PuiseuxSeries", {x, 0, 4}]
Out[11]= {Sqrt[x] + 1/2 x^(5/2) + O[x]^4}
```

## Implementation notes

**Algorithm.** `prop_puiseux` validates `{x, x0, n}` (`::spec`), an optional parameter symbol (`::par`) and an affine curve (`::proj`). x0 must be rational (`ac_expr_to_fmpq`) or `Infinity`, in which case f is replaced by x^dx f(1/x, y). An irrational algebraic x0 gives `::alg`. `pz_fibre` then enumerates every branch over x0, using Duval's rational Newton–Puiseux algorithm with the path recorded:

1. f(x0, y) is factored over Q (`ac_nf_factor`). Each factor r gives the class of fibre points y0 = roots of r. A nonlinear r extends the field by `ac_nf_extend`. For each class, `ac_loc_from_bpoly_shift` forms G(u, v) = f(x0 + u, y0 + v). If at least one root escapes to infinity (deg f(x0, y) < n), the fibre at y = ∞ is handled through G(u, v) = v^n f(x0 + u, 1/v), with the series of 1/y inverted at the end.
2. `pz_rec` takes the lower hull of the Newton polygon over the roots v → 0. For each edge it builds the characteristic polynomial φ and factors it over the current field. `pz_factor` then applies Duval's substitution u = ξ^v′ U^q, v = U^m (ξ^u′ + V) (`ac_loc_child`, with u′q − v′m = 1 from `ac_bezout`), extending the field by ξ when deg ψ > 1, and recurses. Each step (m, q, u′, v′) and its ξ are stored. An exact root v = 0 is emitted as its own leaf.
3. At a leaf (one root through the origin, G_V(0, 0) ≠ 0), `leaf_series` solves G(U, V) = 0 for V(U) by Newton iteration with precision doubling, V ← V − G/G_V in truncated power-series arithmetic.
4. `compose_branch` composes the substitutions back up the path. With U_k = d_k T^E_k, E_{k−1} = q_k E_k, d_{k−1} = ξ_k^v′ d_k^q, and v_{k−1}(T) = d_k^m T^(m E_k) (ξ_k^u′ + v_k(T)), it reaches x − x0 = γ T^e, y − y0 = v_0(T), with γ = d_0 and e = E_0. This is Duval's rational parametrization. Its coefficients lie in the residue field of the class, and it is what the `t` form returns.
5. `pz_emit` converts the coefficients to exact algebraic numbers through `qqbar`, at one fixed root of the field's defining polynomial, so a whole branch uses one embedding. For the x-series it substitutes T = γ^(−1/e) (x − x0)^(1/e), with γ^(1/e) the principal root (`qqbar_root_ui`), and builds `SeriesData[x, x0, coeffs, kmin, n e, e]`.

**Data structures.** Branches are represented by a `PzStep` array (m, q, u′, v′ per step, up to 512 steps) and the ξ_k as elements of the current number field `AcNF`. Fields are FLINT `gr` contexts over `nf`. Towers are collapsed to a single simple field by a primitive element, and all earlier ξ_k and carried values are mapped into it (`ac_nf_map`). Series are `gr_poly` over that field. The same enumerator, `ac_branches_at_point`, hands branch classes as `AcBranchData` (x0, y0, γ, e, v, count) to the integral basis, the adjoint conditions, the intersection multiplicities and the Riemann–Roch code.

**Complexity / limits.** The cost is dominated by factoring the characteristic polynomials over number fields (Trager's norm method in `ac_nf.c`) and by series arithmetic over the residue fields. The final precision in T is n·e, plus a margin at y = ∞ where the series of 1/y must be inverted. Conjugate branches are computed once, which keeps the field degree at the class's residue degree instead of the splitting field's. Algebraic x0 is not yet supported (it needs a choice of embedding), and projective curves must be passed through their affine chart. The modular (Poteaux–Rybowicz) acceleration of the singular parts is planned, not implemented: the recursion runs in exact characteristic-0 arithmetic throughout.

- `Protected`. Corresponds to Maple's `algcurves[puiseux]` and
  `algcurves[algfun_series_sol]`.
- One series per Galois class of branches, with exact coefficients (radicals
  or `Root` objects at one fixed embedding).
- Branches through every finite fibre point and branches with y → ∞ are all
  included; the latter have negative exponents.
- At x0 = `Infinity` the result is `SeriesData[1/x, 0, ...]`, the kernel's
  convention.
- Not yet supported: expansion at an irrational algebraic x0 (`::alg`).

**Attributes:** `Protected`.

## References

**See also:** [Infinity](../../mathematical-constants/Infinity/), [Protected](../../expression-information/Protected/), [Root](../../solutions-of-equations/Root/)

- D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123.
- Source: [`src/alg_curves/ac_puiseux.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_puiseux.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)

## Notes & additional examples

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
