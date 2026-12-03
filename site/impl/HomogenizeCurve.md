---
references:
  - "B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123."
source: src/alg_curves/ac_object.c
---
**Algorithm.** `HomogenizeCurve` is the `"Homogenize"` property registered with a head, so the call goes through `builtin_ac_head` and `ac_curve_from_args`, which validates `f, {x, y}` exactly as the constructor does. `prop_homogenize` checks that the extra argument is a symbol (`::sym`) distinct from x and y (`::var`). `ac_bpoly_homogenize` then forms F(x, y, z) = z^d f(x/z, y/z), d the total degree, in the three-variable lexicographic `fmpz_mpoly` context `ac_mctx3`: each term c x^i y^j goes to c x^i y^j z^(d − i − j). `ac_mpoly3_to_expr` converts F back to an expression, and the result is evaluated as `AlgebraicCurve[F, {x, y, z}]`. It canonicalises, and caches, as a projective curve.

**Data structures.** The input is the cached affine `ac_bpoly_t` of the curve, dense in y with `fmpz_poly` coefficients, and the output passes through one `fmpz_mpoly` in three variables. Because the canonical f is already primitive, F is primitive too, and the constructor's irreducibility test on F succeeds without reporting anything.

**Complexity / limits.** Linear in the number of terms of f, plus the cost of canonicalising the projective result, which repeats the factorisation over Q for a curve not yet in the cache. A projective curve's record stores its chart z = 1, so applying `HomogenizeCurve` to a projective curve homogenises that chart again in the new variable, which amounts to renaming z. The inverse map is the `"AffineCurve"` property (`prop_affine_curve`), which re-wraps the stored chart.
