---
references:
  - "D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154."
  - "B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123."
source: src/alg_curves/ac_singular.c
---
**Algorithm.** `prop_newton_polygon` checks that the point is `{x, x0}` with x the curve's first variable (`::pt`). It then fixes a polynomial p whose root is x0:

- a rational x0 = a/b gives the linear p = b x − a;
- `Infinity` gives p = x, applied to x^dx f(1/x, y) (`bpoly_reverse_x`);
- any other exact value is passed to `MinimalPolynomial`, and its minimal polynomial is used. The polygon is the same at every Galois conjugate, so the embedding does not matter. A value without an exact minimal polynomial, such as a machine real, is `::pt`.

In the field K = Q(α) of a root α of p, `ac_loc_from_bpoly_shift` forms G(u, v) = f(α + u, v) with v = y, unshifted, and `ac_loc_newton_polygon` computes the u-adic valuation of every coefficient c_j(u) of v^j (`ac_poly_val`). `ac_lower_hull` takes the lower convex hull of the points (j, val c_j) by a monotone-chain scan, popping a vertex whenever the cross product is ≤ 0, so collinear interior points are dropped. For consecutive vertices (j_a, i_a), (j_b, i_b) the exponent is s = (i_a − i_b)/(j_b − j_a) and the multiplicity j_b − j_a.

**Data structures.** G is an `AcLoc`: an array of `gr_poly` coefficients in u over the number field `AcNF`. The hull is two `slong` arrays of vertex coordinates. The result is assembled as an Association of `"Vertices"`, `"Exponents"` and `"Multiplicities"`.

**Complexity / limits.** One Taylor shift of f to x0 over Q(x0) and a linear hull scan over deg_y f + 1 points, so the cost is the shift over a field of degree [Q(x0) : Q]. This is the full polygon of f(x0 + u, y) in y itself. It is the first step of the Newton–Puiseux recursion only at the fibre point y0 = 0. Roots tending to a finite y0 ≠ 0 appear together on a horizontal (s = 0) edge, and their own polygon is the one of f(x0 + u, y0 + v), which the singularity and Puiseux engines build internally. Not exposed: the characteristic (edge) polynomials. They are used inside the recursion but not returned.
