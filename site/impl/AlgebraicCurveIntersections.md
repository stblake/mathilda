---
references:
  - "W. Fulton, Algebraic Curves: An Introduction to Algebraic Geometry, W. A. Benjamin 1969 (reprinted 2008), ch. 3."
  - "D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154."
  - "B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123."
source: src/alg_curves/ac_intersect.c
---
**Algorithm.** `prop_intersections` reads the second argument as another curve in the same variables (`::vars` otherwise) or as any nonconstant rational polynomial g (`ac_bpoly_from_expr`, `::poly` otherwise), and calls `intersections`:

1. A common component is detected by `fmpz_mpoly_gcd` of positive degree (`::comp`).
2. Affine points. R(x) = Res_y(f, g) (`ac_bpoly_resultant_y`) is factored over Q. For each irreducible factor p, `ix_fibre_ex` works in K0 = Q(α), α a root of p. It takes h = gcd(f(α, y), g(α, y)) over K0 (all of f(α, y) when x − α divides g) and factors h over K0. Each factor r is a class of common points (α, y0). Its multiplicity is I_P = Σ over the places of f at P of v_T(g(x(T), y(T))), the order of g along each Duval branch from `ac_branches_at_point` (`ix_branch`). A class of `count` conjugate places contributes count · v_T.
3. Shortcut. If (0 : 1 : 0) does not lie on both curves (one of them has y-degree equal to its total degree), the order of α in Res_y(f, g) is the sum of I_P over the affine common points with x = α (Fulton, §3.3). When h has a single linear factor, there is one such point and I_P is that order, with no series expansion. This took two general nonics from 19 s to 0.9 s.
4. Points at infinity. `ac_charts_at_infinity` builds the charts F(t, 1, z) and F(1, y, z) of both curves, and the same fibre analysis runs over z = 0. The x = 1 chart is restricted to y = 0, so that (1 : 0 : 0) is not counted twice.
5. Coordinates come from `ac_class_coordinates` as exact projective triples (via `qqbar`), one Association per conjugate point.
6. Certificate: the multiplicities, summed with conjugates, must equal deg f · deg g (Bézout), or the call gives `::intern`.

**Data structures.** Both curves are `ac_bpoly_t` (dense in y over `fmpz_poly`). Fibre computations run in `gr_poly` over the number fields `AcNF`, extended by `ac_nf_extend` for a nonlinear factor r. Results accumulate in an `IxOut` (the list of Associations and the running Bézout total). The same fibre walker, called with a callback (`ac_common_branches`), hands every branch of f at every common point to the Riemann–Roch code.

**Complexity / limits.** The cost is one bivariate resultant and its factorisation over Q, then, at points not covered by the shortcut, Puiseux expansions of f to precision d1·d2 + 2 over the residue fields of the common points. Exact throughout, and certified by Bézout. Branches are taken on the first curve. The second argument need not be irreducible, so a reducible g gives the sum of the intersections with its components. Curves must have rational coefficients and the same variable names.
