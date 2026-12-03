---
references:
  - "W. Fulton, Algebraic Curves: An Introduction to Algebraic Geometry, W. A. Benjamin 1969 (reprinted 2008), ch. 8 (divisors, the Brill-Noether residue theorem, Riemann-Roch)."
  - "J. Böhm, W. Decker, S. Laplagne, G. Pfister, Local to global algorithms for the Gorenstein adjoint ideal of a curve, arXiv:1505.05040."
  - "M. van Hoeij, Rational parametrizations of algebraic curves using a canonical divisor, J. Symbolic Comput. 23 (1997) 209-227."
  - "D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154."
source: src/alg_curves/ac_divisor.c
---
**Algorithm.** The Brill–Noether residue theorem (as in Haché's algorithm and Singular's `brnoeth`), not Hess's ideal-theoretic method. `prop_rr` accepts a `CurveDivisor` of the same curve (`::curve` otherwise) or an Association of places, parsed by `places_parse` with the same validation as `CurveDivisor`. `rr_basis` reads the genus (absolute irreducibility is required) and returns `{}` at once for deg D < 0. Otherwise, for m = d − 3, d − 2, … (up to d + deg D⁺ + 8), it tries:

1. Denominator. Collect the adjoint conditions of degree m (`ac_adjoint_conditions`, the conductor conditions at every singular point, shared with `HolomorphicDifferentials`). Add, for each place P with D(P) > 0, vanishing to order D(P) along its branch (`rr_place_rows`, which at a unibranch singular place adds the conductor exponent v_T(G_v) − (e − 1)). Take the nullspace. `quotient_columns` discards the multiples f·x^a y^b and picks the first remaining solution as B, an adjoint form of degree m, not divisible by f, with div(B) ≥ D⁺.
2. Numerators. `ac_common_branches` enumerates every Duval branch of the curve at every point of C ∩ B, affine and at infinity. At each, `rr_common_branch` imposes v_T(A) ≥ v_T(B) − D(P). Places of D⁻ where B does not vanish get the condition v(A) ≥ −D(P) through `rr_place_rows`. All conditions are exact rational rows ([F : Q] rows per number-field equation).
3. Quotient. The solutions A are reduced modulo the forms f·x^a y^b of degree ≤ m (`quotient_columns`, one incremental exact semi-echelon basis `QEchelon`). Each surviving A gives `Cancel[A/B]`.
4. Certificate. If deg D > 2g − 2, the dimension must be deg D − g + 1 (Riemann–Roch), or the call gives `::intern`.

The adjoint series of degree m ≥ d − 3 is complete (Noether's theorem), so L(D) = {A/B} modulo f is exact at the first m where a suitable B exists.

**Data structures.** Monomials of degree ≤ m in graded order (`mi`, `mj`, with `mono_index` giving the position of x^i y^j). Conditions accumulate in an `AcQRows` dense rational matrix, and nullspaces come back as `fmpq_mat`. B is stored in all three charts (`Baff`, `BY`, `BX`, via `ac_charts_at_infinity_deg`) so it can be evaluated along branches at infinity. The quotient by f uses `QEchelon`, rows with a unit pivot, grown one vector at a time.

**Complexity / limits.** The linear algebra has (m + 1)(m + 2)/2 unknowns, with m ≈ d + deg D⁺. The incremental echelon replaced a full RREF per candidate, which took l(60P) on an elliptic curve from 7.5 s to 0.1 s. Branch expansions over C ∩ B run over the residue fields of those intersection points, which can be large when B is generic. Supported places are rational points that carry one place, smooth or unibranch singular. When deg D ≤ 2g − 2 the dimension is not checked against a formula (it depends on the points, as for Weierstrass gaps), and correctness rests on the exactness of the construction. `::fail` means no suitable B turned up in the degree search or a local computation failed.
