---
references:
  - "B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123."
  - "J. Böhm, W. Decker, S. Laplagne, G. Pfister, Local to global algorithms for the Gorenstein adjoint ideal of a curve, arXiv:1505.05040."
  - "M. van Hoeij, Rational parametrizations of algebraic curves using a canonical divisor, J. Symbolic Comput. 23 (1997) 209-227."
source: src/alg_curves/ac_diff.c
---
**Algorithm.** Brill–Noether adjoints. `prop_differentials` reads the genus through the `"Genus"` property, which also enforces absolute irreducibility. Genus 0 returns `{}` at once. Otherwise `adjoint_space` lists the monomials x^i y^j of total degree ≤ d − 3 in graded order and collects linear conditions on their coefficients:

1. `ac_walk_singular_points` visits each Galois class of singular points of the projective closure: affine ones, and those on the line at infinity in the charts F(t, 1, z) and F(1, y, z). Smooth points impose no condition when deg P ≤ d − 3.
2. At each class, `diff_sing` takes the chart polynomial G and its derivative G_v. `ac_branches_at_point` then enumerates the Duval branches u = u0 + γT^e, v = v0 + v(T) at precision 2δ + R + 2 in T. This bound comes from v_T(G_v) ≤ Σ_i r_i = 2δ + R, where r_i is a root's row of contact orders.
3. `diff_branch` evaluates G_v along the branch (`ac_series_eval_bpoly`), reads its valuation w, and imposes the conductor condition v_T(P_chart) ≥ w − (e − 1). P_chart is P homogenised to degree d − 3 and restricted to the chart. `ac_form_rows` writes the vanishing of the first w − (e − 1) series coefficients as rational rows (`acq_add_field_equation`, [F : Q] rows per field equation), so one branch per Galois class suffices.
4. `acq_nullspace` returns a basis of the solution space in reduced form with integral coefficients. Its dimension is checked against the genus (`::intern` on a mismatch). Each column becomes P_k, and the output is P_k/f_y with f_y = `ac_bpoly_deriv_y`. The list is cached in `AC_SLOT_DIFFERENTIALS`.

`c["AdjointPolynomials", m]` (`prop_adjoints`) runs the same conditions for any degree m, and the Riemann–Roch code reuses them through `ac_adjoint_conditions`.

**Data structures.** Monomials are two `slong` arrays (`mi`, `mj`) in graded order. The conditions accumulate in an `AcQRows`, a dense rational row matrix, which `acq_compress` can reduce to its RREF rows. The `DiffCtx` carries the current chart and G_v as an `ac_bpoly_t`. Branch series are `gr_poly` over the class's `AcNF` number field.

**Complexity / limits.** The cost is one singular-point walk plus one exact nullspace over Q with (d − 1)(d − 2)/2 columns and Σ(2δ_P) rows, counted with field degrees. That is small next to the genus walk for most curves (Fermat sextic: about 1 ms). The basis is not normalised: it is the reduced nullspace in the monomial basis. `PeriodMatrix` integrates exactly this basis over a homology basis, and `c["RiemannMatrix"]` gives the normalised Ω = A⁻¹B. Curves that are not absolutely irreducible give `::absirr` from the genus check, reported under `AlgebraicCurveGenus`.
