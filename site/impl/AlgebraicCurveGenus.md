---
references:
  - "D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154."
  - "B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123."
source: src/alg_curves/ac_singular.c
---
**Algorithm.** Two independent methods, both built on the exact Newton–Puiseux engine (`ac_local.c`). `prop_genus`, for `Method -> Automatic`, runs both and returns the genus only when they agree. A disagreement is `::intern`. Each method first calls `require_abs_irred`, which reads the `"AbsolutelyIrreducibleQ"` property, and stops with `::absirr` if it is not `True`.

- `genus_riemann_hurwitz` (``AlgebraicCurveGenus`RiemannHurwitz``, `prop_genus_rh`) calls `curve_walk` with only ramification requested. For each irreducible factor p of D(x) = disc_y(f)·lc_y(f), `fibre_walk` analyses the finite multiple roots of f(α, y) and, when at least two roots escape (deg f(α, y) ≤ n − 2), the fibre at y = ∞ (`ac_loc_from_bpoly_inf`: v^n f(α, 1/v)). The local ramification Σ(e − 1) counts deg p times. A factor dividing the discriminant once and not lc_y(f) is a simple branch point and adds deg p with no field arithmetic. The fibre over x = ∞ is the same walk applied to x^dx f(1/x, y) at x = 0. Then g = R/2 − n + 1, from 2g − 2 = −2n + R.
- `genus_plucker` (``AlgebraicCurveGenus`Plucker``, `prop_genus_plucker`) calls `curve_walk` with only singular points requested: the affine ones, plus those on the line at infinity found in the charts F(t, 1, z) and F(1, y, z). It takes g = (d − 1)(d − 2)/2 − Σ deg p · deg r · δ over the singular classes (see `AlgebraicCurveSingularities`).

The method heads are registered with `ac_register_method`, so `Method -> "RiemannHurwitz"`, the head ``AlgebraicCurveGenus`RiemannHurwitz`` and `c["Genus", Method -> "RiemannHurwitz"]` all reach the same function. `"GenusCertificate"` (`prop_genus_routes`) returns both values without comparing them.

**Data structures.** One `AcWalk` per run, holding the accumulated ramification, n = deg_y f, the total degree d and the list of singular classes. Number fields are `AcNF` objects (FLINT `gr` over `nf`), with towers collapsed to one simple field by `ac_nf_extend`. Only the `Automatic` value is cached, in `AC_SLOT_GENUS`.

**Complexity / limits.** For a generic curve almost every factor of the discriminant is simple, and the genus costs one discriminant and one factorisation over Q. A smooth sextic takes under 1 ms. Singular fibres cost a Newton–Puiseux recursion over their residue fields. On the benchmark curves y² = x¹⁰¹ + 1 and y⁵⁰ = x⁴⁹ + 1, the dominant cost was once the absolute-irreducibility test. That test now uses a smooth or unibranch rational point as a certificate when one exists (59 ms for y² = x¹⁰¹ + 1). The two methods share only the local engine and the discriminant factorisation, so a bug in the δ bookkeeping or in the ramification count shows up as a disagreement. The result is the geometric genus. Curves that are not absolutely irreducible give `::absirr`, and coefficients must be rational.
