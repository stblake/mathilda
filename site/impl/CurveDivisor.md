---
references:
  - "W. Fulton, Algebraic Curves: An Introduction to Algebraic Geometry, W. A. Benjamin 1969 (reprinted 2008), ch. 8 (divisors, the Brill-Noether residue theorem, Riemann-Roch)."
  - "D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154."
source: src/alg_curves/ac_divisor.c
---
**Algorithm.** `builtin_curve_divisor` takes the curve through `ac_curve_from_args` (object or `f, {x, y}`) and the divisor as an Association or a list of rules. `places_parse` validates each entry:

1. `place_parse` reads `{x0, y0}` or `{x0, y0, z0}` with rational entries (`::pt`), normalises the projective point to `{x, y, 1}`, `{t, 1, 0}` or `{1, 0, 0}`, and records its chart (z = 1, y = 1 or x = 1) and chart coordinates.
2. `place_on_curve` evaluates the homogenised F (`ac_bpoly_homogenize`) at an integral representative (`::notpt` if nonzero) and its three partial derivatives, to decide smoothness.
3. A singular point is accepted only if `place_branch_count`, which counts Duval branches through it in its chart with `ac_branches_at_point`, finds exactly one place (`::sing` otherwise). Such a place is flagged so that Riemann–Roch adds its conductor exponent.
4. Repeated points are merged by adding multiplicities.

`div_canonical` then drops zero multiplicities, sorts the keys with `KeySort`, and returns `CurveDivisor[canonical curve, assoc]`. A canonical divisor evaluates to itself. On first use `div_install_rules` installs two UpValues on `CurveDivisor`: D1 + D2 → `Merge[{a, b}, Total]`, and n D → `Map[n # &, a]`. D1 − D2 follows from these as D1 + (−1)·D2. Property access `D["name"]` is handled by `ac_divisor_apply`. `"Degree"`, `"EffectiveQ"`, `"Support"` and `"Curve"` read the Association directly. `"RiemannRochBasis"` and `"Dimension"` re-parse the places and call `rr_basis` (see `RiemannRochBasis`).

**Data structures.** A place is an `AcPlace`: normalised projective coordinates X, Y, Z as `fmpq`, the chart, the chart coordinates (u0, v0), the multiplicity and a singular flag. The divisor itself is the expression `CurveDivisor[c, <|{X, Y, Z} -> m, ...|>]`. There is no separate cache. Arithmetic is ordinary rule rewriting on Associations, and the result is re-canonicalised when it evaluates.

**Complexity / limits.** Validation is one polynomial evaluation per point, plus a branch count at singular points. Only rational points that carry a single place are representable. Places at algebraic points, and individual branches of a node or another multi-branch singularity, are not supported yet. These need places given by Galois orbits or by Puiseux branches. The UpValues match only divisors of syntactically the same canonical curve, so divisors of different curves stay unevaluated sums.
