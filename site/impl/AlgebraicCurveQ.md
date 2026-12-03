---
references:
  - "B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123."
source: src/alg_curves/ac_object.c
---
**Algorithm.** `builtin_algebraic_curve_q` checks the argument count, then tests the argument structurally with `ac_is_curve_expr`: the head `AlgebraicCurve` with a polynomial and a list of variables. A structural match that is already in the invariant cache is a validated canonical curve, so `ac_cache_contains` answers `True` from one hash probe. Otherwise it reruns `ac_canonicalize`, the constructor's validation (variable list, polynomial over Q, homogeneity for a projective form, positive y-degree, irreducibility over Q), with the package flag `ac_quiet` set. It answers `True` only if canonicalisation succeeds and returns an expression structurally equal to the argument, so a valid but non-canonical spelling, such as one with integer content, is `False`.

**Data structures.** No state of its own. It reads the `AcCurve` cache shared by the whole package. A successful revalidation inserts the curve into that cache, which makes later tests and property queries on the same object hash probes.

**Complexity / limits.** O(1) on a cached curve, and one factorisation over Q otherwise. `ac_quiet` is passed to `mth_message_v` as the funnel's internal-probe mute, so the messages of the probe are suppressed for the screen and for `Check` alike. Messages issued while the argument itself evaluates, before `AlgebraicCurveQ` runs, are not affected. The test is about validity of the object. Absolute irreducibility is not required and has its own property.
