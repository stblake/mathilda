# Simplify: a conjunction of order relations is not merged under assumptions

Found while fixing issue #260 (2026-12-29). The piecewise stage of Integrate
routes around it: `pw_tidy_condition` does `Simplify` without assumptions,
then `Refine` with them.

    Simplify[1 < t && 2 < t]          -->  t > 2
    Simplify[1 < t && 2 < t, t > 0]   -->  1 < t && 2 < t      (expected t > 2)

Fix direction: Simplify with assumptions should still apply the
assumption-free relational merging (the transformation the plain call uses)
before or alongside the assumption-driven rewrites.

Run `./Mathilda -file tasks/simplify_assumed_conjunction/repro.m`.
