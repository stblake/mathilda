# Reduce: relations on Im/Re/Abs of a complex variable force it real

Found while fixing issue #261 (2026-12-29). Solve now routes around it
(`solve_family_constrained` runs ahead of the Reduce routes). Reduce itself is
still wrong:

    Reduce[Exp[x] == 1 && -10 < Im[x] < 10, x]   -->  x == 0

The correct answer is `x == -2 I Pi || x == 0 || x == 2 I Pi`. A relation
forces a variable real only when the variable appears algebraically in it, as in
`0 <= x`. `Im[x]`, `Re[x]` and `Abs[x]` are real for every complex `x`, so a
relation on them constrains `x` without making it real.

Fix direction: in Reduce's classification of conjuncts, treat a variable that
occurs only inside Re/Im/Abs/Arg in the relations as complex. Then solve the
equation over the Complexes and intersect its families with the relations
(see `solve_family_constrained` in `src/solve/solve.c`).

Run `./Mathilda -file tasks/reduce_complex_relations/repro.m`.
