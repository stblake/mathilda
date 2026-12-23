# NDSolve core area: events, DAEs, delay equations, BVPs, InterpolatingFunction, parametric solves

This directory holds three versions of the same cases:
- `core.m` for Mathilda: `./Mathilda -file benchmarks/ndsolve/core/core.m`;
- `core.wls` for the reference: `wolframscript -file ...`;
- `core.py` for scipy: `benchmarks/.venv/bin/python -I ...`.

**How the numbers were taken.** All three ran back to back on 2026-12-23 on a loaded 16-core machine, with every solver at its default goals unless stated. Errors are measured against these oracles:
- closed forms;
- scipy DOP853 or Radau at rtol 1e-12/1e-13, recorded as literals: Robertson y1(4e5) = 0.0049382745209800615, pendulum x(10) = -0.811586446191233;
- the reference's value where no independent oracle exists (marked *ref*).

Mathilda times are the minimum of 3 runs. Mathilda does not memoize NDSolve: a perturbed copy of the same call times the same.

| case | Mathilda error | time | reference error | time | scipy error | time |
|---|---|---|---|---|---|---|
| E1 bouncing ball, 4 bounce times | 5.3e-15 | 0.37 ms | 9.0e-10 | 4.0 ms | 4.6e-14 (DOP853, 1e-8, terminal + restart) | 6.4 ms |
| E2 zeros of Sin[50 t] on [0,1] (15) | **15 of 15**, 3e-16 | 0.52 ms | 5 of 15 | — | 1 of 15 | 1.6 ms |
| E3 event on y' (y'' = -y) | 6.3e-10 | 0.37 ms | 4.6e-8 | 2.4 ms | 2.5e-9 | 6.2 ms |
| D1 Robertson DAE to 4e5 (AG 14) | 7.8e-8 rel | 4.3 ms | 5.8e-8 | 1562 ms | 1.1e-10 (Radau on the ODE form, rtol 1e-8) | 599 ms |
| D2 index-3 pendulum, x(10) | 1.5e-7 | 4.4 ms | 5.4e-8 | 2062 ms | 3.6e-9 (angle ODE) | 5.7 ms |
| D3 implicit y' + Sin[y'] == y | 9.7e-8 *ref* | 5.5 ms | — | 49 ms | — | — |
| L1 y' = -y(t-1), y(3) = -1/6 | 1.9e-16 | 0.19 ms | 2.7e-8 | 1.9 ms | (no DDE solver) | — |
| L2 neutral DDE | 5.2e-8 *ref* | 0.36 ms | — | 3.9 ms | — | — |
| L3 Mackey-Glass y(20), vs its own PG 13 run | 9.3e-7 | 1.1 ms | 1.7e-7 | 25 ms | — | — |
| B1 y'' = -y, Automatic | 3.4e-12 | 1.1 ms | 1.8e-8 | 55 ms | 7.5e-11 (solve_bvp 1e-8) | 10.8 ms |
| B1 Shooting / Chasing | 7.4e-10 / 1.7e-10 | 2.6 / 0.32 ms | 1.8e-8 / 3.5e-8 | 62 / 3.0 ms | | |
| B2 y'' = 400 y on [0, 10], y(9.9) | 1.1e-12 (collocation) | 19 ms | **2.9e70 (Automatic and Shooting, berr)** | 12.6 s | 1.1e-13 | 50 ms |
| B2 Shooting | `bvill`, unevaluated | 57 ms | 2.9e70 | 8.8 s | | |
| B2 Chasing | 2.4e-9 | 1.1 ms | 1.5e-9 | 48 ms | | |
| B3 Bratu, lower branch | 8.1e-9 | 0.82 ms | *ref* | 1446 ms | 8.1e-9 | 10.2 ms |
| B4 periodic y'' = y + Sin[2t] | 9.3e-13 | 8.8 ms | 1.3e-8 | 1438 ms | 3.0e-12 | 24.8 ms |
| I1 InterpolatingFunction on 1e6 packed points | 1.2e-8 | 318 ms | 1.3e-7 | 3544 ms | 4.1e-8 (dense_output) | 415 ms |
| I2 its derivative on 1e6 points | 1.2e-8 | 658 ms | **1.3e-4** | 3390 ms | — | — |
| P1 20-value parameter sweep of y' = a y | 3.0e-8 | 3.8 ms | 3.2e-7 | 0.3 ms (cached) | 4.1e-8 | 28 ms |
| P2 sensitivity d y(1)/da at a = 2 | 2.6e-8 | 0.76 ms | 2.4e-5 | 0.03 ms (cached) | — | — |

**Before this work, at v0.7385:**
- E2 found 5 of 15 zeros.
- D1, D2, D3, L1–L3 and P1–P2 were not supported. D1 and D2 gave `nodeqs` or `bvfail`, L1–L3 gave `bvfail`, and P1–P2 were unevaluated.
- B1 had no Chasing and no Collocation.
- B2 gave 6e27 for y(5) ≈ 2.7e-44, with no message, under Automatic and Shooting alike.
- B4 had only shooting.

**Compile cliffs.** `NDSolve`CompileStatistics[]` counts how many right-hand sides fell back to the interpreter. Over the 26 right-hand-side forms in `cliffs.m` there were 7 cliffs before this work and 1 after:
- the 7: `If`, `Piecewise`, `Which` and a Boolean `If` (integer-valued results), `g[x_?NumericQ]` user functions, a vector `m.y + {Sin, Cos}` that `Plus` threaded early (it failed outright), and `Clip`;
- the 1 left: `Clip`, which has no machine lowering in `Compile[]`.
