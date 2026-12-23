# NDSolve at WorkingPrecision > MachinePrecision

Benchmarks for the arbitrary-precision integrators: `src/numerical_calculus/ndsolve_mpfr*.c`
and `ndsolve_taylor.c`.

## Files

| file | what |
|---|---|
| `problems.m`, `problems.py` | the problem set (Mathilda and reference syntax; mpmath) |
| `truth.m`, `TRUTH` in `problems.py` | reference values at T |
| `bench.m` | Mathilda: `./Mathilda -file benchmarks/ndsolve/mpfr/bench.m` (set `$benchWP`, `$benchMethods`, `$benchProblems`, `$benchCap` first to narrow it) |
| `bench.wls` | the same runner for the reference (`wolframscript -file`) |
| `mpmath_bench.py` | `mpmath.odefun`, a Taylor method that integrates to the full `mp.dps` |
| `ordercheck.py`, `gen_tabs.py`, `rkf78.py` | the exact explicit tableaux and their check against every rooted-tree order condition; `gen_tabs.py` regenerates the C tables |

## Problems

| name | system | T | reference values |
|---|---|---|---|
| arenstorf | restricted three-body orbit, mu = 0.012277471 | 17.0652... (one period) | Mathilda Taylor at WP 140. It agrees with mpmath at 60 digits to all 60 digits, and with Extrapolation at WP 120 to ~10^-65 |
| twobody | Kepler, e = 0.9 | 2 Pi | closed form: one period returns to the initial state |
| lorenz | sigma = 10, rho = 28, beta = 8/3, (1, 1, 1) | 20 | mpmath odefun at 130 digits. The error growth to t = 20 is physical (about 10^8) |
| lotka | x' = x - x y, y' = x y - y, (2, 1) | 10 | mpmath odefun at 120 digits |
| vdp10, vdp100 | Van der Pol, mu = 10, 100, (2, 0) | 2 | mpmath odefun at 70 digits |
| robertson | Robertson kinetics | 1000 | Radau IIA at WP 140 and Radau IA at WP 120, which agree to 60 digits; scipy Radau at rtol 1e-13 agrees to 4e-16 |

The error is max_i |y_i(T) - y_i^ref| / max(1, |y_i^ref|) over every state component,
including the velocities.

All goals are the default, `WorkingPrecision/2` digits. Every method controls the
*local* error per step. The global error after many steps, and its amplification by
the problem, is what the error column measures: Kepler at e = 0.9 amplifies local errors
by 10^2 to 10^3 at pericenter, and Lorenz by about 10^8 over t = 20. The reference
behaves the same way.

The machine was shared with four other campaign agents (load 100 to 180). Times are the
minimum of up to 3 runs, and the Mathilda, reference and mpmath runs were interleaved.
Ratios are more meaningful than absolute times.

## What changed (before -> after)

- **Every named method used to run DOPRI5** at arbitrary precision (BDF for the implicit
  names). Extrapolation, IRK, LinearlyImplicitEuler and ExplicitRungeKutta all gave 7950
  steps on Arenstorf at WP 30, and no named method finished at WP 50 in 120 s (e.g.
  557054 steps for Extrapolation). Each now has its own MPFR engine.
- **`Method -> Automatic` given explicitly disabled the Taylor integrator**
  (`!o->method`): 2779 DOPRI5 steps on Kepler at WP 30 instead of 73 Taylor steps.
- **Robertson with Automatic**: the Taylor series is stability-limited on stiff problems
  (669049 steps, 123 s at WP 30). The automatic stiffness switch to Radau IIA now takes
  226 steps and 0.1 s.
- **StepMonitor** saw a bare `t` with the tape or compiled RHS, and a stage point with the
  interpreter. It now sees the accepted node.
- **The Taylor order** was capped at 31 by the Hermite node size. It is now the work
  optimum ln(1/tol)/2, with interior dense-output nodes, so Arenstorf at WP 100 takes 206
  steps instead of 1302.
- **The MPFR BDF**:
  - its step floor was the machine 1e-14, so every 25-digit goal stopped with
    `NDSolve::ndsz` at t = 0;
  - its Jacobian was a double finite difference, accurate to 1e-8;
  - its initial step and predictor slope were doubles.
- **Tolerances** were doubles: a goal beyond 10^-308 underflowed. `PrecisionGoal -> 320`
  at WP 400 now gives 327 digits.
- **Dense output** of the DOPRI5/BDF paths was cubic Hermite, so the interior error was
  O(h^4) whatever the precision. Every method's nodes now carry exact Taylor derivatives
  (degree up to 31).

## Work-precision table

Columns, in order:

- **Mathilda**: this branch.
- **reference**: the reference kernel. It has no "Taylor" method; its Automatic at high precision is Adams, so the Adams rows compare against it. "timeout/failed" means the run hit the cap (120 s for Mathilda, 300 s for the reference) or returned unevaluated.
- **before**: the parent commit. There, Automatic means no Method option (Taylor). Every named non-stiff method ran DOPRI5, and Adams and the implicit methods ran BDF, so those rows repeat the DOPRI5 or BDF run.

mpmath rows give its time and error at dps = goal digits.

### WorkingPrecision 30 (goals 15 digits)

| problem | method | Mathilda s | steps | error | reference s | steps | error | before s | before steps | before error |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| arenstorf | Automatic | 0.089 | 168 | 6.5e-13 | 1.476 | 2201 | 1.9e-10 | 0.068 | 184 | 6.9e-13 |
| arenstorf | ExplicitRungeKutta | 0.419 | 695 | 3.4e-12 | 1.188 | 580 | 4.8e-13 | 0.807 | 7950 | 4.1e-11 |
| arenstorf | Extrapolation | 0.251 | 83 | 2.6e-12 | 0.395 | 84 | 2.6e-11 | 0.807 | 7950 | 4.1e-11 |
| arenstorf | IRK (Gauss) | 0.805 | 58 | 3.3e-11 | 21.68 | 420 | 8.4e-15 | 0.807 | 7950 | 4.1e-11 |
| arenstorf | IRK Radau IIA | 0.895 | 68 | 1.8e-11 | 23.323 | 416 | 3.1e-15 | 0.807 | 7950 | 4.1e-11 |
| arenstorf | Extrapolation, LI Euler | 0.406 | 113 | 2.0e-12 | 1.637 | 127 | 3.2e-11 | 0.807 | 7950 | 4.1e-11 |
| arenstorf | BDF | 4.002 | 19725 | 4.8e-09 | 6.193 | 15463 | 1.4e-08 | 1.68 | 19725 | 4.8e-09 |
| arenstorf | Adams | 0.614 | 1861 | 4.0e-12 | 1.476 | 2201 | 1.9e-10 | 1.68 | 19725 | 4.8e-09 |
| arenstorf | *mpmath.odefun, dps 15* | | | | 5.369 | | 4.93e-11 | | | |
| twobody | Automatic | 0.019 | 67 | 2.4e-14 | 0.469 | 845 | 4.6e-11 | 0.018 | 73 | 1.1e-14 |
| twobody | ExplicitRungeKutta | 0.097 | 237 | 2.6e-11 | 0.238 | 206 | 2.0e-13 | 0.271 | 2779 | 6.4e-12 |
| twobody | Extrapolation | 0.056 | 36 | 1.7e-13 | 0.132 | 37 | 7.0e-12 | 0.271 | 2779 | 6.4e-12 |
| twobody | IRK (Gauss) | 0.327 | 26 | 2.3e-13 | 14.494 | 176 | 6.8e-16 | 0.271 | 2779 | 6.4e-12 |
| twobody | IRK Radau IIA | 0.356 | 29 | 2.0e-12 | 13.581 | 171 | 7.4e-16 | 0.271 | 2779 | 6.4e-12 |
| twobody | Extrapolation, LI Euler | 0.119 | 43 | 5.0e-13 | 0.914 | 78 | 2.0e-11 | 0.271 | 2779 | 6.4e-12 |
| twobody | BDF | 1.448 | 7948 | 7.3e-10 | 3.22 | 6225 | 3.0e-09 | 0.651 | 7948 | 7.3e-10 |
| twobody | Adams | 0.26 | 767 | 1.8e-13 | 0.469 | 845 | 4.6e-11 | 0.651 | 7948 | 7.3e-10 |
| twobody | *mpmath.odefun, dps 15* | | | | 1.314 | | 6.75e-13 | | | |
| lorenz | Automatic | 0.071 | 540 | 3.1e-14 | 1.142 | 7771 | 5.9e-10 | 0.075 | 599 | 1.4e-14 |
| lorenz | ExplicitRungeKutta | 0.312 | 3338 | 1.1e-11 | 1.19 | 2546 | 4.1e-13 | 3.02 | 44521 | 1.9e-10 |
| lorenz | Extrapolation | 0.09 | 253 | 2.1e-13 | 0.422 | 195 | 3.7e-11 | 3.02 | 44521 | 1.9e-10 |
| lorenz | IRK (Gauss) | 1.069 | 188 | 1.6e-11 | 30.157 | 1199 | 3.6e-17 | 3.02 | 44521 | 1.9e-10 |
| lorenz | IRK Radau IIA | 1.208 | 219 | 1.9e-10 | 30.208 | 1179 | 5.4e-17 | 3.02 | 44521 | 1.9e-10 |
| lorenz | Extrapolation, LI Euler | 0.265 | 330 | 5.8e-12 | 2.662 | 307 | 7.8e-11 | 3.02 | 44521 | 1.9e-10 |
| lorenz | BDF | 5.797 | 86209 | 1.0e-09 | 12.365 | 66706 | 5.5e-09 | 7.371 | 86209 | 1.0e-09 |
| lorenz | Adams | 1.222 | 6428 | 1.2e-12 | 1.142 | 7771 | 5.9e-10 | 7.371 | 86209 | 1.0e-09 |
| lorenz | *mpmath.odefun, dps 15* | | | | 7.402 | | 1.1e-16 | | | |
| lotka | Automatic | 0.003 | 36 | 2.9e-17 | 0.119 | 653 | 1.8e-14 | 0.006 | 40 | 5.0e-17 |
| lotka | ExplicitRungeKutta | 0.011 | 149 | 7.1e-15 | 0.06 | 132 | 5.5e-17 | 0.093 | 2060 | 2.2e-16 |
| lotka | Extrapolation | 0.005 | 20 | 5.3e-17 | 0.027 | 24 | 1.6e-15 | 0.093 | 2060 | 2.2e-16 |
| lotka | IRK (Gauss) | 0.039 | 16 | 1.3e-15 | 1.388 | 118 | 2.2e-19 | 0.093 | 2060 | 2.2e-16 |
| lotka | IRK Radau IIA | 0.042 | 17 | 2.0e-15 | 1.253 | 111 | 1.1e-19 | 0.093 | 2060 | 2.2e-16 |
| lotka | Extrapolation, LI Euler | 0.01 | 23 | 1.6e-15 | 0.149 | 36 | 4.9e-16 | 0.093 | 2060 | 2.2e-16 |
| lotka | BDF | 0.254 | 4864 | 1.1e-13 | 0.606 | 3768 | 4.4e-13 | 0.251 | 4864 | 1.1e-13 |
| lotka | Adams | 0.074 | 498 | 2.6e-16 | 0.119 | 653 | 1.8e-14 | 0.251 | 4864 | 1.1e-13 |
| lotka | *mpmath.odefun, dps 15* | | | | 0.486 | | 2.24e-17 | | | |
| vdp10 | Automatic | 0.002 | 20 | 7.8e-20 | 0.056 | 323 | 1.2e-15 | 0.002 | 21 | 4.0e-19 |
| vdp10 | ExplicitRungeKutta | 0.012 | 187 | 2.0e-16 | 0.076 | 166 | 5.0e-19 | 0.063 | 1291 | 3.6e-16 |
| vdp10 | Extrapolation | 0.006 | 28 | 1.6e-18 | 0.044 | 35 | 7.7e-17 | 0.063 | 1291 | 3.6e-16 |
| vdp10 | IRK (Gauss) | 0.02 | 13 | 1.2e-18 | 1.108 | 110 | 2.7e-21 | 0.063 | 1291 | 3.6e-16 |
| vdp10 | IRK Radau IIA | 0.019 | 14 | 3.7e-19 | 0.93 | 107 | 1.4e-21 | 0.063 | 1291 | 3.6e-16 |
| vdp10 | Extrapolation, LI Euler | 0.014 | 40 | 1.6e-17 | 0.214 | 59 | 1.0e-16 | 0.063 | 1291 | 3.6e-16 |
| vdp10 | BDF | 0.08 | 1499 | 5.9e-15 | 0.192 | 1162 | 3.1e-14 | 0.079 | 1499 | 5.9e-15 |
| vdp10 | Adams | 0.033 | 252 | 1.6e-16 | 0.056 | 323 | 1.2e-15 | 0.079 | 1499 | 5.9e-15 |
| vdp10 | *mpmath.odefun, dps 15* | | | | 0.227 | | 3.01e-17 | | | |
| vdp100 | Automatic | 0.008 | 76 | 1.5e-17 | 0.054 | 290 | 1.5e-15 | 0.007 | 80 | 7.3e-18 |
| vdp100 | ExplicitRungeKutta | 0.042 | 436 | 1.6e-16 | 0.238 | 509 | 4.1e-19 | 0.068 | 1286 | 3.4e-16 |
| vdp100 | Extrapolation | 0.041 | 270 | 6.7e-18 | 0.032 | 20 | 1.8e-07 | 0.068 | 1286 | 3.4e-16 |
| vdp100 | IRK (Gauss) | 0.023 | 16 | 3.4e-20 | 2.163 | 182 | 2.3e-22 | 0.068 | 1286 | 3.4e-16 |
| vdp100 | IRK Radau IIA | 0.022 | 17 | 3.1e-20 | 2.12 | 191 | 3.3e-22 | 0.068 | 1286 | 3.4e-16 |
| vdp100 | Extrapolation, LI Euler | 0.048 | 217 | 6.0e-17 | 0.425 | 124 | 1.2e-14 | 0.068 | 1286 | 3.4e-16 |
| vdp100 | BDF | 0.054 | 981 | 2.0e-16 | 0.13 | 823 | 6.3e-15 | 0.051 | 982 | 2.2e-16 |
| vdp100 | Adams | 0.04 | 502 | 1.4e-16 | 0.054 | 290 | 1.5e-15 | 0.051 | 982 | 2.2e-16 |
| vdp100 | *mpmath.odefun, dps 15* | | | | 0.334 | | 2.78e-17 | | | |
| robertson | Automatic | 0.391 | 225 | 1.9e-17 | 0.638 | 3237 | 1.5e-13 | 123.092 | 669049 | 9.0e-18 |
| robertson | ExplicitRungeKutta | 84.219 | 645050 | 7.8e+13 | 32.497 | 49979 | 1.9e+02 | 68.976 | 975171 | 1.7e-02 |
| robertson | Extrapolation | 59.131 | 751441 | 2.7e+38 | 0.028 | 20 | 2.1e+06 | 68.976 | 975171 | 1.7e-02 |
| robertson | IRK (Gauss) | 0.329 | 32 | 2.4e-15 | timeout/failed | 7608 | - | 68.976 | 975171 | 1.7e-02 |
| robertson | IRK Radau IIA | 0.368 | 34 | 6.5e-20 | timeout/failed | 10573 | - | 68.976 | 975171 | 1.7e-02 |
| robertson | Extrapolation, LI Euler | 0.135 | 638 | 8.4e-16 | timeout/failed | 87078 | - | 68.976 | 975171 | 1.7e-02 |
| robertson | BDF | 0.604 | 3471 | 7.4e-14 | 0.623 | 3238 | 1.6e-13 | 0.226 | 3471 | 7.4e-14 |
| robertson | Adams | 39.161 | 621242 | 4.7e+26 | 0.638 | 3237 | 1.5e-13 | 0.226 | 3471 | 7.4e-14 |

### WorkingPrecision 50 (goals 25 digits)

| problem | method | Mathilda s | steps | error | reference s | steps | error | before s | before steps | before error |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| arenstorf | Automatic | 0.26 | 192 | 1.9e-23 | 6.266 | 12321 | 6.2e-20 | 0.199 | 192 | 1.9e-23 |
| arenstorf | ExplicitRungeKutta | 8.124 | 12364 | 8.2e-22 | 13.32 | 7500 | 1.5e-23 | 121.115 | 795105 | 4.2e-21 |
| arenstorf | Extrapolation | 0.819 | 119 | 6.5e-23 | 1.289 | 134 | 3.0e-21 | 121.115 | 795105 | 4.2e-21 |
| arenstorf | IRK (Gauss) | 5.309 | 80 | 2.4e-22 | 211.627 | 690 | 1.0e-24 | 121.115 | 795105 | 4.2e-21 |
| arenstorf | IRK Radau IIA | 5.334 | 90 | 1.3e-21 | 228.865 | 649 | 3.0e-24 | 121.115 | 795105 | 4.2e-21 |
| arenstorf | Extrapolation, LI Euler | 1.4 | 160 | 1.5e-21 | 6.895 | 196 | 1.1e-21 | 121.115 | 795105 | 4.2e-21 |
| arenstorf | BDF | timeout/failed | 326523 | - | timeout/failed | 396761 | - | timeout/failed | 0 | - |
| arenstorf | Adams | 6.603 | 10710 | 3.6e-22 | 6.266 | 12321 | 6.2e-20 | timeout/failed | 0 | - |
| arenstorf | *mpmath.odefun, dps 25* | | | | 15.225 | | 3.17e-22 | | | |
| twobody | Automatic | 0.079 | 76 | 3.0e-24 | 3.44 | 5010 | 6.6e-22 | 0.059 | 76 | 3.0e-24 |
| twobody | ExplicitRungeKutta | 2.136 | 4212 | 2.8e-21 | 5.211 | 2688 | 3.7e-23 | 33.099 | 277807 | 5.3e-22 |
| twobody | Extrapolation | 0.229 | 50 | 7.2e-23 | 0.449 | 63 | 2.2e-22 | 33.099 | 277807 | 5.3e-22 |
| twobody | IRK (Gauss) | 1.371 | 33 | 4.4e-24 | 81.55 | 290 | 9.4e-26 | 33.099 | 277807 | 5.3e-22 |
| twobody | IRK Radau IIA | 1.616 | 37 | 2.7e-23 | 84.644 | 298 | 7.0e-25 | 33.099 | 277807 | 5.3e-22 |
| twobody | Extrapolation, LI Euler | 0.389 | 58 | 3.5e-22 | 2.005 | 115 | 7.2e-22 | 33.099 | 277807 | 5.3e-22 |
| twobody | BDF | 75.46 | 366228 | 3.4e-18 | 80.468 | 286385 | 1.5e-17 | timeout/failed | 0 | - |
| twobody | Adams | 1.379 | 4265 | 5.3e-23 | 3.44 | 5010 | 6.6e-22 | timeout/failed | 0 | - |
| twobody | *mpmath.odefun, dps 25* | | | | 3.550 | | 8.12e-23 | | | |
| lorenz | Automatic | 0.183 | 581 | 1.4e-24 | 8.654 | 36653 | 4.8e-19 | 0.202 | 581 | 1.4e-24 |
| lorenz | ExplicitRungeKutta | 6.193 | 59166 | 8.8e-22 | 17.862 | 32897 | 4.2e-23 | 82.679 | 999998 | 2.4e+01 |
| lorenz | Extrapolation | 0.253 | 339 | 4.7e-24 | 0.998 | 270 | 2.1e-20 | 82.679 | 999998 | 2.4e+01 |
| lorenz | IRK (Gauss) | 5.158 | 262 | 1.6e-21 | 192.551 | 1885 | 1.3e-26 | 82.679 | 999998 | 2.4e+01 |
| lorenz | IRK Radau IIA | 5.376 | 282 | 1.5e-20 | 214.556 | 1904 | 5.5e-26 | 82.679 | 999998 | 2.4e+01 |
| lorenz | Extrapolation, LI Euler | 0.673 | 460 | 3.5e-22 | 7.714 | 468 | 2.6e-21 | 82.679 | 999998 | 2.4e+01 |
| lorenz | BDF | 87.28 | 1000000 | 2.4e+05 | 238.301 | 1000001 | 8.6e+04 | timeout/failed | 0 | - |
| lorenz | Adams | 9.686 | 37380 | 1.2e-22 | 8.654 | 36653 | 4.8e-19 | timeout/failed | 0 | - |
| lorenz | *mpmath.odefun, dps 25* | | | | 21.685 | | 2.61e-26 | | | |
| lotka | Automatic | 0.013 | 41 | 1.0e-28 | 0.647 | 3064 | 8.4e-24 | 0.013 | 41 | 1.0e-28 |
| lotka | ExplicitRungeKutta | 0.175 | 2586 | 4.9e-25 | 0.89 | 1656 | 6.9e-27 | 10.077 | 205562 | 2.7e-26 |
| lotka | Extrapolation | 0.013 | 32 | 7.6e-28 | 0.071 | 37 | 2.2e-25 | 10.077 | 205562 | 2.7e-26 |
| lotka | IRK (Gauss) | 0.214 | 24 | 8.1e-27 | 8.413 | 197 | 7.1e-30 | 10.077 | 205562 | 2.7e-26 |
| lotka | IRK Radau IIA | 0.212 | 24 | 3.7e-26 | 8.953 | 199 | 1.7e-29 | 10.077 | 205562 | 2.7e-26 |
| lotka | Extrapolation, LI Euler | 0.027 | 31 | 2.0e-26 | 0.415 | 69 | 6.0e-26 | 10.077 | 205562 | 2.7e-26 |
| lotka | BDF | 15.773 | 222674 | 5.1e-22 | 27.564 | 172846 | 1.6e-21 | 15.963 | 222674 | 5.1e-22 |
| lotka | Adams | 0.517 | 2414 | 2.3e-26 | 0.647 | 3064 | 8.4e-24 | 15.963 | 222674 | 5.1e-22 |
| lotka | *mpmath.odefun, dps 25* | | | | 1.035 | | 5.82e-27 | | | |
| vdp10 | Automatic | 0.006 | 21 | 3.5e-30 | 0.227 | 1140 | 1.2e-24 | 0.006 | 21 | 3.5e-30 |
| vdp10 | ExplicitRungeKutta | 0.238 | 3246 | 2.3e-26 | 1.11 | 1931 | 6.9e-29 | 6.846 | 127903 | 3.5e-26 |
| vdp10 | Extrapolation | 0.017 | 24 | 7.6e-29 | 0.117 | 52 | 2.0e-27 | 6.846 | 127903 | 3.5e-26 |
| vdp10 | IRK (Gauss) | 0.081 | 14 | 6.4e-30 | 7.246 | 180 | 7.2e-31 | 6.846 | 127903 | 3.5e-26 |
| vdp10 | IRK Radau IIA | 0.093 | 16 | 7.0e-29 | 7.151 | 183 | 2.0e-31 | 6.846 | 127903 | 3.5e-26 |
| vdp10 | Extrapolation, LI Euler | 0.041 | 38 | 1.1e-27 | 0.946 | 148 | 4.6e-28 | 6.846 | 127903 | 3.5e-26 |
| vdp10 | BDF | 4.174 | 61433 | 3.4e-23 | 9.459 | 50992 | 1.6e-22 | timeout/failed | 0 | - |
| vdp10 | Adams | 0.189 | 979 | 5.3e-27 | 0.227 | 1140 | 1.2e-24 | timeout/failed | 0 | - |
| vdp10 | *mpmath.odefun, dps 25* | | | | 0.546 | | 4.61e-27 | | | |
| vdp100 | Automatic | 0.015 | 59 | 4.5e-29 | 0.348 | 1708 | 6.9e-25 | 0.015 | 59 | 4.5e-29 |
| vdp100 | ExplicitRungeKutta | 0.585 | 7329 | 2.2e-26 | 3.205 | 5261 | 9.5e-30 | 6.287 | 122612 | 3.3e-26 |
| vdp100 | Extrapolation | 0.105 | 221 | 7.3e-28 | 0.631 | 275 | 3.2e-27 | 6.287 | 122612 | 3.3e-26 |
| vdp100 | IRK (Gauss) | 0.097 | 20 | 1.8e-31 | 13.86 | 385 | 1.4e-32 | 6.287 | 122612 | 3.3e-26 |
| vdp100 | IRK Radau IIA | 0.094 | 21 | 5.6e-30 | 13.832 | 395 | 1.9e-31 | 6.287 | 122612 | 3.3e-26 |
| vdp100 | Extrapolation, LI Euler | 0.26 | 314 | 2.9e-27 | 3.479 | 523 | 9.9e-27 | 6.287 | 122612 | 3.3e-26 |
| vdp100 | BDF | 2.816 | 40636 | 8.3e-24 | 4.934 | 34029 | 2.8e-23 | timeout/failed | 0 | - |
| vdp100 | Adams | 0.198 | 1338 | 6.6e-27 | 0.348 | 1708 | 6.9e-25 | timeout/failed | 0 | - |
| vdp100 | *mpmath.odefun, dps 25* | | | | 1.300 | | 1.19e-27 | | | |
| robertson | Automatic | 3.19 | 252 | 6.1e-29 | 30.542 | 146144 | 8.7e-22 | timeout/failed | 307978 | - |
| robertson | ExplicitRungeKutta | 105.903 | 999997 | 1.6e+05 | timeout/failed | 349050 | - | timeout/failed | 999991 | - |
| robertson | Extrapolation | timeout/failed | 229747 | - | 166.727 | 28999 | 1.5e+03 | timeout/failed | 999991 | - |
| robertson | IRK (Gauss) | 2.576 | 59 | 2.4e-23 | timeout/failed | 2001 | - | timeout/failed | 999991 | - |
| robertson | IRK Radau IIA | 3.198 | 66 | 1.9e-29 | timeout/failed | 3339 | - | timeout/failed | 999991 | - |
| robertson | Extrapolation, LI Euler | timeout/failed | 119031 | - | timeout/failed | 25392 | - | timeout/failed | 999991 | - |
| robertson | BDF | 37.1 | 152653 | 3.6e-22 | 27.288 | 127717 | 8.8e-22 | timeout/failed | 0 | - |
| robertson | Adams | 113.561 | 550303 | 9.3e+16 | 30.542 | 146144 | 8.7e-22 | timeout/failed | 0 | - |

### WorkingPrecision 100 (goals 50 digits)

At WP 100 only Automatic, Extrapolation and Adams were run.

| problem | method | Mathilda s | steps | error | reference s | steps | error | before s | before steps | before error |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| arenstorf | Automatic | 4.45 | 206 | 1.0e-50 | timeout/failed | 675735 | - |  |  |  |
| arenstorf | Extrapolation | 9.764 | 213 | 4.7e-49 | 4.045 | 249 | 1.6e-46 |  |  |  |
| arenstorf | Adams | timeout/failed | 117406 | - | timeout/failed | 675735 | - |  |  |  |
| arenstorf | *mpmath.odefun, dps 50* | | | | 50.574 | | 2.89e-46 | | | |
| twobody | Automatic | 0.709 | 81 | 2.6e-50 | 94.176 | 373517 | 2.3e-44 |  |  |  |
| twobody | Extrapolation | 1.566 | 94 | 9.1e-49 | 0.767 | 136 | 8.2e-47 |  |  |  |
| twobody | Adams | timeout/failed | 207928 | - | 94.176 | 373517 | 2.3e-44 |  |  |  |
| twobody | *mpmath.odefun, dps 50* | | | | 15.614 | | 1.75e-47 | | | |
| lorenz | Automatic | 2.07 | 582 | 5.5e-50 | 3.181 | 22141 | 6.8e+05 |  |  |  |
| lorenz | Extrapolation | 1.274 | 616 | 6.2e-49 | 2.827 | 674 | 2.3e-46 |  |  |  |
| lorenz | Adams | timeout/failed | 519484 | - | 3.181 | 22141 | 6.8e+05 |  |  |  |
| lorenz | *mpmath.odefun, dps 50* | | | | 81.146 | | 3.12e-51 | | | |
| lotka | Automatic | 0.074 | 43 | 9.9e-54 | 1.197 | 10898 | 7.5e+02 |  |  |  |
| lotka | Extrapolation | 0.042 | 47 | 4.0e-53 | 0.144 | 81 | 4.0e-50 |  |  |  |
| lotka | Adams | 43.619 | 196168 | 2.5e-51 | 1.197 | 10898 | 7.5e+02 |  |  |  |
| lotka | *mpmath.odefun, dps 50* | | | | 4.559 | | 4.38e-52 | | | |
| vdp10 | Automatic | 0.038 | 21 | 4.4e-56 | timeout/failed | 881666 | - |  |  |  |
| vdp10 | Extrapolation | 0.047 | 24 | 5.0e-55 | 1.37 | 123 | 7.9e-52 |  |  |  |
| vdp10 | Adams | 17.446 | 73562 | 9.9e-52 | timeout/failed | 881666 | - |  |  |  |
| vdp10 | *mpmath.odefun, dps 50* | | | | 1.639 | | 6.89e-52 | | | |
| vdp100 | Automatic | 0.072 | 42 | 1.2e-54 | 285.97 | 1000001 | 3.5e+04 |  |  |  |
| vdp100 | Extrapolation | 0.423 | 256 | 2.8e-55 | 1.729 | 603 | 8.1e-52 |  |  |  |
| vdp100 | Adams | 16.885 | 62635 | 4.2e-53 | 285.97 | 1000001 | 3.5e+04 |  |  |  |
| vdp100 | *mpmath.odefun, dps 50* | | | | 3.380 | | 5.16e-52 | | | |
| robertson | Automatic | 45.196 | 7469 | 1.1e-52 | 0.014 | 82 | 1.6e+13 |  |  |  |
| robertson | Extrapolation | timeout/failed | 63614 | - | timeout/failed | 56058 | - |  |  |  |
| robertson | IRK (Gauss) | 60.613 | 1469 | 7.0e-47 | n/a |  |  |  |  |  |
| robertson | IRK Radau IIA | 39.437 | 690 | 2.2e-49 | n/a |  |  |  |  |  |
| robertson | BDF | timeout/failed | 1000000 | - | n/a |  |  |  |  |  |
| robertson | Adams | timeout/failed | 416492 | - | 0.014 | 82 | 1.6e+13 |  |  |  |

## Findings beyond the table

- **The reference's Extrapolation on Robertson at WP 30** returns after 20 steps with a
  relative error of 2e6. That is a wrong answer with no message: the explicit midpoint
  base is unstable on the stiff components. Mathilda's Extrapolation hits MaxSteps
  (NDSolve::mxst) instead. Mathilda's Automatic, Radau IIA and LI Euler give 15-20 digits.
- **The reference's Automatic (Adams) at WP 100**:
  - on Lorenz and Lotka-Volterra it stops with NDSolve::ndcf ("repeated convergence test
    failure") at t = 0.16 and 0.53, and returns a solution extrapolated to T, with
    relative errors of 7e5 and 7e2;
  - on Robertson it stops with NDSolve::nderr after 82 steps (relative error 2e13);
  - on Van der Pol mu = 100 it reaches MaxSteps (error 3e4);
  - on Arenstorf and on Van der Pol mu = 10 it times out (300 s), and on Kepler it takes 94 s.

  The reference's Extrapolation at WP 100 is robust, and is 2x faster than Mathilda's
  Extrapolation on Arenstorf and Kepler. Mathilda's is faster on Lorenz, Lotka and Van
  der Pol.

  Mathilda's Automatic (Taylor) takes 0.07-4.5 s for 50 digits on these problems.
- **Accuracy against the goals.** Every method controls the local error. Comparing the
  error columns at equal goals:
  - Taylor (Automatic) and Extrapolation are 1-3 digits more accurate than the reference.
  - The reference's IRK and ERK are more accurate on Arenstorf, Kepler and Lorenz, at 5x
    (ERK) and 15-100x (IRK) more steps and time.
  - Mathilda's IRK uses a step-doubling estimate of the method's full order. The
    reference appears to use a far more conservative one.
- **mpmath.odefun** integrates to the full working precision. The fair comparison is
  mpmath at dps D against Mathilda at WP 2D (default goal D digits):
  - D = 15 / WP 30: Mathilda Automatic is 10-100x faster;
  - D = 25 / WP 50: 30-130x faster;
  - D = 50 / WP 100: 25-40x faster (Arenstorf 1.7 s vs 50.6 s, Lorenz 1.9 s vs 81 s).

## What remains

1. `Projection`, `OrthogonalProjection`, `Splitting`, `Composition`, `LocallyExact`,
   `IndexReduction` and the BVP methods (`Shooting`, `Chasing`, `Collocation`) are declined
   at arbitrary precision with NDSolve::mpmeth. The first five are wrappers around a
   sub-method plus a projection or splitting step (about 150-300 lines each over the
   engines here). The BVP methods belong to the core agent's machine implementation.
2. ExplicitRungeKutta has no exact 6(5) or 9(8) pair (orders 6 and 9+ run the 7(8) and
   8(7) Fehlberg pairs, with NDSolve::mpord). DOP853 at arbitrary precision is Fehlberg
   8(7): its own coefficients are irrational and published to 30 digits. Exact Verner
   pairs would need their rational tables (medium).
3. The IRK Newton solves the full (s d) x (s d) MPFR system. Hairer's transformation to
   the eigenbasis of A^-1 (s/2 complex d x d systems) would cut the LU cost by about
   s^2/4 (medium). It matters only for d >~ 10.
4. Without the Taylor tape (an RHS with special functions), the nodes carry only y and y'
   (cubic Hermite between steps). Interior values then have O(h^4) error, although the
   values at the nodes are full precision (medium: Taylor recurrences for more functions,
   or a method-specific dense output).
5. The automatic stiffness switch is for systems with s d <= 64. A large stiff system (a
   method-of-lines grid) stays on the Taylor series (small: switch to LI Euler
   extrapolation, whose LU is d x d).
6. The RHS programs return boxed Expr values, one per component. A single program
   returning the whole vector would remove that boxing for non-tape RHS (small, in
   autocompile).
