# NDSolve: method of lines and finite elements

Three scripts on the same problems and the same discretisation:

- `mol_mathilda.m` — `./Mathilda -file benchmarks/ndsolve/mol/mol_mathilda.m`
  (set `molcases = {"bruss1d", ...}` and `Get` it to run a subset);
- `mol_reference.wls` — the same file for `wolframscript -file`;
- `mol_scipy.py` — the baseline: numpy finite differences with the same Fornberg
  stencils (central inside, shifted one-sided near an end, Dirichlet ends
  eliminated, Neumann ends through the one-sided first-derivative row, cyclic when
  periodic) integrated by `scipy.integrate.solve_ivp(method='BDF', jac_sparsity=...)`
  (or the exact sparse Jacobian where it is constant). Run it with
  `benchmarks/.venv/bin/python -I mol_scipy.py [case ...]`.

## v0.7395: every time integrator on the method of lines and finite elements

What changed:

- **One loop for every stiff method.** The method of lines and finite elements now run
  on the stiff family's loop, like any ODE. Before, an implicit method on these
  problems was mapped to the classic BDF.
  - **The iteration matrix** is factored from the problem's own sparse Jacobian:
    - a band LU on a 1-D grid;
    - the RCM-renumbered band LU on a periodic or 2-D grid;
    - the nested-dissection Cholesky for finite elements.
  - **Finite elements** are given in mass-matrix form: a B - G, and the Schur
    complement on V for the wave equation.
- **The stiffness watchdog** now recognises dispersive spectra and hands them to Radau.
  - **KdV** (both rows below) and the **wave equation** (401 points) switch under
    Automatic.
  - **The MethodOfLines list without an inner Method** had left the watchdog unarmed.
- **AccuracyGoal default.** For PDEs, AccuracyGoal Automatic is now
  WorkingPrecision/2 (as the reference) instead of a 1e-16 floor.

**How the runs were made:**

- **Before** is v0.7394. **Now** is this tree. Scipy is
  `solve_ivp(method='BDF')` on the same stencils, unless the row names another method.
- **The order of runs.** Mathilda before and now ran back to back, then the
  reference, then scipy, on 2026-12-24 on a shared, loaded machine (load 10-15).
  Times are the minimum of 3 runs; `steps` are accepted time steps.
- **Tolerances.** PrecisionGoal and AccuracyGoal are 8 unless the row says otherwise.
- **KdV6** is the problem
  `D[u[t,x],t] + 6 u D[u[t,x],x] + D[u[t,x],{x,3}] == 0, u[0,x] == 2 Sech[x]^2, u[t,-15] == u[t,15]`
  on t in [0, 1], at default settings unless the row says otherwise. Its exact
  solution is 2 Sech[x - 4t]^2.

| problem | N | before ms (steps) | now ms (steps) | scipy ms (steps) | reference ms (steps) | error now |
|---|---|---|---|---|---|---|
| heat 1-D, order 4 | 2001 | 17.9 (52) | 16.2 (40) | 45.6 (41) exact J | 160 (63) | 3.7e-9 |
| heat 1-D, order 2 | 2001 | 16.6 (52) | 16.4 (40) | | 252 (86) | 7.2e-8 |
| heat 2-D 51 x 51, order 4 | 2401 | 243 (68) | 303 (53) | 377 (54) | 2495 (2003) | 6.5e-8 |
| wave, Automatic | 401 | 166 (2544) | 83 (292, Radau) | 302 (1279) RK45 | 456 (19) | 5.1e-11 |
| wave, BDF | 401 | 276 (2527) | 262 (2232) | 1540 (2767) | 1694 (2257) | 8.8e-9 |
| Burgers | 1001 | 28.1 (73) | 20.1 (55) | 54.8 (57) | 107 (75) | 2.5e-8 |
| Brusselator 1-D, order 2 | 2001 | 631 (769) | 322 (409) | 865 (410) | 2208 (495) | u = 0.42985501355 |
| Brusselator 1-D, order 4, PG 3 / 6 / 9 | 501 | 27 / 83 / 251 (105 / 334 / 1015) | 19 / 44 / 143 (67 / 197 / 602) | 134 / 195 / 554 (57 / 195 / 600) | 243 / 445 / 1206 (101 / 252 / 721) | 2.4e-3 / 2.9e-6 / 9e-10 (scipy 1.9e-3 / 4.0e-6 / 1.9e-9) |
| Allen-Cahn to t = 70 | 401 | 68.6 (711) | 29.5 (409) | 1317 (750) | 272 (447) | u(70, 0.2) = 0.8883855582 |
| KdV soliton (u u_x), order 4 | 401 | 2994 (42862) | 53 (269, Radau) | 31 s (old row) | 1489 (91) | 1.7e-5 |
| Brusselator 2-D 52 x 52 | 5000 | 3397 (404) | 2695 (294) | 2904 (298) | 739 (173) | u = 1.39890060522 |
| FEM heat on the square (P2) | 4481 | 784 (117) | 539 (77) | | 254 | 3.5e-6 |
| FEM wave on the disk (P2), explicit | | 2373 | 2258 | | (> 15 min, not finished) | 2.1e-7 |
| FEM wave on the disk (P2), BDF | | 7606 | 5852 | | | 2.2e-7 |
| **KdV6, default settings** | 1537 | **> 60 s, unfinished** (126651 explicit steps in 60 s) | **323 (277, Radau)** | | 390 (731, LSODA; 441 points) | **4.5e-7** (the reference: 6.4e-3) |
| KdV6, Radau | 1537 | (the classic BDF) | 212 (154) | 647 (156) | 736 (35, RadauIIA 5; 441 points) | 4.5e-7 (the reference: 1.3e-4) |
| KdV6, Radau | 441 | | 74 (266) | 275 (272) | | 6.6e-5 |
| KdV6, LSODA | 441 | | 2253 (30114) | | 343 (731) | 6.9e-5 |
| KdV6, BDF | 441 | > 60 s on 1537 points | 1834 (19745) | 13353 (24199) | 85 (69) | 6.6e-5 (the reference: 2.2e-3) |

Reading the KdV6 rows:

- **Mathilda's default grid has 1537 points.** The automatic grid resolves the initial
  data to the time tolerance, and that needs h ~ 0.02 for 2 Sech[x]^2.
- **The reference's default grid has 441 points**, and its spatial tolerance is
  looser. Its answer u(1, 2) = 0.1417811 is off by 4.8e-4; Mathilda's, 0.1413018, is
  off by 1.1e-7.
- **BDF and LSODA are unsuited to dispersive spectra.** BDF of order 3 to 5 is
  unstable near the imaginary axis: scipy's BDF takes 24199 steps on 441 points.
  Radau, which is A-stable, takes 266 steps, the same as scipy's 272, and the watchdog
  picks it.
- **The reference's BDF and LSODA get fewer steps by losing accuracy:** the BDF error
  is 2.2e-3.

Where Mathilda is behind now:

- **The 2-D Brusselator, 3.6x the reference.** It takes 294 BDF steps against 173, and
  each factorisation is a band LU of the RCM band (no UMFPACK here). BDF refactors at
  every change of step size (scipy's design); reusing a factor while the coefficient
  stays within 30% would halve the factorisations.
- **FEM heat, 2x.** It takes 77 steps and 19 Cholesky factorisations. The time not
  spent integrating goes to the mesh, the assembly and the result.
- **Heat 2-D, now slower than before.** It is 303 ms against 243 ms (13 factorisations
  against 11, as above), though still below scipy's 377 ms.
- **KdV6 under Automatic** spends about 120 explicit steps before the watchdog fires,
  because the power iteration is slow to converge on KdV's dense spectrum. Radau from
  the start is 212 ms.

## v0.7387: the vectorised method of lines

Tolerances: `PrecisionGoal -> 8, AccuracyGoal -> 8` (scipy `rtol = atol = 1e-8`)
unless the row says otherwise; times are the minimum of 3 runs. The three were run
back to back on 2026-12-23 on a shared, loaded machine (other builds running), so
ratios within a row are what to read, and two Mathilda rows show both the loaded
run and an earlier quiet one. "before" is the tree at v0.7385 (the symbolic
per-node method of lines). Errors: max over the grid nodes against the closed form
where there is one; otherwise the value printed.

| problem | N | Mathilda before | Mathilda now | scipy BDF | reference | error (now) |
|---|---|---|---|---|---|---|
| heat 1-D, order 4 | 101 | 5.0 ms | 2.0 ms | 20 ms | 107 ms | 1.9e-8 |
| heat 1-D, order 4 | 2001 | 132 ms | 48 ms | 61 ms (exact J) / 95 ms | 412 ms | 1.6e-8 |
| heat 1-D, order 2 | 2001 | 113 ms | 61 ms | 50 / 84 ms | 716 ms | 9.2e-8 |
| heat 2-D 51×51, order 4 | 2401 | 2.0 s | 0.33 s quiet / 0.94 s loaded | 0.78 s | 11.1 s | 4.5e-8 |
| wave, explicit default | 401 | 121 ms | 117 ms quiet / 190 ms | RK45 658 ms | 420 ms | 1.9e-8 |
| wave, BDF | 401 | (= explicit: Method ignored) | 627 ms | 3.2 s | 1.6 s | 8.4e-9 |
| advection, upwind (symbolic path) | 401 | 98 ms | 196 ms | RK45 121 ms | 143 ms | 4.8e-2 (first order) |
| Burgers (Cole–Hopf exact) | 1001 | 665 ms | 48 ms | 97 ms | 74 ms | 1.3e-8 |
| Brusselator 1-D, order 2 | 101 | 1.7 s | 130 ms | 380 ms | 280 ms | u(10,½)=0.4298611652 |
| Brusselator 1-D, order 2 | 1001 | 159 s | 0.84 s | 0.91 s | 1.13 s | 0.4298550831 |
| Brusselator 1-D, order 2 | 2001 | > 10 min | 0.84 s quiet / 1.68 s | 1.47 s | 1.98 s | 0.4298550371 |
| Brusselator 1-D, order 4, tol 1e-9 | 501 | — | 674 ms | 958 ms | 902 ms | 0.4298550260 (ref. 0.429855026194) |
| Allen–Cahn to t = 70 | 401 | — | 147 ms | 2.6 s | 177 ms | u(70, 0.2)=0.8883855585 |
| KdV soliton | 401 | — | 2.0 s quiet / 5.1 s | 31 s | 1.1 s | 2.3e-5 (ref. 4.3e-5) |
| Brusselator 2-D 52×52 | 5000 | unsupported | 3.9 s quiet / 11.6 s | 12.3 s quiet | 0.61 s | u(1,½,½)=1.3989006062 |
| FEM 1-D Poisson (P2, 100 elements) | 201 | unsupported | 0.3 ms | — | 42 ms | 1.9e-13 (ref. 3.1e-5) |
| FEM heat on the unit square (P2) | 4737 nodes | unsupported | 1.1–2.7 s | — | 0.22 s | 3.5e-6 (ref. 1.4e-6) |
| FEM wave on the disk (P2) | — | unsupported | 5.2 s | — | (not run) | 2.1e-7 |

Work at the Brusselator (1-D, 501 points, order 4) over tolerances: Mathilda
104 / 334 / 1015 steps at 1e-3 / 1e-6 / 1e-9 (u(10, ½) errors 2e-4, 6e-7, 2e-10
against the 4001-point reference 0.429855026193704); scipy BDF 57 / 195 / 600
steps (errors 1.9e-3, 4.0e-6, 1.9e-9 max over the grid); the reference 101 / 252 /
721 steps. Mathilda's BDF (`ndsolve_implicit.c`, not this area) takes 1.7–1.9×
scipy's steps; the time per step is lower.

Measured spatial order (heat equation, error ratio on grid doubling, tests in
`tests/test_ndsolve_molvec.c`): Dirichlet 2.00 / 4.98 / 6.76 (DifferenceOrder 2 /
4 / 6), Neumann 1.85 → 2.0 / 4.87, Robin 1.99 / 3.95, periodic 3.99;
Chebyshev 17 nodes 1.1e-11, Fourier 32 modes 1.8e-11 (spectral).

Where Mathilda is behind:
- **2-D Brusselator (6× the reference).** No UMFPACK in this build: the iteration
  matrix is factored by the RCM band LU (bandwidth ~ 2 nx), ~30 ms a factorisation,
  48 of them; and the BDF takes 404 steps to the reference's 173. With SuiteSparse
  the factorisation is a sparse LU; the step count is the BDF's.
- **FEM heat (5–12× the reference).** ~3 right-hand sides a step, each an `M`
  solve, and a sparse Cholesky of `M + cK` whenever the step changes by more than
  30% (18 for 117 steps); a lumped or reused mass factor and a smoother step
  sequence would cut it.
- **KdV.** The explicit default on `u_xxx` takes 21431 steps (stability bound); the
  reference switches to an implicit method.
- **Upwind advection.** `"DifferenceOrder" -> 1` still runs on the symbolic
  per-node path.
