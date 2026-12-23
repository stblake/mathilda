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
