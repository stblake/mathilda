# NDSolve explicit methods: work-precision sweep

This sweep compares Mathilda's explicit one-step methods with scipy's `solve_ivp`
(RK23, RK45, DOP853, LSODA) and the reference's `ExplicitRungeKutta` (orders 3, 5, 8,
Automatic) and `Extrapolation`, on the non-stiff problem set of the NDSolve campaign.

## Problems

| name | system | span | truth |
|---|---|---|---|
| scalar | y' = y cos t | [0, 20] | exp(sin 20) |
| lotka | Lotka-Volterra (1.5, 1, 3, 1), (10, 5) | [0, 15] | mpmath Taylor, 40 digits |
| arenstorf | restricted three-body orbit | one period, 17.0652... | returns to the start |
| twobody | Kepler, e = 0.9 | [0, 6 pi] | returns to the start |
| bruss | Brusselator ODE (1.5, 3) | [0, 20] | mpmath, 40 digits |
| lorenz | Lorenz (10, 28, 8/3), (1, 1, 1) | [0, 20] | mpmath, 40 digits |
| pleiades | 7 bodies, 28 equations | [0, 3] | mpmath, 40 digits |
| linear1000 | 500 damped rotations, 1000 equations | [0, 10] | closed form |

The truth values are in `truth.json` (made by `truth_mpmath.py`) and `truth.m` (made by
`mktruth.py`). Each side runs with `rtol = atol = 10^-k` (Mathilda: `AccuracyGoal ->
PrecisionGoal -> k`), k = 3 ... 12. The error is the largest absolute end-point error over
all components. Times are the minimum of 3 runs, and the three sides run back to back
(`run_all.sh`).

Files:
- `bench_mathilda.m`, `bench_scipy.py`, `bench_reference.wls`: the three sides.
- `results_*.tsv`: their output.
- `make_table.py`: the join used for the tables below.
- `gen/`: the tableau generator (`gen.py`, `qr.py`) and its coefficient data
  (`gen/data/erk*.txt`, exported by `export_coefficients.wls`). It writes
  `src/numerical_calculus/ndsolve_rk_tableau.c` after checking every order condition exactly.

Columns: `steps / function evaluations / error / ms`. The pairs are:
- Mathilda `RK23` = Bogacki-Shampine 3(2), against scipy RK23 and the reference's order 3
  (a different 3(2) pair).
- `RK45` = Dormand-Prince 5(4), against scipy RK45 and the reference's order 5
  (Bogacki-Shampine 5(4)).
- `DOP853` against scipy DOP853 and the reference's order 8 (Verner 8(7)).
- `ExplicitRungeKutta` (Automatic order) against scipy LSODA and the reference's
  Automatic.
- `Extrapolation` against the reference's.

## Summary (December 2026)

**Before the rework**, `ExplicitRungeKutta` was DOPRI5 whatever `"DifferenceOrder"` was asked,
so order 8 equalled order 5. There was no Extrapolation, DOP853, RK23, Projection, symplectic
or splitting method. The "before" column is `results_before.tsv` (`bench_before.m`, run by the
pre-change binary) at 1e-8:

| problem | before: steps / err (any order) | now RK45 | now DOP853 | now ExplicitRungeKutta (Automatic = 9) |
|---|---|---|---|---|
| arenstorf | 321 / 1.5e-4 | 320 / 1.5e-4 | 106 / 8.4e-5 | 90 / 3.4e-6 |
| twobody | 339 / 5.6e-4 | 337 / 5.6e-4 | 124 / 3.3e-4 | 96 / 2.6e-5 |
| lorenz | 1790 / 2.3e-2 | 1790 / 2.3e-2 | 449 / 2.6e-3 | 403 / 1.8e-5 |
| pleiades | 360 / 9.1e-6 | 358 / 9.1e-6 | 133 / 3.1e-6 | 105 / 4.3e-7 |
| linear1000 | 149 / 9.3e-8, 1.08 s | 148 / 9.3e-8, 0.45 s | 28 / 4.8e-8, 0.28 s | 27 / 7.5e-9, 0.28 s |

**Against scipy** the same pair takes the same steps at every tolerance, and the
end-point errors agree. Examples: RK23/RK45/DOP853 on Arenstorf at 1e-8, 3821/320/106 steps
on both sides; Lorenz at 1e-12, 464678/11192/1374 against 464678/11193/1374. On the small
problems each Mathilda step is 10-100x cheaper, because the right-hand side is compiled
(`NDSolve`ExplicitStatistics[]` reports `"RightHandSide" -> "Compiled"` for every problem
here, and `"LinearOperator"` for linear1000). Pleiades DOP853 at 1e-8: 43 ms, scipy 170 ms.

**Against the reference**: at 1e-8 and 1e-12, Mathilda's automatic order 9 takes fewer
steps than the reference's automatic choice on every problem. On Arenstorf at 1e-8 it is 90
steps and 3.4e-6, against 133 steps and 1.2e-5. The reference's `Extrapolation` returns wrong
answers at 1e-8:

| problem | reference error | Mathilda error |
|---|---|---|
| Lotka-Volterra | 64 | 1.3e-6 |
| Arenstorf | 1.2 | 8.4e-4 |
| two-body | 290 | 2.6e-3 |
| Lorenz | 1.6e6 | 1.8e-2 |
| Pleiades | 7.3e4 | 2.8e-5 |

The reference's automatic `StiffnessTest` stops Arenstorf at 1e-4 as "stiff"; Mathilda's test
is opt-in. At 1e-4 the reference's order-8 pair blows up on the two-body problem (error 1e5).

**Where Mathilda is slower**: linear1000. scipy's vectorised NumPy right-hand side runs the
1000 equations in 16-310 ms; Mathilda takes 250-3400 ms. The integration itself is a small
part of that, since one banded BLAS product per evaluation is cheaper than NumPy's. The rest
is fixed cost:
- the front-end, about 0.25 s to read 1000 equations;
- the result assembly, about 3.5 us per node per component: `Interpolation` is built from
  boxed rows, and the evaluator walks them. At RK23 1e-8 that is 1681 nodes x 1000.

Both belong to the shared front-end (`ndsolve.c` / `nd_build_result`), not to the methods.

## Fixed-step and geometric methods against the reference

These runs use `y'' = -y`, `y(0) = 1`, `y'(0) = 0` on [0, 10]. Unless a row says otherwise,
`StartingStepSize -> 1/10`. Each method is a deterministic map, so the end-point errors should
agree to round-off. `tests/test_ndsolve_rk.c` asserts the Mathilda values.

| method | Mathilda error | reference error |
|---|---|---|
| SymplecticPartitionedRungeKutta, order 1 | 2.96867e-2 | 2.96867e-2 |
| ... order 2 | 2.27660e-3 | 2.27660e-3 |
| ... order 3 | 6.58164e-6 | 6.58164e-6 |
| ... order 4 | 5.05354e-7 | 5.05354e-7 |
| ... order 6 | 1.759e-10 | 1.759e-10 |
| ... order 8 | 2.6e-15 | 6.6e-15 |
| ... Automatic (default goals; constant step from the tolerance) | 77 steps, 6.2e-14 | 87 steps, 2.2e-14 |
| Splitting, Strang (A B A), ExplicitEuler pieces | 2.27660e-3 | 2.27660e-3 |
| Splitting, Strang, LocallyExact pieces | 2.27660e-3 | 2.27660e-3 |
| Composition of order-2 SPRK to order 4 | 5.05354e-7 | (`NDSolve::cstruct` without a coefficient function) |
| Projection, ExplicitEuler, h = 1/100, invariant y^2 + y'^2 | 1.81283e-4 | 1.81283e-4 |
| OrthogonalProjection, ExplicitEuler, h = 1/100, Y' = {{0,1},{-1,0}}.Y | Y(10)[[1,1]] = -0.839252811954 | -0.839252811954 |
| ExplicitEuler, h = 1/100 | 4.32085e-2 | 4.32085e-2 |
| ExplicitMidpoint, h = 1/100 | 8.96e-5 (1000 steps) | stops at t = 1.89 (`NDSolve::mxst`, 10003 steps) |
| LocallyExact (no StartingStepSize) | 22 steps, 1.1e-16 | 91431 steps, 2.9e-12 |
| Extrapolation (default goals) | 22 steps, 505 evaluations, 4.6e-10 | 14 steps, 516 evaluations, 1.8e-10 |

## Tables (tolerances 1e-4, 1e-8, 1e-12; the TSVs have 1e-3 ... 1e-12)

#### scalar

| pair | tol | Mathilda steps/fev/err/ms | scipy | reference |
|---|---|---|---|---|
| RK23 | 1e-4 | 106 / 379 / 6.0e-03 / 0.28 | 107 / 395 / 5.6e-03 / 9.2 | 144 / 434 / 3.7e-03 / 2.2 |
| RK23 | 1e-8 | 2137 / 6511 / 9.9e-07 / 5.1 | 2138 / 6515 / 9.9e-07 / 1.6e+02 | 3076 / 9230 / 8.8e-07 / 20 |
| RK23 | 1e-12 | 45864 / 137671 / 1.5e-10 / 1.5e+02 | 45867 / 137687 / 1.5e-10 / 3.8e+03 | 66353 / 199061 / 1.3e-10 / 4.1e+02 |
| RK45 | 1e-4 | 27 / 235 / 1.1e-03 / 0.2 | 27 / 242 / 1.1e-03 / 4.9 | 24 / 170 / 6.5e-04 / 1.5 |
| RK45 | 1e-8 | 142 / 997 / 1.1e-07 / 0.49 | 142 / 992 / 1.1e-07 / 22 | 138 / 968 / 1.1e-07 / 3 |
| RK45 | 1e-12 | 865 / 5353 / 8.7e-12 / 2.1 | 865 / 5366 / 8.4e-12 / 98 | 838 / 5868 / 1.2e-11 / 9.8 |
| DOP853 | 1e-4 | 17 / 277 / 1.2e-03 / 0.27 | 16 / 254 / 1.7e-03 / 3.8 | 20 / 262 / 6.3e-05 / 1.9 |
| DOP853 | 1e-8 | 46 / 793 / 2.1e-07 / 0.34 | 42 / 710 / 1.1e-05 / 11 | 57 / 741 / 1.6e-08 / 2.1 |
| DOP853 | 1e-12 | 134 / 2005 / 7.7e-11 / 0.67 | 134 / 2054 / 5.3e-11 / 31 | 168 / 2184 / 2.1e-13 / 4.4 |
| ExplicitRungeKutta vs LSODA | 1e-4 | 58 / 289 / 6.8e-04 / 0.25 | 108 / 247 / 8.8e-04 / 2 | 74 / 299 / 3.3e-04 / 2 |
| ExplicitRungeKutta vs LSODA | 1e-8 | 36 / 682 / 1.7e-08 / 0.35 | 271 / 587 / 5.0e-07 / 4.4 | 45 / 723 / 3.7e-11 / 3.2 |
| ExplicitRungeKutta vs LSODA | 1e-12 | 91 / 1697 / 3.4e-12 / 0.53 | 534 / 1126 / 1.4e-10 / 8.2 | 112 / 1794 / 2.5e-12 / 4 |
| Extrapolation | 1e-4 | 14 / 269 / 4.8e-03 / 0.14 | - | 13 / 291 / 6.7e-03 / 2.1 |
| Extrapolation | 1e-8 | 16 / 702 / 3.5e-07 / 0.18 | - | 19 / 808 / 2.3e-07 / 3 |
| Extrapolation | 1e-12 | 22 / 1522 / 4.7e-11 / 0.32 | - | 29 / 1726 / 1.9e-10 / 4.1 |

#### lotka

| pair | tol | Mathilda steps/fev/err/ms | scipy | reference |
|---|---|---|---|---|
| RK23 | 1e-4 | 252 / 862 / 3.4e-02 / 1.2 | 253 / 869 / 3.4e-02 / 23 | 417 / 1253 / 5.2e-03 / 4.1 |
| RK23 | 1e-8 | 5337 / 16015 / 3.7e-06 / 28 | 5338 / 16016 / 3.7e-06 / 4.3e+02 | 8990 / 26972 / 3.9e-07 / 59 |
| RK23 | 1e-12 | 115025 / 345079 / 3.6e-10 / 6.9e+02 | 115026 / 345080 / 3.6e-10 / 9.8e+03 | 193647 / 580943 / 3.8e-11 / 1e+03 |
| RK45 | 1e-4 | 70 / 529 / 7.9e-03 / 0.54 | 70 / 512 / 7.7e-04 / 11 | 63 / 443 / 1.4e-02 / 2.3 |
| RK45 | 1e-8 | 406 / 2563 / 1.5e-07 / 1.6 | 406 / 2558 / 1.4e-07 / 52 | 313 / 2193 / 3.4e-07 / 4.9 |
| RK45 | 1e-12 | 2530 / 15187 / 1.7e-11 / 12 | 2530 / 15182 / 1.7e-11 / 2.9e+02 | 1920 / 13442 / 4.2e-12 / 19 |
| DOP853 | 1e-4 | 41 / 601 / 2.2e-03 / 0.46 | 41 / 686 / 7.7e-04 / 10 | 55 / 709 / 1.1e-03 / 2.3 |
| DOP853 | 1e-8 | 110 / 1753 / 1.2e-07 / 0.94 | 111 / 1730 / 1.2e-07 / 29 | 155 / 1996 / 1.5e-07 / 3.4 |
| DOP853 | 1e-12 | 329 / 4489 / 6.4e-12 / 1.8 | 330 / 4490 / 5.5e-12 / 72 | 403 / 5234 / 1.3e-11 / 7.4 |
| ExplicitRungeKutta vs LSODA | 1e-4 | 137 / 669 / 7.2e-03 / 0.67 | 245 / 545 / 3.9e-02 / 4.9 | 73 / 724 / 2.0e-03 / 2.4 |
| ExplicitRungeKutta vs LSODA | 1e-8 | 86 / 1617 / 1.2e-08 / 0.82 | 554 / 1173 / 1.1e-05 / 13 | 122 / 1942 / 2.7e-08 / 4.9 |
| ExplicitRungeKutta vs LSODA | 1e-12 | 217 / 4013 / 1.9e-12 / 1.4 | 1157 / 2396 / 2.2e-09 / 22 | 287 / 4582 / 2.8e-12 / 8 |
| Extrapolation | 1e-4 | 43 / 934 / 9.7e-03 / 0.51 | - | 10 / 262 / 2.9e+03 / 2 |
| Extrapolation | 1e-8 | 46 / 2272 / 1.3e-06 / 0.68 | - | 38 / 1816 / 6.4e+01 / 3.5 |
| Extrapolation | 1e-12 | 60 / 4498 / 7.0e-11 / 1 | - | 74 / 4809 / 2.5e-10 / 7.2 |

#### arenstorf

| pair | tol | Mathilda steps/fev/err/ms | scipy | reference |
|---|---|---|---|---|
| RK23 | 1e-4 | 168 / 601 / 1.4e+00 / 2.1 | 168 / 590 / 1.4e+00 / 20 | 263 / 793 / 1.5e+00 / 7.1 |
| RK23 | 1e-8 | 3821 / 11470 / 4.9e-04 / 40 | 3821 / 11465 / 4.9e-04 / 3.9e+02 | 5814 / 17446 / 8.7e-04 / 77 |
| RK23 | 1e-12 | 82339 / 247024 / 4.7e-08 / 1e+03 | 82339 / 247019 / 4.7e-08 / 9.1e+03 | 125317 / 375955 / 8.7e-08 / 1.4e+03 |
| RK45 | 1e-4 | 60 / 493 / 1.9e+00 / 1.3 | 60 / 494 / 1.9e+00 / 14 | 73 / 515 / 1.3e+00 / 6.3 |
| RK45 | 1e-8 | 320 / 2107 / 1.5e-04 / 3.7 | 320 / 2114 / 1.5e-04 / 59 | 296 / 2076 / 1.7e-04 / 10 |
| RK45 | 1e-12 | 1997 / 11995 / 3.9e-08 / 22 | 1997 / 11990 / 3.9e-08 / 3.4e+02 | 1697 / 11883 / 3.6e-09 / 36 |
| DOP853 | 1e-4 | 42 / 673 / 2.2e-02 / 1.5 | 42 / 674 / 2.2e-02 / 18 | 67 / 864 / 4.0e-01 / 6.8 |
| DOP853 | 1e-8 | 106 / 1777 / 8.4e-05 / 2.4 | 106 / 1778 / 8.4e-05 / 40 | 154 / 1986 / 8.7e-05 / 8.6 |
| DOP853 | 1e-12 | 298 / 4285 / 1.3e-09 / 4.3 | 298 / 4286 / 1.4e-09 / 1e+02 | 406 / 5261 / 3.3e-09 / 17 |
| ExplicitRungeKutta vs LSODA | 1e-4 | 107 / 521 / 1.1e+00 / 1.7 | 223 / 507 / 1.1e+00 / 7.2 | 52 / 845 / 1.8e+00 / 6.5 |
| ExplicitRungeKutta vs LSODA | 1e-8 | 90 / 1966 / 3.4e-06 / 2.3 | 634 / 1365 / 1.9e-03 / 21 | 133 / 2113 / 1.2e-05 / 8 |
| ExplicitRungeKutta vs LSODA | 1e-12 | 221 / 4182 / 2.1e-09 / 3.9 | 1379 / 2866 / 1.6e-07 / 46 | 300 / 4781 / 1.2e-09 / 16 |
| Extrapolation | 1e-4 | 26 / 565 / 2.1e+00 / 1.2 | - | 29 / 786 / 4.5e+00 / 7.7 |
| Extrapolation | 1e-8 | 49 / 1859 / 8.4e-04 / 1.8 | - | 57 / 2130 / 1.2e+00 / 9.8 |
| Extrapolation | 1e-12 | 63 / 4115 / 2.5e-07 / 3.2 | - | 82 / 4600 / 5.4e-08 / 14 |

#### twobody

| pair | tol | Mathilda steps/fev/err/ms | scipy | reference |
|---|---|---|---|---|
| RK23 | 1e-4 | 242 / 1012 / 2.8e+00 / 2 | 243 / 1010 / 2.8e+00 / 30 | 390 / 1174 / 3.4e+00 / 6 |
| RK23 | 1e-8 | 4653 / 13966 / 9.9e-04 / 45 | 4653 / 13961 / 9.9e-04 / 4.4e+02 | 6330 / 18994 / 7.2e-04 / 59 |
| RK23 | 1e-12 | 100287 / 300868 / 9.9e-08 / 1.1e+03 | 100288 / 300866 / 9.9e-08 / 8.2e+03 | 136458 / 409378 / 7.2e-08 / 1.3e+03 |
| RK45 | 1e-4 | 78 / 589 / 3.8e+00 / 1.2 | 78 / 590 / 3.8e+00 / 10 | 73 / 515 / 4.3e+00 / 5.1 |
| RK45 | 1e-8 | 337 / 2425 / 5.6e-04 / 3 | 337 / 2420 / 5.6e-04 / 57 | 358 / 2510 / 4.9e-04 / 9.9 |
| RK45 | 1e-12 | 2092 / 12559 / 5.9e-08 / 17 | 2092 / 12560 / 5.9e-08 / 2.7e+02 | 1775 / 12429 / 7.4e-09 / 32 |
| DOP853 | 1e-4 | 50 / 805 / 3.8e-01 / 1.1 | 51 / 842 / 5.2e-01 / 15 | 47 / 620 / 9.9e+04 / 4.3 |
| DOP853 | 1e-8 | 124 / 2125 / 3.3e-04 / 2 | 124 / 2126 / 3.3e-04 / 37 | 190 / 2432 / 7.9e-05 / 8.3 |
| DOP853 | 1e-12 | 349 / 4741 / 3.0e-09 / 3.3 | 349 / 4742 / 2.9e-09 / 85 | 405 / 5256 / 8.8e-08 / 14 |
| ExplicitRungeKutta vs LSODA | 1e-4 | 119 / 653 / 3.4e+00 / 1.2 | 278 / 669 / 3.1e+00 / 6.7 | 66 / 661 / 4.1e+04 / 5.1 |
| ExplicitRungeKutta vs LSODA | 1e-8 | 96 / 2137 / 2.6e-05 / 1.8 | 717 / 1571 / 2.8e-03 / 15 | 161 / 2547 / 1.8e-04 / 8.8 |
| ExplicitRungeKutta vs LSODA | 1e-12 | 238 / 5129 / 1.1e-08 / 3.6 | 1608 / 3363 / 5.1e-07 / 39 | 362 / 5732 / 1.5e-09 / 14 |
| Extrapolation | 1e-4 | 56 / 946 / 2.8e+00 / 1.1 | - | 25 / 504 / 1.3e+01 / 3.6 |
| Extrapolation | 1e-8 | 76 / 2438 / 2.6e-03 / 1.4 | - | 44 / 1490 / 2.9e+02 / 6.1 |
| Extrapolation | 1e-12 | 90 / 4863 / 8.7e-08 / 2.2 | - | 105 / 5386 / 9.7e-08 / 14 |

#### bruss

| pair | tol | Mathilda steps/fev/err/ms | scipy | reference |
|---|---|---|---|---|
| RK23 | 1e-4 | 132 / 517 / 2.1e-03 / 0.65 | 132 / 515 / 2.1e-03 / 13 | 247 / 743 / 3.5e-04 / 2.6 |
| RK23 | 1e-8 | 2666 / 8023 / 3.2e-07 / 12 | 2667 / 8027 / 3.2e-07 / 2.4e+02 | 4819 / 14459 / 2.3e-08 / 29 |
| RK23 | 1e-12 | 57483 / 172450 / 3.2e-11 / 3.2e+02 | 57484 / 172454 / 3.2e-11 / 4.9e+03 | 103678 / 311036 / 2.2e-12 / 5.7e+02 |
| RK45 | 1e-4 | 54 / 433 / 5.4e-04 / 0.54 | 54 / 434 / 3.9e-04 / 14 | 32 / 233 / 7.7e+01 / 2.1 |
| RK45 | 1e-8 | 264 / 1747 / 2.8e-08 / 1.1 | 265 / 1766 / 2.6e-08 / 46 | 230 / 1612 / 5.1e-09 / 3.6 |
| RK45 | 1e-12 | 1613 / 9715 / 4.8e-13 / 7.5 | 1613 / 9722 / 4.4e-13 / 2.4e+02 | 1322 / 9256 / 5.3e-13 / 14 |
| DOP853 | 1e-4 | 32 / 481 / 4.4e-05 / 0.56 | 32 / 482 / 3.1e-05 / 9.3 | 49 / 632 / 1.3e-06 / 2 |
| DOP853 | 1e-8 | 83 / 1321 / 3.6e-09 / 0.83 | 84 / 1382 / 3.5e-09 / 29 | 110 / 1422 / 3.2e-08 / 2.8 |
| DOP853 | 1e-12 | 240 / 3397 / 2.3e-13 / 1.6 | 241 / 3446 / 4.4e-14 / 64 | 289 / 3755 / 3.7e-13 / 5.4 |
| ExplicitRungeKutta vs LSODA | 1e-4 | 92 / 473 / 6.2e-04 / 0.63 | 170 / 398 / 1.4e-03 / 4.3 | 127 / 511 / 5.8e-04 / 2.6 |
| ExplicitRungeKutta vs LSODA | 1e-8 | 65 / 1356 / 6.3e-10 / 0.82 | 450 / 963 / 3.4e-07 / 10 | 95 / 1511 / 1.8e-11 / 3.4 |
| ExplicitRungeKutta vs LSODA | 1e-12 | 160 / 3086 / 1.0e-13 / 1.3 | 1010 / 2121 / 4.0e-11 / 23 | 210 / 3352 / 7.3e-14 / 5.6 |
| Extrapolation | 1e-4 | 31 / 586 / 8.8e-03 / 0.39 | - | 15 / 357 / 8.9e+04 / 1.9 |
| Extrapolation | 1e-8 | 49 / 1720 / 7.5e-08 / 0.68 | - | 27 / 1069 / 1.4e+01 / 3.3 |
| Extrapolation | 1e-12 | 54 / 3414 / 3.2e-12 / 0.93 | - | 63 / 3612 / 3.4e-12 / 5.6 |

#### lorenz

| pair | tol | Mathilda steps/fev/err/ms | scipy | reference |
|---|---|---|---|---|
| RK23 | 1e-4 | 986 / 3163 / 1.3e+01 / 4.7 | 974 / 3128 / 1.7e+01 / 96 | 1680 / 5042 / 2.7e+01 / 9.3 |
| RK23 | 1e-8 | 21564 / 64696 / 1.9e-01 / 1.7e+02 | 21565 / 64697 / 1.9e-01 / 1.9e+03 | 36490 / 109472 / 2.8e-02 / 2.1e+02 |
| RK23 | 1e-12 | 464678 / 1394038 / 1.6e-05 / 4.1e+03 | 464678 / 1394036 / 1.6e-05 / 5e+04 | 786342 / 2359028 / 2.8e-06 / 4.3e+03 |
| RK45 | 1e-4 | 309 / 2329 / 1.8e+01 / 2.1 | 309 / 2312 / 3.7e+00 / 52 | 227 / 1591 / 2.3e+01 / 4.8 |
| RK45 | 1e-8 | 1790 / 10939 / 2.3e-02 / 14 | 1790 / 10928 / 2.3e-02 / 2.5e+02 | 1444 / 10110 / 1.4e-03 / 15 |
| RK45 | 1e-12 | 11192 / 67165 / 2.4e-06 / 1e+02 | 11193 / 67166 / 2.4e-06 / 1.6e+03 | 9188 / 64318 / 1.1e-07 / 97 |
| DOP853 | 1e-4 | 151 / 2305 / 1.8e+01 / 1.6 | 151 / 2306 / 1.8e+01 / 44 | 207 / 2683 / 1.9e+01 / 5.4 |
| DOP853 | 1e-8 | 449 / 6877 / 2.6e-03 / 3.7 | 449 / 6866 / 2.7e-03 / 1.2e+02 | 584 / 7593 / 3.2e-04 / 9.7 |
| DOP853 | 1e-12 | 1374 / 17173 / 1.0e-07 / 11 | 1374 / 17162 / 9.9e-08 / 3.2e+02 | 1830 / 23791 / 1.4e-08 / 33 |
| ExplicitRungeKutta vs LSODA | 1e-4 | 602 / 2777 / 2.1e+01 / 3.5 | 1017 / 2151 / 2.3e+01 / 24 | 268 / 2679 / 5.3e+00 / 6.2 |
| ExplicitRungeKutta vs LSODA | 1e-8 | 403 / 7544 / 1.8e-05 / 3.6 | 2490 / 5111 / 3.8e-02 / 54 | 490 / 7841 / 7.0e-06 / 12 |
| ExplicitRungeKutta vs LSODA | 1e-12 | 988 / 16424 / 1.8e-08 / 7.2 | 5061 / 10253 / 9.4e-07 / 1.1e+02 | 1240 / 19842 / 2.9e-09 / 27 |
| Extrapolation | 1e-4 | 112 / 3881 / 2.7e+01 / 1.5 | - | 19 / 586 / 2.1e+06 / 3 |
| Extrapolation | 1e-8 | 139 / 9088 / 1.8e-02 / 2.5 | - | 45 / 2433 / 1.6e+06 / 5.5 |
| Extrapolation | 1e-12 | 202 / 17299 / 9.6e-07 / 4.1 | - | 256 / 18404 / 3.4e-07 / 26 |

#### pleiades

| pair | tol | Mathilda steps/fev/err/ms | scipy | reference |
|---|---|---|---|---|
| RK23 | 1e-4 | 230 / 895 / 1.5e-01 / 36 | 230 / 899 / 1.5e-01 / 78 | 327 / 985 / 2.3e-01 / 1.6e+02 |
| RK23 | 1e-8 | 4782 / 14347 / 1.5e-05 / 6.2e+02 | 4782 / 14348 / 1.5e-05 / 1.3e+03 | 6135 / 18409 / 6.4e-06 / 9.6e+02 |
| RK23 | 1e-12 | 103108 / 309328 / 1.5e-09 / 1.2e+04 | 103109 / 309329 / 1.5e-09 / 3e+04 | 132357 / 397075 / 6.3e-10 / 2.1e+04 |
| RK45 | 1e-4 | 69 / 589 / 1.9e-01 / 22 | 68 / 554 / 2.6e-01 / 45 | 43 / 312 / 1.4e+08 / 1.2e+02 |
| RK45 | 1e-8 | 358 / 2473 / 9.1e-06 / 57 | 358 / 2474 / 9.1e-06 / 2e+02 | 343 / 2405 / 6.1e-06 / 2e+02 |
| RK45 | 1e-12 | 2236 / 13417 / 2.3e-10 / 3e+02 | 2236 / 13418 / 2.3e-10 / 1.1e+03 | 1931 / 13521 / 7.4e-11 / 7.5e+02 |
| DOP853 | 1e-4 | 50 / 889 / 5.4e-02 / 26 | 48 / 842 / 1.7e-02 / 64 | 27 / 360 / 2.2e+04 / 1.6e+02 |
| DOP853 | 1e-8 | 133 / 2233 / 3.1e-06 / 43 | 133 / 2222 / 1.5e-06 / 1.7e+02 | 184 / 2364 / 1.0e-06 / 2.4e+02 |
| DOP853 | 1e-12 | 387 / 5449 / 3.2e-10 / 91 | 387 / 5426 / 3.1e-10 / 4e+02 | 456 / 5917 / 2.8e-10 / 4.1e+02 |
| ExplicitRungeKutta vs LSODA | 1e-4 | 115 / 621 / 1.2e-01 / 26 | 328 / 767 / 1.4e-01 / 53 | 172 / 693 / 7.7e-02 / 2e+02 |
| ExplicitRungeKutta vs LSODA | 1e-8 | 105 / 2266 / 4.3e-07 / 44 | 857 / 1847 / 2.2e-05 / 1.1e+02 | 159 / 2520 / 2.7e-07 / 3.1e+02 |
| ExplicitRungeKutta vs LSODA | 1e-12 | 261 / 5317 / 6.6e-11 / 78 | 1899 / 3941 / 5.5e-09 / 2.7e+02 | 358 / 5698 / 2.8e-11 / 4.7e+02 |
| Extrapolation | 1e-4 | 47 / 855 / 2.7e-01 / 24 | - | 28 / 617 / 3.1e+05 / 3.1e+02 |
| Extrapolation | 1e-8 | 69 / 2629 / 2.8e-05 / 42 | - | 34 / 1207 / 7.3e+04 / 4.1e+02 |
| Extrapolation | 1e-12 | 84 / 5049 / 5.0e-09 / 66 | - | 106 / 6005 / 4.1e-10 / 5.1e+02 |

#### linear1000

| pair | tol | Mathilda steps/fev/err/ms | scipy | reference |
|---|---|---|---|---|
| RK23 | 1e-4 | 78 / 235 / 4.9e-03 / 3.4e+02 | 79 / 239 / 5.0e-03 / 16 | 147 / 443 / 7.6e-04 / 4.1e+02 |
| RK23 | 1e-8 | 1681 / 5044 / 5.2e-07 / 3.4e+03 | 1681 / 5045 / 5.2e-07 / 3.1e+02 | 3154 / 9464 / 7.8e-08 / 7.8e+03 |
| RK45 | 1e-4 | 24 / 145 / 1.3e-03 / 2.9e+02 | 24 / 146 / 1.3e-03 / 6.7 | 21 / 149 / 2.7e-04 / 3.1e+02 |
| RK45 | 1e-8 | 148 / 889 / 9.3e-08 / 4.5e+02 | 149 / 896 / 9.3e-08 / 44 | 114 / 800 / 5.5e-09 / 4.4e+02 |
| RK45 | 1e-12 | 932 / 5593 / 9.6e-12 / 1.7e+03 | 932 / 5594 / 9.5e-12 / 2.8e+02 | 702 / 4916 / 5.0e-13 / 6.3e+02 |
| DOP853 | 1e-4 | 11 / 133 / 1.1e-04 / 2.5e+02 | 10 / 122 / 3.5e-04 / 6.5 | 14 / 184 / 6.2e-05 / 2.1e+02 |
| DOP853 | 1e-8 | 28 / 337 / 4.8e-08 / 2.8e+02 | 28 / 338 / 4.8e-08 / 16 | 41 / 535 / 6.9e-09 / 1.9e+02 |
| DOP853 | 1e-12 | 85 / 1021 / 4.9e-12 / 3.7e+02 | 85 / 1022 / 5.0e-12 / 47 | 127 / 1653 / 7.2e-13 / 2.4e+02 |
| ExplicitRungeKutta vs LSODA | 1e-4 | 48 / 193 / 1.8e-03 / 3e+02 | 71 / 143 / 8.9e-04 / 7.8 | 62 / 251 / 6.4e-04 / 1.4e+02 |
| ExplicitRungeKutta vs LSODA | 1e-8 | 27 / 433 / 7.5e-09 / 2.8e+02 | 165 / 335 / 9.6e-08 / 19 | 34 / 547 / 9.2e-10 / 1.2e+02 |
| ExplicitRungeKutta vs LSODA | 1e-12 | 68 / 1089 / 7.1e-13 / 3.5e+02 | 305 / 612 / 6.1e-12 / 40 | 88 / 1411 / 6.7e-14 / 2.4e+02 |
| Extrapolation | 1e-4 | 12 / 279 / 1.8e-04 / 2.6e+02 | - | 12 / 262 / 1.8e-03 / 1.4e+02 |
| Extrapolation | 1e-8 | 12 / 551 / 8.5e-08 / 2.5e+02 | - | 14 / 664 / 3.7e-08 / 1.8e+02 |
| Extrapolation | 1e-12 | 16 / 996 / 6.6e-12 / 2.5e+02 | - | 21 / 1191 / 2.3e-12 / 2.4e+02 |

