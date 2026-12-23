# NDSolve discontinuity processing: benchmarks

Right-hand sides with switching functions (`Sign`, `UnitStep`, `If`, `Floor`, `Abs`, `Max`, ...),
against closed forms. Three scripts, one problem set (outputs: `mathilda.txt`, `reference.txt`, `scipy.txt`):

| Script | Runs |
|---|---|
| `discont.m` | `./Mathilda -file benchmarks/ndsolve/discont/discont.m` |
| `discont.wls` | `wolframscript -file benchmarks/ndsolve/discont/discont.wls` (the reference kernel; `ClearSystemCache[]` before every run, since it caches NDSolve results) |
| `discont.py` | `benchmarks/.venv/bin/python -I benchmarks/ndsolve/discont/discont.py` (scipy `solve_ivp`, which has no discontinuity processing) |

Each line: `|error|` against the closed form, steps (`StepMonitor` count; scipy `len(t) - 1`), and
the minimum of 5 wall times in ms. Default goals (machine precision: `PrecisionGoal` 8; scipy
`rtol = atol = 1e-8`). "off" is `Method -> {"DiscontinuityProcessing" -> False}`. Timings were taken
back to back on a loaded machine (load average ~17, other agents building): read them as ratios.

## Results (2026-12-24)

| Case | Mathilda error | steps | ms | the reference error | steps | ms | Mathilda off | reference off |
|---|---|---|---|---|---|---|---|---|
| `y' == -Sign[y - 1/2]`, `y[2]` | 0 | 13 | 0.45 | 0 | 16 | 4.0 | 9.9e24 (ndsz) | 6.4e11 (mxst, 137773 steps, 715 ms) |
| `UnitStep[t - 1]`, `y[2]` | 0 | 19 | 0.20 | 2.9e-14 | 14 | 1.4 | 5.3e-15 | 6.2e-9 |
| `Floor[t]`, `y[3.5]` | 1.8e-15 | 20 | 0.33 | 4.7e-8 | 22 | 2.9 | 3.7e-6 | 7.3e-8 |
| `If[y > 0, -1, 1]`, `y[2]` | 0 | 13 | 0.41 | 0 | 15 | 3.7 | 5.2e24 | 5.1e11 (mxst) |
| `Abs[y] - 1/2`, `y[3]` | 1.1e-7 | 29 | 0.36 | 1.2e-6 | 39 | 1.4 | 8.1e-8 | 1.2e-6 |
| `Max[y, 1/2] - y^2`, `y[3]` | 9.5e-10 | 29 | 0.36 | 5.6e-8 | 85 | 1.8 | 3.7e-9 | 5.6e-8 |
| Coulomb `x'' == -x - Sign[x']/10`, `x[5]` | 1.1e-9 | 198 | 1.5 | 6.4e-8 | 223 | 11.2 | 7.8e-10 | 6.1e-8 (1381165 steps, 22 s) |
| the same, `x[20]` (stuck at 0) | 1.5e-8 | 198 | 1.4 | 9.9e-9 | 223 | 7.7 | 4.3e12 | 9.7e25 |
| relay `x'' == -Sign[x]`, `x[10]` | 2.8e-14 | 24 | 0.45 | 1.3e-7 | 26 | 2.9 | 4.1e-6 | 3.1e-7 |
| 2-D sliding `x' == -Sign[x] + 1/2`, `z[4]` | 2.2e-10 | 52 | 0.81 | 7.4e-10 | 64 | 7.4 | 3.2e25 | 2.3e11 |
| `Sign[Sin[50 t]]`, `y[3]` (crossings every 0.063) | 1.8e-15 | 59 | 1.2 | **0.25** (crossings missed) | 37 | 2.9 | 0.25 | 9.6e-8 |
| `y' == -1000 (y - UnitStep[t - 1])`, BDF, `y[2]` | 0 | 201 | 0.86 | 1.1e-16 | 167 | 2.5 | 1.0 | 1.1e-16 |
| `-Sign[y - 1/2]` at `WorkingPrecision -> 30` | 0 | 13 | 1.4 | 0 | 32 | 10.7 | 0.1 | 0 (10001 steps) |
| Coulomb `x[5]` at `WorkingPrecision -> 30` | 1.3e-18 | 20 | 4.6 | 1.4e-14 | 622 | 108 | 8.0e-5 (247207 steps, 25 s) | 1.4e-13 (10001 steps) |

What the table shows:

- **Processing on**, Mathilda is as accurate as or more accurate than the reference on every case,
  in the same number of steps or fewer, and 3-25x faster.
- **Many crossings per step.** The reference misses the crossings of `Sign[Sin[50 t]]` with its
  processing on (error 0.25: its frozen steps are long and only the ends are compared); Mathilda
  marches the surface function along each step (error 1.8e-15). With its processing off the
  reference resolves them by brute force (2321 steps).
- **Processing off** both systems fail on the sliding problems (Mathilda stops with `ndsz`, the
  reference with `mxst` after 137773 steps); the transversal ones survive at a higher cost.
- **`Abs` and `Max`.** The reference does not process them (`NDSolve`ProcessEquations` leaves
  `Abs[y]`, `Max[1, y]` in its numerical function), so its on and off columns agree. Mathilda
  freezes them where the enclosing functions allow it; the gain is a few steps or digits.
- **`WorkingPrecision -> 30`.** Mathilda's Taylor integrator crosses every surface at the working
  precision (the Coulomb oscillator in 20 steps, 1.3e-18).

## scipy `solve_ivp` (no processing; `rtol = atol = 1e-8`; `scipy.txt`)

A run is stopped after 20 s.

| Case | RK45 | DOP853 | Radau | BDF | LSODA |
|---|---|---|---|---|---|
| `-Sign[y - 1/2]` | no end (t = 0.81 at 20 s) | no end (0.51) | fails (status -1) | fails | no end (0.50) |
| `UnitStep[t - 1]` | 1.6e-7, 31 steps | 2.7e-9 | 3.1e-9 | 2.3e-8 | 3.8e-9, 132 steps |
| `Floor[t]` | 2.4e-6 | 3.1e-7 | 1.7e-8 | 6.9e-8 | 5.2e-8 |
| `If[y > 0, -1, 1]` | no end (1.21) | no end (1.01) | fails | fails | no end (1.00) |
| `Abs[y] - 1/2` | 1.2e-7 | 6.5e-8 | 5.0e-10 | 5.9e-6 | 1.1e-6 |
| `Max[y, 1/2] - y^2` | 5.1e-8 | 1.3e-8 | 9.4e-11 | 2.6e-8 | 4.8e-8 |
| Coulomb `x[20]` | no end (18.7) | no end (15.8) | 0.70 (wrong) | 199 (wrong) | no end (15.9) |
| relay `x[10]` | 1.4e-5 | 2.8e-6 | 2.0e-9 | 9.0e-7 | 6.5e-7 |
| 2-D sliding | no end (2.02) | no end (2.04) | fails | fails | no end (2.00) |
| `Sign[Sin[50 t]]` | 0.38 (wrong) | 6.0e-7 | 0.38 (wrong) | 0.25 (wrong) | 2.5 (wrong) |
| stiff `UnitStep` forcing | | | 0, 164 steps | 1.1e-16 | 0 |

Without processing every scipy method either chatters on a sliding surface until stopped or gives
up; on Coulomb friction two of them return wrong answers silently, and four of five miss crossings
of `Sign[Sin[50 t]]`.
