# NIntegrate review (2026-12-05, v0.7005)

A review of `NIntegrate` against the reference system's feature surface, in three
parts: an architecture audit of `src/numerical_calculus/nint.c` and its engines, a
219-case correctness battery (mpmath/scipy references, one process per case), and a
37-case performance study against scipy/mpmath. The reference-system surface was
taken from a local reference kernel (`Options[NIntegrate]`, message tags,
behaviour on the failing cases), not from recall.

Raw data: `tests/data/nintegrate_review/` (the battery's `cases.py`, `run.py`, `results.tsv`
and the performance study's `perf_results.tsv`). The battery
should be promoted into a ctest (see Phase 0).

## Verdict

The 1-D core is strong. Every complex-contour and principal-value case was correct,
and so were all but one of the oscillatory cases. Half-line oscillatory and Bessel
integrands are 3–5× faster than scipy's QAWF, with more digits. Every
`WorkingPrecision` 30/40/50 case on a real range was correct to full precision. Both
open G&R bugs (B3, B4 in `tasks/todo.md`) are fixed in v0.7005.

The weaknesses are on the edges of that core:

1. **Eleven silent wrong answers**, in three classes:
   - narrow peaks that the sampler never sees, returned as `0.`;
   - `Boole` regions over a constant box, which go to quasi-Monte Carlo and come
     back with about 2 digits;
   - dimension 6 and above, which also goes to quasi-Monte Carlo — a degree-2
     polynomial in 6-D gives 9.46 against 9.5.
2. **Option and message handling was never brought up to the reference.**
   - Unknown options, and the standard `Compiled` option, silently leave the call
     unevaluated.
   - `EvaluationMonitor` is parsed and ignored.
   - `MinRecursion` has the wrong meaning.
   - `ncvb`, `slwcon`, `izero`, `nlim`, `optx`, `eincr` and `maxp` are absent;
     everything is the generic `accgl`.
3. **No region syntax.** `{x, y} ∈ Disk[]` works only for FEM meshes.
4. **Performance cliffs outside 1-D.**
   - Variable-bound iterated integrals are 26–98× slower than scipy.
   - Rational integrands over ℝ³ time out (SIAM100 D8).
   - A fixed cost of about 66 µs per call is about 80% CPU-clock reads in the
     oscillation probe.
5. **Seven reference-system methods are not implemented.** Two of them map directly
   onto engines that already exist.

## 1. Feature matrix against the reference

### Options (`Options[NIntegrate]` in the reference, verbatim)

| Option (ref default) | Mathilda | Gap |
|---|---|---|
| `AccuracyGoal -> Infinity` | parsed; floor rescaled to the integrand's scale | default differs (`MachinePrecision`); ok |
| `Compiled -> Automatic` | **not recognised → whole call silently unevaluated** | accept it (`False` = interpreter sampling) |
| `EvaluationMonitor -> None` | parsed, **ignored** (verified: counter stays 0) | implement (forces the interpreter path or a VM callback) |
| `Exclusions -> None` | numbers, lists, `lhs == rhs` | `Automatic`/`None` not interpreted |
| `MaxPoints -> Automatic` | GK, fixed rules, MC, cubature; not DE/exp-sinh/Levin | no `::maxp` when hit (I11 silent at 6 digits) |
| `MaxRecursion -> Automatic` | GK subdivisions, DE levels, fixed-rule levels | not used by cubature; no `::ncvb` when hit (I09) |
| `Method -> Automatic` | see Methods below | non-string, non-symbol value silently becomes Automatic |
| `MinRecursion -> 0` | **wrong meaning**: raises the *max*-subdivision floor | must force an initial uniform subdivision (this is the reference's fix for narrow peaks) |
| `PrecisionGoal -> Automatic` | parsed; **silently clamped to 1e-14 at machine** | warn instead of clamping |
| `WorkingPrecision -> MachinePrecision` | MPFR on real 1-D ranges and the half/whole line | **ignored** for MC, principal value, complex contours and rays (I41 returns a machine number at WP 30); cubature is MPFR samples with double sums, capped at 12 digits |

Unknown option: the reference emits `NIntegrate::optx` and returns unevaluated.
Mathilda returns unevaluated with **no message**.

### Methods

| Reference method | Mathilda |
|---|---|
| `"GlobalAdaptive"` (+ `MaxErrorIncreases`, `SingularityHandler`, `SingularityDepth`, `Partitioning`) | yes (QK15 + QAGS-style extrapolation); sub-options silently ignored except via the nested-rule parse |
| `"LocalAdaptive"` | **missing** (`::method`) |
| `"DoubleExponential"` | yes |
| `"Trapezoidal"` | yes |
| `"DoubleExponentialOscillatory"` | **missing**, but Ooura–Mori (`oscde.c`) is exactly this. Alias it. |
| `"ExtrapolatingOscillatory"` | **missing**, but zeros + Wynn (`oscint.c`) is exactly this. Alias it. |
| `"LevinRule"` | yes (1-D machine + MPFR; 2-D box machine only) |
| `"PrincipalValue"` | yes (machine only; status dropped, never warns) |
| `"MonteCarlo"` / `"QuasiMonteCarlo"` | yes (machine, finite box) |
| `"AdaptiveMonteCarlo"` / `"AdaptiveQuasiMonteCarlo"` | **aliased to plain MC** (bit-identical output) |
| `"MultiPeriodic"` | **missing** |
| `"DuffyCoordinates"` | **missing** (the cubature has an ad hoc vertex-cancellation guard instead) |
| `"GaussKronrodRule"` (`"Points"`) | the GK strategy; `"Points"` ignored (fixed at QK15). The reference default is 5 → an 11-node pair |
| `"LobattoKronrodRule"`, `"ClenshawCurtisRule"` | **missing** (CC exists internally, MPFR Automatic only) |
| `"NewtonCotesRule"`, `"TrapezoidalRule"`, `"RiemannRule"` | yes |
| `"MultidimensionalRule"`, `"CartesianRule"` | **missing** (Genz–Malik is used, not exposed) |
| `"SymbolicPreprocessing"` (`OscillatorySelection`, `SymbolicPiecewiseSubdivision`, `EvenOddSubdivision`, …), `"UnitCubeRescaling"` | no named preprocessors; piecewise splitting is built in; no even/odd |
| `"OscillatorySingularity"` | Mathilda-only extension |

### Ranges and domains

| Feature | Status |
|---|---|
| `{x, a, b}` real, ±∞, complex | yes |
| `{x, x0, x1, …, xk}` singular points / contour | yes; complex nodes ignore WP |
| variable-dependent inner bounds | yes (iterated; slow — see §3) |
| vector / matrix integrand | yes (one NIntegrate per component, re-pre-evaluated each time) |
| `{x, y} ∈ reg` (`Disk`, `Ball`, `Rectangle`, `Cuboid`, `Triangle`, `Simplex`, `Polygon`, `ImplicitRegion`, `ParametricRegion`, `MeshRegion`, `RegionUnion`/`RegionIntersection`; lower-dimensional `Circle`, `Sphere`, `Line` for curve and surface integrals) | **FEM meshes only**; everything else silently unevaluated |
| `Boole`/`UnitStep` regions | 1-D and dependent-bound cases exact; **constant box ≥ 2-D → QMC, about 2 digits, silent** |
| `InterpolatingFunction` integrand | yes; grid points used only for order ≤ 1 |

### Messages

The reference's tags include `ncvb`, `slwcon`, `izero`, `eincr`, `maxp`, `nlim`,
`optx`, `inumr`, `inumri`, `itraw` and `levswitchosc`. Mathilda emits `accgl`,
`inumr`, `precw`, `badopt`, `method`, `mc` and `maxp` (MC only). All of them route
through `mth_message` (good).

Reference behaviour checked on the local kernel:

| Case | Reference |
|---|---|
| `Exp[-(x-100)^2]` on ℝ | `izero`, returns `0.` |
| `Exp[-10^6(x-0.123456)^2]` on `[0, 10]` | `izero`, returns `0.` |
| `Boole[x^2+y^2<=1]` on the square | 3.14159265098 |
| `(a+…+g)^2` in 6-D | `9.5` |
| `NIntegrate[x, {x, 0, a}]` | `nlim` |
| unknown option `Foo -> 1` | `optx` |

## 2. Correctness findings (battery: 219 cases, 169 OK, 0 crashes)

**Silent wrong answers** (the priority class):

| ID | Expression | Mathilda | True |
|---|---|---|---|
| D13 | `Exp[-(x-100)^2]`, ℝ | `0.` | √π (the reference: `izero` + `0.`) |
| F04 | `Exp[-10^6 (x-0.123456)^2]`, `[0,10]` | `0.` | 0.00177245 (the reference: `izero`) |
| F08 | `Exp[-10^4 (x-7.3)^2]`, `[0,20]` | `0.` | 0.0177245 |
| I10 | F04 with `MinRecursion -> 5` | `0.` | (`MinRecursion` is mis-implemented) |
| H08 | 6-D `(a+…+g)^2` | 9.4636 | 9.5 |
| H09b | 10-D Gaussian on `[0,1]^10` | 0.05420 | 0.05397 |
| H10 | `Boole[x^2+y^2<=1]`, 2-D | 3.13965 | π |
| H26 | `Boole[y<x^2]` | 0.33369 | 1/3 |
| J13 | `Boole[x>y]` | 0.50117 | 1/2 |
| J24 | `x^2+y^2 Boole[x<0]` | 0.99980 | 1 |
| H20 | `Boole[r<=1]/r`, 3-D | 6.28953 | 2π |

The dyadic values (0.33369140625 = 1367/4096) show that the `Boole` box path is a
cell count with no error estimate.

**Other findings:**
- **Hang:** `NIntegrate[Sin[Exp[x]], {x, 0, Infinity}]` runs past 60 s with no
  output (true value π/2 − Si(1) = 0.62471). The phase substitution `u = e^x` turns
  it into `Sin[u]/u`.
- **Precision overstated at WP 30:** `Sin[x]/x` and `Sin[x^2]` on `[0, ∞)` are
  labelled 30 digits but have 20 and 19 correct.
- **WorkingPrecision ignored:** the contour `{z, 1, I, -1, -I, 1}` at WP 30 returns
  a machine number.
- **About 8 digits, silent:** algebraic endpoint or interior singularities without
  symbolic handling — `x^-0.9`, `1/Sqrt[1-x^2]`, `1/Sqrt[x(1-x)]`,
  `1/Sqrt[Abs[x-0.3]]` (even with `Exclusions`). These are within the reference's
  PrecisionGoal-6 default, but Mathilda's own default promises more. `x^-0.9` also
  costs 8727 samples against QAGS's 231.
- **Semantics:**
  - no `nlim` for a symbolic limit;
  - no message for a duplicated variable;
  - the divergent `1/x` gets `accgl` rather than `ncvb`/`slwcon`;
  - `1/x^1.01` on `[1, ∞)` returns 99.91 (warned).

## 3. Performance findings (against scipy/mpmath)

Ahead or level:
- the 1-D half/whole line, Gaussian and log weights (0.2–0.8×);
- oscillatory Fourier integrals (0.2×, more digits);
- compiled 2-D/3-D/4-D boxes (0.03–0.4×);
- 2-D `WorkingPrecision` (4–6× faster than mpmath);
- 1-D `WorkingPrecision` (1.0–2.8×).

Integrands are auto-compiled on every direct path (machine and arbitrary precision).

| Gap | Ratio | Cause |
|---|---|---|
| ℝ³ rational `1/(1+r²)²` | timeout (> 110×) | iterated sinh-sinh with multiplicative node counts (about 3×10⁸ samples); sinh/cosh recomputed per node; no map-to-box + Genz–Malik |
| 3-D tetrahedron | 98× | variable bounds → inner `NIntegrate` re-entered through the evaluator at every outer node: re-pre-evaluated, re-probed, **recompiled**, two 128 KB allocations (`ni_piecewise_breakpoints`) |
| 2-D triangle | 26× | same |
| fixed cost per finite call | 66 µs (scipy 16 µs) | `mth_cpu_seconds()` twice per sample in `ni_osc_scan` (`nint.c:1948`), about 92 `getrusage` calls per call; with a cheap clock 13.6 µs. Multiplies under nesting: tetrahedron 438 → 114 ms with the clock removed |
| `x^-0.9` | 10.7×, 8 digits | endpoint extrapolation not converging (8727 samples) |
| smooth 1-D | 8–9× | QK15 + forced bisection (75 samples against QK21's 21), plus about 46 probe samples |
| `FindRoot`/`FindMinimum` over `NIntegrate` | 2–20× | per-call overhead × more outer iterations |

## 4. Code health

- `nint.c` is 6,864 lines.
  - Five functions are 140–330 lines each (`ni_integrate`, `nintegrate_core`,
    `ni_try_phase_substitution`, `ni_sample_mpfr_guarded`, `ni_mpfr_finite`).
  - The MPFR result tail is duplicated four times.
  - The method → rule mapping appears twice.
  - There are three identical "mentions symbol" walkers.
- **Mutable globals** (`g_ni_beyond`, `g_ni_escalated`, `g_ni_sample_bits`,
  `g_ni_endpoint_bits`, `g_ni_guard_noise_l2`, `s_ni_ose_gaveup`) are saved and
  restored by hand around a re-entrant builtin. Iterated integration re-enters it at
  every outer node.
- **Hardcoded caps:**
  - reltol 1e-14 and 800 GK subdivisions;
  - MPFR cubature at most 12 digits;
  - 64 Exclusions, 16384-point piecewise buffers;
  - MC defaults of 2e6 points and goal 1e-2.
- **Build dependence:** the machine-precision piecewise splitting is compiled only
  under `#ifdef USE_MPFR`.
- **Tests:** `tests/test_nint.c` (56 functions, about 351 calls) has no coverage of:
  - options: `EvaluationMonitor`, `MinRecursion`, unknown options, nested Method,
    `MaxPoints`;
  - messages: `nlim`, divergence;
  - WorkingPrecision on MC, PV and contours;
  - regions: `Element` regions, constant-box `Boole`;
  - discontinuities: Floor-type.

## 5. Plan

The phases are ordered by severity: silent wrong answers first, then
reference-system contract, then performance, then breadth. Each item lists the case
that proves it done.

### Phase 0 — regression net (do first) — DONE
- Promote the 219-case battery into `tests/` as a ratcheted ctest. It
  covers expression, reference value, required digits and expected message class.
  Every later phase is gated on it.
- Delivered as `nint_battery_tests` (`tests/test_nint_battery.c`, push tier):
  - 358 cases: the 219 of §2 plus targets for every later phase (groups R
    regions, M method names, O options and messages, P Floor-type
    discontinuities, S symmetric ranges, W WorkingPrecision on contours/PV/MC/
    cubature, V variable bounds, N infinite multi-D, Q 6–12-D boxes, L `Boole`
    over a constant box).
  - Cases live in `tests/data/nintegrate_review/cases.py`;
    `make_corpus.py` writes them, with their mpmath references as literals, to
    `tests/NIntegrateBatteryCorpus.m`, so the test needs no Python.
  - Each case runs forked under `TimeConstrained`, with a hard kill behind it;
    messages are read from `$MessageList`.
  - The suite ratchets against `tests/NIntegrateBattery.known` ("ID STATUS"): a
    case not listed must be OK, a listed one must not get more severe, and an
    improvement is reported so the line can be removed.
  - Run: `cd tests/build && make nint_battery_tests &&
    ./nint_battery_tests ../NIntegrateBatteryCorpus.m ../NIntegrateBattery.known`
    (about 20 s with 4 jobs). `NINT_BATTERY_ONLY=W,I4` selects ids by prefix;
    `NINT_BATTERY_WRITE_KNOWN=1` rewrites the list.
- The cross-system comparison (Mathilda, scipy, mpmath, Maxima and a reference
  kernel) is `benchmarks/271-nintegrate-shootout/`.

### Phase 1 — no silent wrong answers
1. **Narrow peaks.**
   - Implement `MinRecursion` correctly: a uniform initial partition of `2^m`
     panels.
   - Emit `NIntegrate::izero` when every panel's value and error are 0, as the
     reference does.
   - Better than the reference: on an infinite range, recentre the transform at the
     argmax of a coarse log-spaced probe.
   - Done when D13/F04/F08/I10 either give the right answer or emit `izero`, never a
     silent `0.`.
2. **`Boole`/`UnitStep` over a constant box in 2–5 dimensions.**
   - Route it through the same Piecewise → dependent-bound rewrite that already
     handles the dependent-bound case, solving the condition for the innermost
     variable.
   - Use QMC only when the rewrite fails, and then emit `maxp`/`accgl` from a real
     error estimate (randomised QMC replicas).
   - Done when H10/H26/J13/J24/H20 reach at least 8 digits or carry a warning.
3. **Dimension 6 and above.**
   - Keep Genz–Malik up to the dimension where its `2^d` vertex cost still fits
     `MaxPoints` (about 10–12).
   - Above that, randomised QMC with a replica error estimate and an honest
     warning.
   - Done when H08 gives 9.5 and H09b reaches the goal or warns.
4. **WorkingPrecision honoured or refused.** MPFR for the complex contour or ray and
   for PV, or else `NIntegrate::precw` stating the machine result. Never a silent
   machine number. Done when I41 is fixed.
5. **Precision tagging.**
   - Set the result's precision from the error estimate (the minimum of WP and
     `-log10(err/|I|)`).
   - Done when I04/I42 are labelled with the digits they actually have.
6. **Hang (E21).**
   - Add an evaluation budget on the half-line oscillatory cascade.
   - Extend the existing phase substitution to `Sin[Exp[x]]`-type phases (`u = g(x)`
     monotone).

### Phase 2 — reference contract (options and messages)
1. **Options.**
   - Accept `Compiled` (`False` forces the interpreter).
   - Implement `EvaluationMonitor`: the VM samples call back through a flag, or the
     interpreter path is forced when it is set.
   - Unknown option → `NIntegrate::optx` and unevaluated.
   - A malformed `Method` value → `::method`.
   - `PrecisionGoal` beyond machine → warning, not a silent clamp.
   - Interpret `Exclusions -> Automatic | None`.
2. **Messages.** Map engine status onto the reference's tags:
   - `ncvb` — MaxRecursion reached;
   - `slwcon` — the singularity or oscillation heuristic tripped;
   - `eincr` — global error increasing;
   - `maxp` — MaxPoints, on all engines;
   - `izero`;
   - `nlim`;
   - `itraw` — a non-real/complex range that is not a contour.

   Keep `accgl` only where no specific tag applies. `ni_run_pv` must propagate its GK
   status.
3. **Method parity.**
   - Alias `"DoubleExponentialOscillatory"` to `oscde` and
     `"ExtrapolatingOscillatory"` to `oscint`.
   - Implement `"ClenshawCurtisRule"`: expose the existing MPFR CC, and add a machine
     CC.
   - Implement `"LobattoKronrodRule"`.
   - Make `"GaussKronrodRule"` honour `"Points"`: generate the GK node pairs once and
     cache them. The reference default is `"Points" -> 5`.
   - Implement `"LocalAdaptive"`.
   - Make `"AdaptiveMonteCarlo"` genuinely adaptive (VEGAS-style bisection of the
     variance).
   - Implement `"MultiPeriodic"` (Korobov lattice) and `"DuffyCoordinates"` (replacing
     the ad hoc vertex guard).
   - Honour `"SingularityHandler"` (`None`/`"IMT"`/`"DoubleExponential"`/
     `"SidiSin"`) and `"MaxErrorIncreases"`.

### Phase 3 — performance
1. **Per-call overhead.**
   - Drop `mth_cpu_seconds()` from `ni_osc_scan`: use a sample-count budget, or the
     cheap monotonic clock once per scan.
   - Skip the oscillation probe when the integrand has no oscillatory head
     symbolically.
   - Allocate the piecewise buffers lazily.
   - Target: under 15 µs per trivial call (from 66 µs). This alone takes the
     tetrahedron from 438 to about 114 ms.
2. **An in-C iterated driver for variable bounds.**
   - Compile the integrand and every bound function once as a d-variable program.
   - Run nested GK (or Genz–Malik over the simplex/box after an affine map) entirely
     in C, generalising `ni_nest_machine`.
   - Target: the triangle and tetrahedron within 2–3× of scipy.
3. **Infinite multi-D.**
   - Map each infinite axis to a finite one (`x = t/(1−t²)`, or `x = a + t/(1−t)`)
     and run Genz–Malik on the unit box.
   - Cache the DE node tables (`sinh`/`cosh` per node).
   - Target: ℝ³ `1/(1+r²)²` under 1 s (SIAM100 D8, and the C6 timeouts).
4. **Endpoint singularities.** Find why `x^-0.9` costs 8727 samples (QAGS reaches
   13.7 digits in 231). The likely cause is the epsilon table being restarted when
   the tanh-sinh handler takes over.
5. **Smooth 1-D.** Use the 21-point (or reference-default 11-point) GK rule without
   the forced initial bisection.

### Phase 4 — breadth
1. **Region integration.** Accept `{x, …} ∈ reg`. Lower each region to iterated
   bounds or a native rule:
   - `Rectangle`/`Cuboid` → a box;
   - `Disk`/`Ball` → dependent bounds (or polar with the Jacobian);
   - `Triangle`/`Simplex`/`Polygon` → simplex cubature (Grundmann–Möller) after
     triangulation;
   - `ImplicitRegion` → a `Boole` integrand over its bounding box, through the
     Phase 1.2 path;
   - `ParametricRegion`, `Circle`, `Sphere`, `Line` → curve and surface integrals
     with the metric factor;
   - `RegionUnion`/`RegionIntersection` → `Boole` combinations;
   - `MeshRegion` → per-cell rules (generalising the FEM path).
2. **Symbolic preprocessing.**
   - Breakpoints for `Floor`, `Ceiling`, `Round`, `Mod`, `FractionalPart` and
     `IntegerPart` of polynomial arguments.
   - `EvenOddSubdivision` (fold symmetric ranges).
   - Make the machine piecewise split independent of `USE_MPFR`.
3. **Algebraic singularities to full machine accuracy.**
   - Detect `(x−c)^α` at an endpoint or listed point symbolically and use the matching
     Gauss–Jacobi rule, or the tanh-sinh map started at the singularity.
   - Done when B03/B05/B09/C10 reach at least 13 digits.
4. **WorkingPrecision across the board.** MPFR sums in the cubature (lifting the
   12-digit cap), and MPFR Monte Carlo.

### Phase 5 — code health (alongside, not blocking)
1. **Split `nint.c`** by responsibility:
   - `nint_options.c` (option and method parsing);
   - `nint_preproc.c` (symbolic splitting and singular points);
   - `nint_finite.c`, `nint_infinite.c`, `nint_contour.c`;
   - `nint_multi.c` (cubature, iteration, MC);
   - `nint_result.c` (the MPFR tail, precision tagging, messages).
2. **Replace the mutable globals** with an `NiContext` struct passed down the call
   chain. This removes the hand save/restore and makes nesting safe.
3. **Dedupe** the symbol walkers, the method → rule mapping and the MPFR result tail.
4. **Name the caps.** Lift the hardcoded caps into named constants, each with a
   one-line rationale. A cap that silently limits accuracy must warn when it binds.

## Suggested order of first PRs

1. **Phase 0** — the battery as a ctest.
2. **Phase 3.1** — the clock fix: small, 5× on every call, and multiplies under
   nesting.
3. **Phase 2.1/2.2** — options and messages: small, and fixes the silent-unevaluated
   class.
4. **Phase 1.1–1.3** — the silent wrong answers.
5. **Phase 3.2 and 3.3** — the nested driver and infinite multi-D (the SIAM100
   items).
6. **Phase 2.3** — method parity.
7. **Phase 4.1** — regions, the largest piece of new functionality.
