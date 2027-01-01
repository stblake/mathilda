# Plot range estimation: `Plot`EstimatePlotRange`, `Plot3D`EstimatePlotRange` and the curve plots

Status: implemented 2026-12-31 in `src/graphics/plotrange.c`; tests in
`tests/test_plot_range.c`. The parameters below are the implemented ones (§9
lists what tuning changed against the first draft, §10 the revisions for
issues #337–#342). §14 extends the estimation to ContourPlot, RegionPlot,
ParametricPlot and PolarPlot (`src/graphics/plotrange_curves.c`); §15 adds
the asymptotic behaviour at `+-Infinity` as a feature
(`src/graphics/plotrange_asymptotic.c`). §18 adds DensityPlot, VectorPlot and
StreamPlot, whose vector-field window is the phase portrait
(`src/graphics/plotrange_fields.c`). §19 chooses the rectangle of the complex
plane for ComplexPlot and ComplexPlot3D (`src/graphics/plotrange_complex.c`).
§20 extends it to ContourPlot3D, RegionPlot3D and ParametricPlot3D
(`src/graphics/plotrange_3d.c`). §21 adds DiscretePlot (the sequence read at
the integers), RevolutionPlot3D and SphericalPlot3D
(`src/graphics/plotrange_discrete.c`).

## 1. Goal and API

`Plot[f]` and `Plot3D[f]` with the iterator left out should choose a window that
shows everything interesting about `f`: zeros, extrema, inflection points, cusps,
poles and vertical asymptotes, jumps, domain endpoints, and one or two periods of
a periodic function. The window must never be silly: never degenerate, inverted,
non-finite, absurdly wide, nor mostly blank. Every symbolic step runs under a time
budget, so `Plot` cannot hang.

Two public heads, both `HoldAll` and `Protected` (the iterator variable must not be
evaluated, exactly as in `Plot`):

| Call | Result |
|------|--------|
| `Plot`EstimatePlotRange[f, x]` | `{xmin, xmax}` (machine reals) |
| `Plot`EstimatePlotRange[f]` | the same, `x` the single free variable of `f` |
| `Plot`EstimatePlotRange[{f1, f2, ...}, x]` | the hull of the per-curve windows |
| `Plot3D`EstimatePlotRange[f, x, y]` | `{{xmin, xmax}, {ymin, ymax}}` |
| `Plot3D`EstimatePlotRange[f]` | the same; the two free variables in canonical order |
| `Plot3D`EstimatePlotRange[{f1, ...}, x, y]` | the per-axis hull |

Only the domain window is estimated. The vertical range is left to the plotters'
existing automatic `PlotRange`, which already clips poles and spikes (the y-band
of `Plot`, `src/graphics/plot.c`).

Plot integration: `Plot[f]`, `Plot[f, x]`, `Plot[f, opts]`, `Plot[f, x, opts]` are
rewritten to `Plot[f, {x, xmin, xmax}, opts]`; `Plot3D[f]`, `Plot3D[f, x, y]` (and
with options) likewise. A call with no unique free variable emits `Plot::novar` /
`Plot3D::novar` and stays unevaluated.

The free variables of `f` are its symbols outside head position that are not
`Protected` (so `Pi`, `E`, `Degree`, every System symbol are excluded), found after
evaluating the body once.

## 2. What Mathilda already provides (probed on v0.7621)

Probed with `./Mathilda -file` under `TimeConstrained[..., 2]`.

| Routine | Behaviour on the probes | Use here |
|---------|-------------------------|----------|
| `Solve[eq, x, Reals]` polynomial / rational | exact roots, `Root` objects, < 1 ms (degree 50: 0.2 s) | zeros, critical points, inflections, poles |
| `Solve` trig | families `ConditionalExpression[a + b C[1], C[1] ∈ Integers]`, < 1 ms; also `Sin[1/x]` (`1/(2 Pi C[1])`) and `Sin[x^2]` (`Sqrt[8 Pi C[1] ...]` with `C[1] >= 1`) | representatives `C[1] = -2..2`; a family marks the feature set unbounded |
| `Solve` Gaussian / `x Exp[-x]` / `ArcTan''` / logistic'' | exact (`±1/Sqrt[2]`, `2`, `0`, `0`) | inflections of transcendental bodies |
| `Solve` `Cos[x] == x`, `Exp[x] + x^3 == 5`, `(Sin[x]/x)' == 0`, `Gamma' == 0` | declines (returns unevaluated) quickly | fall through to `NSolve` / sampling |
| `Solve[D[Floor[x], x] == 0]` | **`$RecursionLimit::reclim`** after 0.2 s | never hand Solve a body with Floor-like / Piecewise / unevaluated `Derivative` heads; contain overflow anyway |
| `Solve` on the logistic `1/(1+Exp[-x])''` | right answer, but leaks `Power::infy` | every probe runs under a quiet region |
| `NSolve[eq && a < x < b, x, Reals]` transcendental | `Exp[x] + x^3 == 5`: instant; `x Sin[x] == 1` on ±1000: ~600 roots instantly; `Sqrt` + `Log`: 0.1 s; `(Sin[x]/x)' == 0` on ±100: **> 1 s** | second tier when Solve declines, 0.2 s budget, box ±100 |
| `NSolve` 2-D, polynomial gradient | `x^4 + y^4 - 4 x y`: instant | Plot3D critical points |
| `NSolve` 2-D, `Sin[x] Cos[y]` with box | instant, all critical points | Plot3D critical points |
| `NSolve` 2-D, `x Exp[-x^2-y^2]` (no box) / `Sin[x y]` gradient (box) | **times out (> 1 s)** | small budget; grid scan is the backstop |
| `Solve[{h == 0, D[h, y] == 0}, {x, y}, Reals]` | circle, ellipse, folium: exact, ~1 ms; hyperbola `x y == 1`: `{}` | x-extent of a curve `h = 0` (and symmetrically y) |
| `Reduce[1 - x^2 >= 0, x, Reals]`, `Reduce[1 - x^2 - y^2 >= 0, {x, y}, Reals]` | exact intervals | not needed: radicand roots + sampling cover it more generally |
| `Reduce[Sin[x] >= 0, ...]`, `Reduce[Element[Log[x-2], Reals]]` | unevaluated | — (no `FunctionDomain`) |
| `D` | fast; `D[Abs[u]]` is `Abs'[u]`, which is **not numeric** (`Abs'[2.]` stays) | derivatives; sampling treats a non-numeric value as undefined, so cusps of `Abs` come from Solve on the body and from the jump/kink detector |
| `Limit` at ±∞, one-sided | correct and fast (`ArcTan`, oblique `(2x^3+1)/(x^2+1) - 2x → 0`, `Log` at 0⁺) | not used for the x-window (asymptotes are already features as points; the horizontal level matters only to the y-range, which the plotter clips) |
| `MaxValue`, `ArgMax`, `NMaximize` | correct, ~60 ms (`ArgMax`) | not used: `Solve[f' == 0]` gives every critical point at once, cheaper than one global extremum |
| `Together`/`Denominator` | `(x-1)(x^2-4)` from a sum of fractions; `Tan[x]` stays `1` | poles of rational parts |
| `CountRoots` | correct | not needed once roots are isolated |
| Plot's `Exclusions -> Automatic` (`collect_jump_args`) | finds `Floor`/`UnitStep`/`Sign`/`Tan`/`Sec`/`Cot`/`Csc`/negative powers | shared (made non-static) as the source of jump and pole equations |
| `FunctionDomain`, `FunctionPeriod`, `FunctionSingularities`, `FunctionDiscontinuities`, `FunctionRange`, `FunctionMonotonicity` | **absent** | internal C helpers below |
| `Compile` / autocompile | 0.2 µs per sample vs 2.5 µs interpreted | sampling path, interpreter fallback |

Integrate's Newton-Leibniz cut finder (`src/calculus/integrate_newton_leibniz.c`,
`NL_CUTS`) lists branch cuts of antiderivatives in the complex plane; the plot
question is the real domain, where a cut is a domain endpoint or a jump that the
sampler finds directly. It is not reused.

## 3. Feature taxonomy

A *feature* is a point `x0` (Plot) or a point `(x0, y0)` (Plot3D) the window must
contain, tagged with a kind:

| Kind | 1-D source | 2-D source |
|------|-----------|-----------|
| zero | `Solve[f == 0]`; sign change of `f` | zero curve of `f`: bounding points of `{f == 0, f_y == 0}`; grid sign changes |
| extremum / critical | `Solve[f' == 0]`; sign change of `f'` | `Solve`/`NSolve[{f_x == 0, f_y == 0}]` (maxima, minima, saddles); grid cells where `f_x` and `f_y` both change sign |
| inflection | `Solve[f'' == 0]`; sign change of `f''` | sections `f(x, y0)` and `f(x0, y)` through the origin and each critical point (1-D inflections); ridges and valleys appear as extrema of sections |
| cusp / kink | zero of `f` at an `Abs` argument (Solve); sign change of `f'` across an infinite or undefined `f'` (`x^(2/3)`, `Surd[x, 3]`) | as sections |
| pole / singular | `Solve[Denominator[Together[f]] == 0]`; bases of negative powers; `Cos[u] == 0` for `Tan[u]`, `Sec[u]`, `Sin[u] == 0` for `Cot`, `Csc`; sign change across a blow-up | singular curve `h = 0` of a denominator: bounding points; grid jump cells |
| jump | `UnitStep[u]`, `Sign[u]`, `HeavisideTheta[u]`: `u == 0`; jump detector | grid jump cells |
| domain endpoint | radicand `== 0` (`Sqrt`, fractional powers), `Log[u]`: `u == 0`, `ArcSin`/`ArcCos`: `u == ±1`, `ArcCosh`: `u == 1`, `ArcTanh`: `u == ±1`; real/non-real transitions while sampling | boundary curve: bounding points; grid definedness transitions |
| period | structural (§4.1) | per direction (§4.1) |

A Solve *family* (a solution with `C[1]`) contributes its members `C[1] = -2..2`
that satisfy the family's condition, and marks the feature set *unbounded*.

## 4. The 1-D estimator

### 4.1 Periodicity (internal `FunctionPeriod`)

Structural: `f` is periodic in `x` with period `P` when every occurrence of `x`
lies inside `Sin`/`Cos`/`Sec`/`Csc` (base period `2 Pi`), `Tan`/`Cot` (`Pi`),
`Mod[u, m]` (`m`) or `SawtoothWave`/`SquareWave`/`TriangleWave` (`1`) whose
argument `u` is linear in `x` with a numeric non-zero slope `a` (checked by
evaluating `u` at three points: `u(0)`, `u(1)`, `u(2.5)` collinear). The period of
that occurrence is `base / |a|`; occurrences combine by LCM when every ratio is
rational with denominator ≤ 24 (`P = P1 * p` for `P_i/P1 = p/q`). An LCM more than
40 times the smallest period (`Sin[x] + Sin[Sqrt[2] x]`, quasi-periodic) is
treated as non-periodic. A periodic `f` gets the window `[-P, P]` (two periods,
centred), subject to the safeguards (§6). Bounds on `P`: `1e-12 < P < 1e12`.

### 4.2 Symbolic stage

`f` is the body evaluated once with `x` unbound. `f1 = D[f, x]`, `f2 = D[f1, x]`
(skipped when the leaf count exceeds 4000). The equations

- `f == 0`, `f1 == 0`, `f2 == 0`,
- `Denominator[Together[f]] == 0`,
- the jump/pole arguments of Plot's `Exclusions -> Automatic` collector,
- the domain-boundary arguments of §3,

go one at a time to `Solve[eq, x, Reals]`, then, when Solve declines (returns
unevaluated), to `NSolve[eq && -100 < x < 100, x, Reals]`. Each call runs inside
`TimeConstrained` (Solve 0.25 s, NSolve 0.2 s), inside a quiet region (no message
leaks, nor reaches an enclosing `Check`), with a `$RecursionLimit` overflow
contained (`eval_overflow_clear`). An equation containing `Piecewise`, `Floor`,
`Ceiling`, `Round`, `IntegerPart`, `FractionalPart`, `Mod`, `Max`, `Min` or an
unevaluated `Derivative[...][h]` is not sent (the `reclim` probe). The whole stage
has a 1.2 s budget; once spent, remaining equations are skipped. Solutions are
numericized with `N`; only finite reals are kept, at most 256 per equation.

### 4.3 Numeric stage (fallback and complement)

`f`, `f1`, `f2` are autocompiled when possible, else evaluated by the interpreter
with `x` bound (Block-style shadowing, `iter_spec_shadow`). A sample is *defined*
when it is a finite real (a non-negligible imaginary part, a non-numeric value or
an overflow are undefined).

Grids: a log grid `±10^t`, `t = -4, -3.95, ..., 8` (plus 0), and uniform grids of
401 points on `[-S, S]` for `S = 1, 10, 100`. An isolated defined sample between
undefined ones (`x^x` at a negative integer) counts as undefined. Between
consecutive samples:

- a defined/undefined transition is bisected to a domain endpoint, unless the
  defined side is `> 1e250` in magnitude or exactly 0 (machine overflow, as in
  `Exp[x]` past 709, or underflow: not a domain boundary);
- a strict sign change of `f`, `f1` or `f2` (or an *isolated* exact zero sample;
  a run of zeros is an identically zero stretch or an underflow) is bisected to a
  zero / critical point / inflection — across a pole the bisection converges to
  the pole, which is a feature either way. On the log grid the derivatives are
  read only for `|x| <= 100`: far out their terms overflow (`(1 + E^-x)^3` past
  `x = -236` turns the logistic's `f''` sign spuriously), and the uniform grids
  cover `|x| <= 100` anyway. A derivative free of `x` (a line's `f''`) is
  dropped;
- (uniform grids) a jump: `|Δf|` more than 20 times both neighbouring `|Δf|`,
  bisected by keeping the half with the larger difference; kept only if the
  difference does not shrink below a quarter of its initial value (a steep smooth
  step shrinks, a jump or a pole does not), and only if it exceeds `1e-9` of the
  grid's largest `|f|` (an underflow to 0 is not a jump).

Bisection stops at a relative width of `1e-12` of the bracket or 64 steps. The
stage stops at the global budget (§5); at most 4096 features.

### 4.4 Window selection

Features are sorted and merged within `1e-8 max(1, |x|)`.

1. **Unbounded features.** There are infinitely many features when the symbolic
   stage found an *outward* family (its members `C[1] = -5..5` spread more than
   1.5 times as far as the members `-2..2`: `Pi C[1]`, but not the accumulating
   `1/(2 Pi C[1])` of `Sin[1/x]`), a Floor-type step of `x`, or when on one side
   at least 24 features lie beyond `|x| = 10`, spread over two or more decades
   `[10^d, 10^(d+1))`, `d >= 1`, of three or more each (the poles of `Gamma`, the
   zeros of `x Sin[x]`). The window is then the smallest symmetric `[-S, S]`, `S`
   on the 1-2-5 ladder from `1e-6` to `1e4`, holding at least 6 features (if none
   does, the largest `|x| <= 1e4` among them).
2. **Far outliers.** Over every gap, split into the two sides; the kept side has
   more features (on a tie, the one nearer the origin). The other side is dropped
   when the gap exceeds 20 times the kept width (floored at `1e-6 max |x|`) and
   either it has fewer features or the gap exceeds 1000 times a non-zero kept
   width. The widest such gap is applied, and the search repeats.
   `(x - 10^8)(x^2 - 1)` keeps the cluster at `[-1, 1]` (features `±1`, `-5e-9`
   on one side, the inflection, extremum and zero at `3.3e7`, `6.7e7`, `1e8` on
   the other); `Log[x]`'s `{0}` and `{1}` are kept together.
3. **Hull and padding.** For the hull `[a, b]` of width `W`: pad by `W/2` each
   side. A single point `c` (`W` negligible) gets `[c - h, c + h]` with
   `h = max(10, |c|/10)`.

No features at all: the default `[-10, 10]`.

## 5. Budgets

| Stage | Budget |
|-------|--------|
| each Solve | 0.06 s (`TimeConstrained`) |
| each NSolve | 0.03 s (the numeric stage covers the same box) |
| symbolic stage total | 0.3 s |
| numeric stage | until 2.0 s since entry (checked per sample row) |
| 40-digit probes (§10.1) | at most 400 per estimate |
| Plot3D: gradient Solve/NSolve | 0.04 s / 0.024 s; curve bounding Solves 0.02 s each; sections 0.25 s each; total 3 s |

(The first draft had Solve 0.25 s, NSolve 0.2 s, a 1.2 s symbolic stage and
0.5/0.3/0.2 s in 2-D; a Solve that succeeds is exact and fast, one that times
out found nothing the sampling does not, so the long budgets only made the
transcendental inputs slow: `x^x` 450 ms, `Sin[x]/x` 420 ms, `Zeta[x]` 1.3 s.)

All budgets scale with `MATHILDA_TC_SCALE` (`mth_tc_scale`), like every other
internal TimeConstrained. Typical inputs finish in a few milliseconds: the
budgets bind only for pathological bodies.

## 6. Safeguards

Applied to every candidate window, in order, for both estimators (per axis in 2-D):

1. **Finite, real, ordered.** A non-finite bound, or `lo >= hi`, falls back.
2. **Magnitude cap.** `|lo|, |hi| <= 1e15`; beyond that, fall back.
3. **Minimum width.** `hi - lo >= max(1e-10, 1e-6 |centre|)`; a narrower window is
   widened about its centre (doubles keep ≥ 1e6 distinct samples).
4. **Domain trim.** If the window's ends are undefined, each end is moved to the
   domain boundary (found by bisection between the outermost undefined and the
   first defined sample). `Log[x]`, `Sqrt[x]` → left end exactly `0`.
5. **Defined fraction.** On 401 uniform samples (2-D: 41 × 41) at least 20% must be
   defined; otherwise fall back.
6. **Nice rounding.** A non-periodic, non-trimmed end is rounded outward to a step
   of `gfx_nice_step(W, 20)`; trimmed and periodic ends are kept exact (a trimmed
   end within `1e-6 W` of a round value is snapped to it, so `Log[x]` starts at 0).

Past the budget (a slow body), steps 4–5 sample 41 points instead of 401.

**Fallback chain:** the default `[-10, 10]`, domain-trimmed by (4) (`Log[x]` and
`Sqrt[x]` → `[0, 10]`, `Sqrt[-x]` → `[-10, 0]`); if even that fails (5) (a body
undefined almost everywhere, or a constant), `[-10, 10]` as is. Any failure in any
method (timeout, decline, overflow) only removes that method's features; the
fallback chain guarantees a window.

## 7. The 2-D estimator

1. **Periodic directions.** §4.1 per variable, the other variable treated as a
   constant (its occurrences must not share an argument with the periodic
   variable's slope, which must be numeric). A periodic direction gets `[-P, P]`.
2. **Critical points** (maxima, minima, saddles): `Solve[{f_x == 0, f_y == 0},
   {x, y}, Reals]`, then `NSolve` of the same with the box `-100 < x, y < 100`.
3. **Curves.** For each curve `h = 0` — the zero set of `f`, the denominator of
   `Together[f]` (singular curves, `1/(x^2 + y^2 - 1)`), the domain-boundary
   arguments (`Sqrt[1 - x^2 - y^2]`) — its bounding points: `Solve[{h == 0,
   D[h, y] == 0}]` gives the x-extremes, `{h == 0, D[h, x] == 0}` the y-extremes.
4. **Sections** through the origin and each of up to four critical points: the
   1-D symbolic stage on `f(x, y0)` and on `f(x0, y)` gives inflections, ridges,
   valleys, and one-dimensional features of curves the bounding solves missed.
5. **Grid scan.** On 41 × 41 grids over `[-S, S]^2`, `S = 1, 10, 100`, cells are
   marked per class: zero curve (sign change or exact zero of `f`), domain
   boundary (definedness change, overflow/underflow excepted), jump (as in 1-D,
   along both axes, relative to the grid's largest `|f|`), ridges/valleys (`f_x`
   changes sign along x, `f_y` along y) and critical cells (both). A class
   contributes the hull of its cells only when it is *localized* — clear of every
   edge of the grid, so not an unbounded curve (the zero curve of
   `x^3 - 3x + y^2` leaves through the y-edges at every scale, and its x-extent
   there is the grid's, not the function's) — and, per axis, *resolved*: it
   reaches beyond 4 grid steps, or the grid is the finest (near the origin a
   finer grid places it better; at `S = 100` a step is 5). Ridge and critical
   classes are skipped on a grid where a partial derivative is exactly 0 at over
   5% of the nodes: it has underflowed there (`x Exp[-x^2 - y^2]` beyond
   `r = 27`), and its sign changes stop at the underflow, so the class would look
   bounded when it is not.
6. **Per-axis selection.** The x-coordinates of all features go through §4.4, as
   do the y-coordinates, so anisotropic scales (`Sin[100 x] + y^2`) get
   independent axes. An axis with no localized feature (a valley `x^2` along `y`)
   takes the other axis's window width centred at 0; with neither, `[-10, 10]^2`.
7. **Safeguards** §6 per axis, and the defined fraction on a 41 × 41 grid. Domain
   trim in 2-D: each axis is shrunk to the bounding box of the defined region,
   whose extreme defined samples are pushed out to the boundary by bisection
   toward their undefined neighbours (`Sqrt[1 - x^2 - y^2]` → exactly `[-1, 1]^2`).

## 8. Test plan (`tests/test_plot_range.c`)

Plot (1-D):

- polynomials: `x^2 - 4` ⊇ `[-2, 2]`, `x^3 - 3x` ⊇ `[-√3, √3]`, high-degree;
- rational: `1/(x^2 - 1)` ⊇ `[-1, 1]`, `1/x`, `(x^2 + 1)/(x - 1)`;
- periodic: `Sin[x]` = `[-2π, 2π]`, `Tan[x]` = `[-π, π]`, `Sin[x] + Cos[2x/3]` (LCM
  `6π`), `Sin[10^6 x]` (period `2π·10^-6`), `Sin[x]^2 Exp[Cos[x]]`;
- cusps: `Abs[x - 3]` ∋ 3, `x^(2/3)` starts at 0, `Surd[x, 3]`;
- `Exp[x]` default; `Exp[-x^2]` ⊇ `±1/√2`; `x Exp[-x]` ⊇ `[1, 2]`;
- domains: `Log[x]` starts at 0 and contains 1; `Sqrt[x]` = `[0, ...]`, `Sqrt[-x]`,
  `Sqrt[1 - x^2]` = `[-1, 1]`, `ArcSin[x/5]` within `[-5, 5]`;
- jumps: `UnitStep[x - 2]` ∋ 2, `Floor[x]` finite;
- infinitely many: `Sin[1/x]` small, `x Sin[x]` bounded by 10;
- safeguards: constants (`3`, `Pi`) → `[-10, 10]`; `10^-9 x`; `Exp[x^2]`;
  `(x - 10^8)(x^2 - 1)` keeps `[-1, 1]` readable; `x - 10^8` contains `10^8` with a
  width ≥ 1e-6·10^8; features only at large x (`Exp[-(x - 1000)^2]` ∋ 1000);
  undefined almost everywhere (`Sqrt[-x^2 - 1]`, `Log[-Abs[x] - 1]`) → `[-10, 10]`;
  every result finite, ordered, non-degenerate, at most 1e15;
- no leaks of messages (`Check` returns the value);
- `Plot[f]`, `Plot[f, x]`, `Plot[f, x, opts]` produce a Graphics whose stored
  `PlotRange` x-side equals the estimate; `Plot[f]` with two free variables emits
  `Plot::novar`.

Plot3D (2-D):

- `x^2 + y^2` around 0; `x^4 + y^4 - 4 x y` ⊇ `(±1, ±1)`; `x^3 - 3x + y^2` ⊇ `x = ±1`;
- saddle `x^2 - y^2`; Gaussian `Exp[-x^2 - y^2]` ⊇ `±1/√2`;
- singular curve `1/(x^2 + y^2 - 1)` ⊇ `[-1, 1]^2`; domain `Sqrt[1 - x^2 - y^2]` =
  `[-1, 1]^2`;
- periodic `Sin[x] Cos[y]` = `[-2π, 2π]^2`; mixed `Sin[x] + y^2`;
- anisotropic `Sin[100 x] + y^2` (x width ≪ y width);
- valley `x^2` (y-axis inherits a width); constants → default; undefined → default;
- `Plot3D[f]` and `Plot3D[f, x, y]` produce Graphics3D with the estimated ranges.

## 9. Tuning against the first draft

Measured on the probe set of §8 (`./Mathilda -file`, every estimate in under
0.5 s; most in 1–20 ms):

- Bisection tolerance was relative to the grid's scale; on the log grid (scale
  `1e8`) that is `0.1`, so the isolated undefined point of `1/x` at 0 became two
  "domain endpoints" at `±1e-4` and a window of width `4e-4`. Now relative to the
  bracket.
- Overflow (`Exp[x]` past 709 read as a domain end, `[-5000, 709]`) and underflow
  (runs of exact zeros read as roots) needed the rules in §4.3.
- The outlier rule split only at the single widest gap; for `(x - 10^8)(x^2 - 1)`
  the three gaps are equal thirds, so it never fired. It now scans every gap.
- The unbounded ladder asked for 12 features; `Cos[x] - x` then got `[-20, 20]`.
  Six gives `[-10, 10]`, and `x Sin[x]` gets `[-5, 5]`.
- In 2-D, coarse-grid features near the origin (a zero at a node of the `S = 100`
  grid placed at `2.5`) and unbounded curves made windows lopsided; hence the
  localized/resolved rules of §7.5.

Possible public helpers (kept internal, as the user names public heads): the
structural period finder (`FunctionPeriod`), the domain-boundary/singularity
collector (`FunctionSingularities`/`FunctionDiscontinuities`), and the
curve-bounding solve (`{h == 0, D[h, y] == 0}`, a bounding box of an implicit
curve).

## 10. Revisions for issues #337–#342

### 10.1 Machine artefacts are not features (#337, #338)

Two kinds of machine sample look like features and are not.

- **Rounding noise in a derivative.** `(x^2 - 1)/(x + 1)` is the line `x - 1`,
  but its `f''` as `D` writes it is a sum of terms that cancel, and the samples
  are noise of both signs: 465 "inflections" and the window `{-0.0005, 0.0005}`.
  Far out, `f''` of `(x^3 + 1)/(x^2 + 1)` and `f'` of `x Sin[1/x]` cancel to an
  *exact* machine 0 at `10^8`, which the isolated-zero rule read as a root.
- **Overflow of an intermediate.** `7 (3/7)^x` evaluates as `3^x 7^(1 - x)`,
  whose `7^(1 - x)` overflows past `x = -364` while the value is about `10^134`;
  `Log[E^x]` is moderate where `E^x` overflows. The defined side is far below
  the `1e250` overflow rule, so these were domain ends.

Both are settled by evaluating the same expression with the variables bound to
40-digit numbers (`pr_hp_eval`): Mathilda's arbitrary-precision reals carry 40
digits through the cancellation and have a wide exponent range. A value that
cancels to 0 even at 40 digits (`f''` of `Log[1 + E^(2 x)]` at `x = 60` is
`10^-52` beside terms of 4) is retried at 150. The rules:

- a sign change of `f'` or `f''` is a feature only when the two ends are not, at
  40 digits, reals of the same sign (an end that is 0 even at 150 digits is
  noise); a sign change inside a run of three or more consecutive ones is not
  probed at all: the samples alternate, so they resolve nothing there (noise,
  or aliasing of an oscillation faster than the grid);
- an isolated exact 0 of `f'`/`f''` is a feature only within `|x| <= 100` on
  the log grid, and only when its 40-digit value is small beside its
  neighbours' or they change sign;
- a definedness transition of `f` is a domain end only when the undefined
  sample, and the next one beyond it, are undefined at 40 digits too (the
  undefined sample can be the boundary itself: `x^x` at 0); after bisection,
  the point just past the end is probed again (`E^(1/x)` toward `0+` stops at
  the overflow at `0.0014`, short of the singularity); a defined sample with
  nothing defined right beside it (`x^x` at a negative integer) is skipped
  without probing;
- the domain trim of §6 does not cut at an end undefined in machine arithmetic
  only (`E^(100 x)` keeps `{-10, 10}`).

Cheaper first: the derivatives are taken of `Together[f]` when that is no
larger, and each derivative is replaced by its `Together` when no larger, so
most cancellations never reach the samples; the denominator as written (not
only that of `Together[f]`) is solved, so the hole of a removable singularity
stays a feature. A derivative that neither compiles nor evaluates in under
50 µs (`Zeta'` is numerical differentiation) is not sampled.

### 10.2 The scale beyond the features (#341)

After the window is chosen from the feature hull (`pr_widen_1d`):

- **Finite limits.** The limit at each infinity is read off `f` at `10^6`,
  `10^8`, `10^10`, `10^12` (converged when the last step is under 5% of the
  drift: `Log[x]` has none). Toward a finite limit `L` an end moves out until
  `|f - L|` is within 2% of the range of `f` over the window (and `L`), found by
  doubling then bisection, kept only if `f` is monotone over the extension.
  The range is taken over that side's half of the window: a blow-up on the
  other side (`E^(1/x)` toward `0+`) says nothing about the approach here.
  `20 + 70 E^(-0.05 t)` gets `{-10, 70}`, the half-life `100 (1/2)^(t/5730)`
  `{-2000, 34000}`, the logistic `500/(1 + 49 E^(-0.03 t))` `{-20, 280}`.
- **Half-lines.** When the other end of the hull is a domain end (undefined
  just outside it, at two distances, so not a pole), the free end moves until
  `f` has changed, beyond the hull, by as much as it varies across it: `Log[x]`
  gets `{0, 3.6}`, `x^x` `{0, 1}`.
- A window from a hull of some width grows by at most half that width a side
  (the half-line end by the full width): the extrema of `x/(1 + x^2)` stay
  readable. A window from one feature or none is extended freely. A hull of
  more than ten features is left alone (`Sin[1/x]`).
- **The origin.** A cluster within three of its widths of the origin is widened
  to include it (`Sum[x^k/k!, {k, 0, 5}]`: zero and inflection at -2.2, -1.6).
- **Conditions.** The comparisons in `Piecewise`, `If`, `Which` and `Boole`
  conditions give equations `a - b == 0`, so the corner of
  `Piecewise[{{0, x < 100}, {x - 100, x >= 100}}]` at 100 is a feature; so are
  the limits of `Clip`.
- **Envelopes.** The `[-S, S]` of an unbounded feature set is set by how
  densely the features lie (`Exp[-x^2] Sin[10 x]`: `S = 0.65`), not by the
  envelope. Each side grows by bands of width `S`, at most three, while the
  oscillation (the range of `f` less its chord) in the next band is at least
  20% of the window's and at most 80% of the previous band's: decaying but
  still visible. A steady (`x + Sin[x]`) or growing (`E^-x Cos[5 x]` to the
  left) oscillation is not followed.
- **Accumulating families.** A Solve family is outward (unbounded) only when
  its members far in `C[1]` are also the largest; the one-sided
  `1/Sqrt[Pi C[1] ...]` families of `Sin[1/x^2]` spread as they accumulate at
  0, and made the window `{-0.0002, 0.0002}` (now `{-2.2, 2.2}`).
- **Waves.** A quasi-periodic `f` (all occurrences periodic, no common period)
  gets two periods of its slowest wave instead of a feature window; an
  unbounded feature set gets at least two periods of the slowest wave of a
  linear argument anywhere in `f` (`x Sin[x]`: `{-6.5, 6.5}`).

### 10.3 Plot3D (#339, #340)

- The sections through the origin run the full 1-D stage (sampled too), and a
  section with infinitely many features makes its axis unbounded:
  `Sin[x^2 + y^2]` gets `{-5, 5}` per axis (from 102 wide and off centre). On
  an unbounded axis the ladder asks for 12 features (6 in 1-D): the grid of a
  surface resolves more. When `f(x, y) = f(y, x)` the y-section is the
  x-section.
- Quasi-periodic directions get two periods of the slowest wave
  (`Sin[Sqrt[2] x] Cos[x - y]`, `Cos[x] + Cos[y] + Cos[Sqrt[2] (x + y)]`); when
  both directions are periodic nothing else is computed.
- A grid class within two grid steps is a point at that resolution and
  contributes its centre; a grid feature within its grid step of an exact
  (Solve) feature is that feature. The cells around the singular point of
  `x^2/(x^2 + y^2)` are then one point at the origin, and a single point gets
  `c ± 10` as in 1-D.
- An axis in which `f` is even or odd (eight scattered points) gets a window
  symmetric about 0.
- A section through the origin that is free of its variable (`Sin[x] E^(-y^2)`
  is 0 along `x = 0`; `x^2/(x^2 + y^2)` is 1 along `y = 0`) is replaced by the
  section through 1.
- A single feature has no scale of its own (1-D gives it `c ± 10`); on a
  surface it takes the other axis's width when that axis has a scale from a
  hull (not a period: `Sin[100 x] + y^2` is a valley along `y` at any scale).
  The monkey saddle `x^3 - 3 x y^2` gets `{-1.2, 1.2}^2`, `y/(1 + x^2)` the
  same.

### 10.4 Several curves and the variables (#342)

- `Plot[{f, g, ...}]`: for up to ten pairs, the zeros of `f - g` (Solve and a
  numeric scan of the difference) give a window that joins the hull; a pair
  whose difference is periodic or meets infinitely often is skipped (two waves
  keep their own windows). `{x^2, 100 x}` gets `{-50, 150}`.
- Free variables exclude the iterator variables of `Sum`, `Product`, `NSum`,
  `NProduct`, `Integrate`, `NIntegrate`, `Table`, `Do` (their bounds are read)
  and the locals of `Module`, `Block`, `With`, `Function`.
- When the evaluated body does not have the needed number of free variables,
  the held body is read instead: `x = 3; Plot[x^2]` plots in `x`, as
  `Plot[x^2, {x, -1, 1}]` does; `g = Sin[w]; Plot[g]` still plots in `w`.

## 11. Accumulating features and a limit (`x Sin[1/x]`, v0.7649)

A window whose hull holds more than ten features (oscillation accumulating at
a point) used to skip the scale widening altogether: those features are the
picture. `x Sin[1/x]` got {-0.65, 0.65}, cut mid-way up its rise to the limit
1. Now each side of such a window still widens toward a finite limit, but only
when the curve at the window end is farther from the limit than half the range
of f over the hull (the features' amplitude), and by at most half the window:
`x Sin[1/x]` gets {-1.3, 1.3}, the oscillation still readable and the approach
to 1 shown. `Sin[1/x]`, whose tail is no larger than its oscillation, keeps
{-2, 2}.

## 12. Feature routines: one pool, tagged sources, classifiers (v0.7651–v0.7654)

The estimators used to pour every feature into one untagged list inside two
monolithic bodies. Each feature set is now found by a routine of its own,
public in the `Plot`EstimatePlotRange`` / `Plot3D`EstimatePlotRange``
contexts (reference: `docs/spec/builtins/graphics.md`), and the estimators are
composed from the same machinery.

**Files.** `src/graphics/plotrange_internal.h` holds what the estimator and
the routines share (scope and guarded evaluation, samplers, the 40-digit
probes, `DVec`, periodicity, derivatives, the Solve readers, the candidate
pools). `plotrange.c` keeps the stages and the window selection;
`plotrange_features.c` holds the 1-D routines and classifiers,
`plotrange_features2d.c` the 2-D ones.

**One pool per function.** `pr_pool1_build` runs the symbolic stage (§4.2)
and the numeric stage (§4.3) exactly once and keeps, besides the candidate
positions, what was computed on the way: `f'` and `f''` as sampled (the
derivative cache), the `Solve` families (`C[k]`), and per source whether it
has infinitely many. `pr_pool2_build` does the same for the 2-D stages
(gradient, curves, sections, grid scans) and additionally records the points
behind the per-axis coordinates: `Solve`'s solutions (exact) and, per grid
class, the extreme cells of the finest grid that localizes it (placed to the
grid step), every critical cell, and whether a class reaches a grid's edge
without being localized on any grid (an unbounded curve).

**Source tags.** Every candidate carries the source that produced it:

| Tag | Source |
|---|---|
| `F`, `F1`, `F2` | `f`, `f'`, `f''` `== 0` solved; exact zeros and sign changes of the sampled `f`, `f'`, `f''` |
| `DEN` / `HOLE` | `Denominator[Together[f]]` / `Denominator[f]` as written |
| `POLE` | `Tan`/`Sec`/`Cot`/`Csc` and negative-power arguments |
| `STEP` | `UnitStep`/`Sign` arguments; `Piecewise`/`If`/`Which`/`Boole` conditions (Floor-type steps mark it unbounded) |
| `DOMAIN` | radicands, `Log`/`ArcSin`/`ArcCos`/`ArcCosh`/`ArcTanh`/`ArcCoth` arguments; numeric domain transitions |
| `KINK` | `Abs`/`Max`/`Min`/`Clip` kinks |
| `NUMJUMP` | numeric jumps on the uniform grids |
| `SECTION`, `CRIT`, `RIDGE` | 2-D: section features, critical points / cells, grid ridges |
| `CURV` | the curvature source (below) |

The equation list keeps its order and the scans their sequence, so tagging
changes nothing that is computed — in particular not which equations a
spent budget skips, nor which probes the 400-probe allowance covers.

**Ownership and composition.** Each kind *owns* a set of sources, a partition
(Zeros `F`; Extrema `F1`; InflectionPoints `F2`; Cusps `KINK`; Jumps `STEP`,
`NUMJUMP`; DomainBoundaries `DOMAIN`; VerticalAsymptotes `DEN`, `POLE`; Holes
`HOLE`; in 2-D CriticalPoints `CRIT`, ZeroCurves `F`, SingularCurves `DEN`,
`POLE`, Jumps `STEP`, `NUMJUMP`, DomainBoundaries `DOMAIN`, `KINK`, with
`SECTION`/`RIDGE` the estimator's own). The estimator's candidate set is the
union of every kind's own sources (`pr_estimator_candidates_1d/_2d`), plus
any source no kind owns — the single list of before, by construction. The
golden table of 205 windows (the plot suite's functions and ~80 more) was
byte-identical after the refactor, the time per estimate unchanged
(2.86 s -> 2.55-2.71 s over the table, within noise).

**Draws and classifiers.** A routine *draws* on a wider mask than it owns
(a pole is found as a denominator zero, a pole argument, a sign change of `f`,
a numeric jump; a `Log` end is a domain boundary and a vertical asymptote) and
classifies each candidate from `f` near it, at a probe distance `H` of
`1e-3 max(1, abs(x0))` kept within a quarter of the distance to the nearest
other candidate (the zeros of `Sin[1/x]` crowd 0):

- *Zero*: `f(x0)` defined and 0, or under `1e-6` of `f` at `x0 -+ H`.
- *Extremum*: `f` continuous (the steps to `x0 -+ H/100` clearly smaller than
  to `x0 -+ H`) and `f(x0)` strictly above or below both sides at `H` and
  `H/10`.
- *Inflection*: continuous, `f''` of opposite strict signs at `x0 -+ H` — the
  cached `f''`, its sign confirmed at 40 digits, else a second difference.
- *Cusp*: continuous, one-sided slopes at `H` and `H/100` differing by an
  amount that does not shrink (on a smooth curve it shrinks in proportion).
- *Jump*: one-sided values at `H/100` and `H/10^4` settled (within a tenth of
  the jump), not growing, and different.
- *Domain boundary*: real on one side at `H` and `H/100`, not real on the
  other at both and at 40 digits (an overflow is not a boundary).
- *Vertical asymptote*: `abs(f)` at `H`, `H/100`, `H/10^4` increasing without
  decelerating (`Log[x]` gains equal amounts; a value converging to a limit
  gains less each time); 40-digit magnitudes past the machine range
  (`E^(1/x)` toward 0+).
- *Hole*: not real at `x0` (also at 40 digits), real on both sides with one
  finite limit.

Extrema, inflections and cusps read `f` through its **real-root reading**
when `f` is not real on one side but that reading is (`u^(p/q)`, `q` odd, as
`Surd[u, q]^p`): `x^(2/3)` has its cusp and minimum at 0, `Sqrt[x]` none.

**Infinite sets.** A kind is infinite when a pool family of a drawn source
has at least two members (`C = -3 .. 3`) of the kind, for Jumps when a
Floor-type step is present, or when its points crowd the outer decades
(§4.4). A family whose value at `C -> Infinity` is finite accumulates there
(`1/(2 Pi C[1])` at 0); otherwise the period is the common spacing of the
points nearest the origin.

**Curvature.** `CurvatureRegions` samples `kappa` of the graph as drawn in
the estimator's window (x by `W`, `f` by its 2–98 percentile range and the
0.618 aspect ratio; 1/kappa is the radius of curvature in window widths) on
801 points: high where `kappa >= max(3 median, 1)`, low where
`kappa <= 0.05` over at least 5% of the window, peaks the local maxima in the
high runs. 3 x median rather than 5: a parabola on `{-10, 10}` peaks at 4.3
times its median, a Gaussian surface at 3.5 times. In 2-D the larger principal
curvature of `z = v(X, Y)` (box ratios `{1, 1, 0.4}`, fundamental forms) on a
61 x 61 grid, regions as connected components.

**The curvature source (v0.7654).** The bends of the picture join the
estimator's features (`PR_SRC_CURV`): after the window is chosen, the
curvature peaks in it that lie outside the feature hull are added and the
window chosen again. Unrestricted (peaks above 3 median, or only those
outside the hull), 36 of the 205 golden windows changed, many for the worse:
an exponential always bends where the window cuts its growth, so following
the bend moves the window along the growth (`Exp[x]` `{-10, 10}` ->
`{-4, 17}`, `5 (2/5)^x` -> `{-17, 4}`, `x^10 - 1` `{-2, 2}` -> `{-3, 3}`), and
a vertical tangent at a domain end is the tightest bend there is (`Sqrt[x]`
`{0, 10}` -> `{0, 0.044}`, `x^(2/3)`, `Sqrt[x - 1]`). Peaks above 10 median
left 24 changes, still those. The source is therefore restricted to a
**bounded transition**: finite limits at both ends (§10.2's limit test), and
`f` no larger on the window than ten times the scale of those limits. Only
for such a curve are the bends properties of `f` rather than of the window.
Six windows change, each judged on a rendered plot: `Tanh[10 x]`
`{-10, 10}` -> `{-0.6, 0.6}` (was a step; now the S shape), `Tanh[x]` ->
`{-4, 4}`, `Erf[x]` -> `{-3.5, 3.5}`, `1/(1 + Exp[-x])` -> `{-6, 6}`,
`ArcTan[x]` `{-35, 35}` -> `{-15, 15}` (the bend readable, 96% of the limit
reached), `ArcTan[x/1000]` likewise. No 2-D curvature source: Plot3D's windows
are chosen per axis, and a peak of the surface's curvature has no per-axis
meaning that the critical points and sections do not already carry.

## 13. Functions defined by conditional rules (v0.7655)

`g[x_ /; x < 370] := 1; g[x_] := 2` hid its jump: with a symbolic `x` no
condition decides, so `g[x]` evaluated to the unconditional rule's `2`, a
constant, and the estimator fell back to `{-10, 10}`. The same function spelled
with `Piecewise` got `{330, 410}`.

- **Held body.** `pr_eval_body` keeps the body unevaluated when it calls a user
  definition with a condition in any rule (a `Condition` or `PatternTest` in the
  pattern, or a right side `r /; c`). The samples evaluate it at numbers, where
  the conditions decide; derivatives and `Solve` of the held call collapse to
  the constant and are dropped as free of `x`. Sections (`pr_section`) and
  differences of curves (`pr_difference`, used by `Intersections` and the
  several-curve window) substitute or subtract under `Hold` for the same reason:
  `g[x] - x` would otherwise become `2 - x` and report a false intersection at 2.
- **Rule reader.** `pr_collect_boundaries` meets the unevaluated call and reads
  the head's DownValues (`pr_collect_rule_conditions`, up to 16 rules, nesting
  depth 3): each argument pattern is bound to the call's actual argument, and
  every condition -- on an argument (`x_ /; c`, including chains `10 < x < 20`),
  on the whole left side (`g[x_] /; c := r`), on the right side
  (`g[x_] := r /; c`), or a sign test (`x_?Positive`, `Negative`, `NonNegative`,
  `NonPositive`) -- has the bindings substituted and contributes its switching
  points under the `PR_SRC_STEP` tag, exactly like a `Piecewise` condition, so
  `Jumps` and the window treat both spellings alike. `g[x - 100]` gives 470. The
  right side of an *unconditional* rule is walked too (its radicands and
  logarithms); a conditional rule's right side is not, since it holds only on
  its region (`Log[x + 1]` for `x_?Positive` has no boundary at -1).
- Sequence patterns, `Optional`, `Alternatives` and `Repeated` arguments make
  the positions not line up and the rule is skipped. Other `PatternTest` tests
  (`IntegerQ`, a pure function) carry no switching point.

## 14. The curve plots: ContourPlot, RegionPlot, ParametricPlot, PolarPlot (v0.7657–v0.7661)

Four more estimators, built on the two above, and the iterator-less forms of
their plots. Code: `src/graphics/plotrange_curves.c`; the shared internals
(window selection, safeguards, pools, `pr_solve_2d`, the 40-digit probes) are
reached through `plotrange_internal.h`. Reference:
`docs/spec/builtins/graphics.md`.

| Call | Result |
|---|---|
| `ContourPlot`EstimatePlotRange[f \| lhs == rhs \| {...}, x, y]` / `[f]` | `{{xmin, xmax}, {ymin, ymax}}` |
| `RegionPlot`EstimatePlotRange[ineq, x, y]` / `[ineq]` | `{{xmin, xmax}, {ymin, ymax}}` |
| `ParametricPlot`EstimatePlotRange[{x, y}, t]` / `[{x, y}]` | `{tmin, tmax}`; `[{x, y}, u, v]` (or two free variables): `{{umin, umax}, {vmin, vmax}}` |
| `PolarPlot`EstimatePlotRange[r, theta]` / `[r]` | `{thetamin, thetamax}` |

### 14.1 The rewrite

`plot_auto_range_rewrite_kind(res, kind, head)` replaces the Plot/Plot3D-only
rewrite (kept as a wrapper, so `Plot` and `Plot3D` call the same code with the
same arguments as before). A kind fixes the estimator and the number of
iterators: 1 for Plot and PolarPlot, 2 for Plot3D, ContourPlot and RegionPlot;
ParametricPlot takes 1 or 2 -- explicitly (`[{x, y}, t]` / `[{x, y}, u, v]`) or by
the number of free variables of the body (one: a curve; two: a region).
`plot_auto_range_form` tells a builtin whether its call has the iterator-less
shape (no further argument, an option, or bare symbols for the variables);
`builtin_contourplot`, `builtin_regionplot`, `builtin_parametricplot` and
`builtin_polarplot` then plot the rewritten call, as `builtin_plot` does.
`ContourPlot[f, {x, y} ∈ reg]` and every explicit-iterator form are untouched.
The arity table's minimum for ParametricPlot, PolarPlot and RegionPlot is 1.

**Golden table.** The 205 Plot/Plot3D windows of §12 were recorded before the
rewrite changed and diffed after each step: byte-identical every time
(2.4–3.7 s over the table, within the machine's noise).

### 14.2 ContourPlot of a function

The level sets of a surface are seen in the surface's window:
`plot_estimate_range_2d` outright (`Sin[x] Sin[y]` -> two periods each way).

### 14.3 Implicit curves (ContourPlot equations, RegionPlot boundaries)

For each curve `h == 0` (`h = lhs - rhs`, held like the Plot bodies when it
calls a conditional definition), `pc_curve_open` collects tagged points:

| Tag | Source |
|---|---|
| `XEXT` / `YEXT` | `Solve` (NSolve on the box when it declines) of `{h, h_y}` / `{h, h_x}`: the extremes of `x` / `y` on the curve; skipped when the partial vanishes identically (`x^2 == 1`: NSolve would invent a `y`) |
| `SING` | among those, the points where the gradient is negligible beside its size `1e-3` away: crossings, cusps, isolated points |
| `NEAR` | `{h, x h_y - y h_x}`: the points nearest the origin (the vertices of `x y == 1`); skipped when that is identically 0 (a circle about the origin) |
| `AXIS` | the zeros of the sections `h(x, 0)`, `h(0, y)` (`pr_solve_1d`) |
| `GRID` | on grids `[-S, S]^2`, `S = 1, 10, 100` (61 x 61), every sign change along a grid line bisected -- and dropped when `|h|` grows under bisection (a pole); the finest grid whose crossings stay clear of its edge holds the whole curve, and its four extreme crossings are features. Along a periodic axis the grid spans two periods and its edges do not count (`y == Sin[x]` is held in `y` by the strip) |
| `INTER` | `Solve` of `{h_i, h_j}` for every pair of curves |

A curve with crossings at the edge of the widest grid is **unbounded**. Its
**asymptotes** (`pc_asymptotes`): the crossings with the boundaries of the
squares of half-width `10^2 .. 10^8` -- squares, not circles: each edge is
bisected in its own coordinate, so `x y == 1` meeting the edge `x = 10^8` at
`y = 10^-8` is exact, where no double resolves the angle near `Pi/2`; an exact
zero at a sample (the corner of `x^2 - y^2 - 1`, which rounds to 0) counts. Each
branch is followed outward by direction; the chord between consecutive
crossings is a line whose direction and offset `ux y - uy x` settle (angle
under `1e-4`, offset within `1e-3`) when the branch has an asymptote, and keep
turning or drifting for a parabola, `Log` or `y^2 == x^3 - x`. These scans read
the numerator of `Together[h]`: `y == (2 x^2 + 1)/(x - 1)` hugs its pole line
`x = 1`, so an edge sample interval straddles both the pole and the crossing and
`h` shows no sign change; a crossing of the numerator is kept only where `h` is
small beside `h` a step `rho/100` along the edge (`x y - Sin[x]`, the numerator
of `y - Sin[x]/x`, vanishes along `x = 0`, which is not on the curve).

**Window** (`pc_window`). Per axis, the points' coordinates go through
`pr_select` (far outliers dropped as in Plot); the hull gets a margin of 10% when
every curve is bounded (`x^2 + y^2 == 1` -> `{-1.2, 1.2}^2`, the lemniscate
`{{-1.8, 1.8}, {-0.6, 0.6}}`, axes independent: the ellipse `x^2/9 + y^2 == 1`
-> `{{-4, 4}, {-1.2, 1.2}}`), else 25%. A lone point takes eight radii of
curvature (`y == x^2`: radius 1/2 at the vertex, half-width 4), or 2 at a
singular point (`y^2 == x^3`); an axis without features takes the other's
width; a periodic axis two periods. An unbounded picture is made square (each
axis keeps its centre), then every branch with an asymptote is followed inward
from radius 100 and the window grows to the innermost point from which the
branch stays within 5% of the window's width of its line (`x y == 1`:
`(3.7, 0.27)`, window `{-4, 4}^2`); squared again. A single curve then goes
through `pr_finalize_2d` (domain trim: `Sqrt[x] + Sqrt[y] == 1` -> `{0, 1.1}^2`);
several are rounded to a nice step. Ends rounded by `floor/ceil x step` are
replaced by the short decimal they stand for (`pc_tidy`: `1.2`, not
`1.2000000000000002`; an exact multiple of `Pi` has none and is kept). No real
point: `{-10, 10}^2`.

**RegionPlot.** Every comparison in the predicate (through `And`, `Or`, `Not`,
`Xor`, chains, `Inequality`, lists) gives a boundary curve; their features are
kept only where they lie on the region's boundary (inside and outside points
within a small ring), plus their intersections and the region's extent on the
grids (the bounding box of the inside nodes of the finest grid that holds the
region, each extreme bisected to the boundary). **Bounded**: no point of the
region on rings of radius `10^4, 10^5, 10^6` (3600 points each). A bounded
region gets a 10% margin and nothing else (its boundary curves' asymptotes and
the square are irrelevant: `y > x^2 && y < 5` -> `{{-2.8, 2.8}, {-0.6, 5.6}}`);
outside a bounded boundary 50% (`x^2 + y^2 > 1` -> `{-2, 2}^2`); an unbounded
boundary as for curves (`x y > 1` -> `{-4, 4}^2`).

### 14.4 ParametricPlot curves

- **Closing period** (`pp_closing_period`): Plot's structural period read over
  the List of components (the LCM of every occurrence's period), then the
  smallest of its divisors `P/k`, `k <= 24`, after which every component repeats
  at nine scattered `t`. A closed curve is drawn **once**: `{0, T}`
  (`{Cos[3 t], Sin[2 t]}` -> `{0, 2 Pi}`, `{Cos[2 t], Sin[2 t]}` -> `{0, Pi}`).
  Incommensurate components (`{Cos[t], Sin[Sqrt[2] t]}`): two periods of the
  slowest, `{0, 4 Pi}`.
- Otherwise the **features**: each component's 1-D pool read through the sources
  that are features of the curve -- zeros (axis crossings), extrema (vertical and
  horizontal tangents), poles, holes, jumps, domain ends, kinks; not a
  component's inflections -- and the extrema of `x^2 + y^2` (the vertices: `t = +-1`
  of `{1/t, t}`). `pr_select` as in Plot; a bounded hull is widened by
  `pr_widen_1d` applied to the distance from the origin; infinitely many features
  (the cycloid: `{-10, 10}`, three arches) get Plot's `[-S, S]`, each side then
  extended toward a finite limit of the distance (`{Cos[t], Sin[t]} Exp[-t/10]`
  -> `{-8, 40}`: the spiral followed inward). The distance is guarded by the
  components' realness (`If[Im[x] == 0 && Im[y] == 0, Sqrt[x^2 + y^2]]`, held):
  `Sqrt[t]^2` evaluates to `t`, real where `Sqrt[t]` is not, and `{Sqrt[t], t}`
  must start at its domain end 0.
- A **lone feature** (or none) has no scale of its own; Plot's `c +- 10` would
  shrink `{t^2, t^3}`'s cusp to a needle (ParametricPlot draws at aspect 1). The
  curve's own scale: the half-width at which the curve has moved, on each defined
  side, by four radii of curvature at the feature (`{Sinh[t], Cosh[t]}`: radius 1,
  `{-2, 2}`), or by 2 at a cusp or on a line (`{t^2, t^3}` -> `{-1.3, 1.3}`).
- **Regions** `[{x, y}, u, v]`: the Plot3D window of each component, unioned per
  axis (`{r Cos[t], r Sin[t]}` -> `{{-10, 10}, {-2 Pi, 2 Pi}}`). A list of curves:
  the hull.

### 14.5 PolarPlot

- **Closing angle** (`pq_closing_angle`): among the half-multiples `j P/2` of the
  radius's period, the least `T` with `r(theta + T) == r(theta)` and `T` a multiple
  of `2 Pi`, or `r(theta + T) == -r(theta)` and `T` an odd multiple of `Pi` (the
  point `(-r, theta + Pi)` is `(r, theta)`). `1 + Cos[theta]`, `Cos[2 theta]`,
  `Sqrt[Cos[2 theta]]` -> `2 Pi`; `Cos[3 theta]`, `Sin[theta]`, `1/Cos[theta]` ->
  `Pi`; the rose `Cos[5 theta/3]` -> `3 Pi`. (The plan said `6 Pi`; at `3 Pi`,
  `r = cos(5 theta/3 + 5 Pi) = -r` and the angle is `Pi` past mod `2 Pi`, so the
  curve has closed -- the rose `cos(p/q theta)` closes at `q Pi` when `p q` is odd.)
  A periodic radius whose period has no such multiple (`Cos[Sqrt[2] theta]`) never
  closes: quasi-periodic, two turns of the slower of its period and `2 Pi`
  (`{0, 4 Pi}`). A radius free of `theta`: `2 Pi`.
- **One asymptotic direction** per closing angle (`1/Cos[theta]`, the line
  `x == 1`; `2/(1 - Cos[theta])`, a parabola): the window is moved so that the
  pole falls at its ends and each end is cut where `|r|` passes five times its
  median, so the plotter is not handed the infinite stretch:
  `{-1.43, 1.43}`, `{0.65, 5.64}`. With more than one per closing angle (`Tan`,
  the hyperbola `1/(1 + 2 Cos[theta])`) they cannot all be at the ends and the
  window stays `{0, T}`.
- Not periodic: the features of `r` (zeros: passages through the origin; poles:
  asymptotic directions; domain ends), widened by `|r|`; a lone feature or none
  gives **three turns** from it (the spiral `theta` -> `{0, 6 Pi}`, `Exp[theta/10]`,
  `1/theta` likewise).

### 14.6 Routines

| Routine | Built on |
|---|---|
| `ContourPlot`EstimatePlotRange`SingularPoints` | the `SING` points and `Solve[{h, h_x, h_y}]`, both checked by the gradient test |
| `ContourPlot`EstimatePlotRange`CurveExtremes` | `XEXT`/`YEXT` points (singular ones excluded), each classified by following the curve a step `1e-4` to both sides (Newton in the extreme's coordinate): both sides beyond it -> min, both before -> max, else neither |
| `ContourPlot`EstimatePlotRange`Asymptotes` | `pc_asymptotes`, lines deduplicated, `y == m x + c` / `x == c`, coefficients snapped to `1e-6` |
| `ContourPlot`EstimatePlotRange`Intersections` | `Solve`/`NSolve` of every pair |
| `RegionPlot`EstimatePlotRange`Bounded` | the ring test |
| `ParametricPlot`EstimatePlotRange`ClosingPeriod` | `pp_closing_period` |
| `ParametricPlot`EstimatePlotRange`Cusps` | the zeros of each component's derivative (its pool's `F1` source and `f'`), kept where every derivative is negligible beside its size `1e-3` away; a stationary family (the cycloid's `2 Pi C[1]`) makes the set infinite |
| `ParametricPlot`EstimatePlotRange`SelfIntersections` | crossings of 2000 sampled segments (bounding boxes first), refined by Newton's method on `p(t1) == p(t2)` |
| `PolarPlot`EstimatePlotRange`ClosingAngle` | `pq_closing_angle` |
| `PolarPlot`EstimatePlotRange`OriginPassages` | `Plot`EstimatePlotRange`Zeros` of `r` (`pr_zeros_set`) |

A closed curve answers within one period `[0, T)`: the points already there
first, as found, then the reductions of the others that fill a gap (a zero
bisected near 100 keeps an absolute error of `1e-7` that the reduction keeps).

### 14.7 Reference cases (rendered and judged by eye)

| Case | Window | ms | Verdict |
|---|---|---|---|
| `ContourPlot[x^2 + y^2 == 1]` | `{-1.2, 1.2}^2` | 3 | whole circle, small margin |
| `ContourPlot[x y == 1]` | `{-4, 4}^2` | 3 | both branches, approach to both axes visible |
| `ContourPlot[y^2 == x^3 - x]` | `{-1.5, 1.5}^2` | 5 | oval and the start of the branch |
| `ContourPlot[(x^2 + y^2)^2 == 2 (x^2 - y^2)]` | `{{-1.8, 1.8}, {-0.6, 0.6}}` | 5 | lemniscate whole, tight |
| `ContourPlot[Sin[x] Sin[y]]` | `{-2 Pi, 2 Pi}^2` | 0 | two periods each way |
| `ContourPlot[{x^2 + y^2 == 4, y == x^2}]` | `{-3, 3}^2` | 5 | circle, parabola, both intersections inside |
| `ContourPlot[x^3 + y^3 == 3 x y]` | `{{-1.8, 2}, {-1.8, 2}}` | 25 | loop and both branches toward `x + y + 1 == 0` |
| `ContourPlot[y == Sin[x]]` | `{{-2 Pi, 2 Pi}, {-1.5, 1.5}}` | 16 | two periods, no wasted height |
| `RegionPlot[x^2 + y^2 < 4]` | `{-2.4, 2.4}^2` | 3 | disk, small margin |
| `RegionPlot[y > x^2 && y < 5]` | `{{-2.8, 2.8}, {-0.6, 5.6}}` | 6 | whole region |
| `RegionPlot[x y > 1]` | `{-4, 4}^2` | 5 | finite, both parts |
| `ParametricPlot[{Cos[t], Sin[t]}]` | `{0, 2 Pi}` | 2 | drawn once |
| `ParametricPlot[{Cos[3 t], Sin[2 t]}]` | `{0, 2 Pi}` | 2 | the Lissajous closes |
| `ParametricPlot[{Cos[t], Sin[Sqrt[2] t]}]` | `{0, 4 Pi}` | 3 | two loops of a curve that never closes |
| `ParametricPlot[{t^2, t^3}]` | `{-1.3, 1.3}` | 4 | cusp at the centre, readable |
| `ParametricPlot[{t - Sin[t], 1 - Cos[t]}]` | `{-10, 10}` | 18 | three arches, cusps at `2 Pi k` |
| `ParametricPlot[{Sinh[t], Cosh[t]}]` | `{-2, 2}` | 9 | vertex and both arms |
| `ParametricPlot[{1/t, t}]` | `{-2, 2}` | 4 | window right (vertices at `+-1`); the plotter's own range shows the pole's spike (open issue) |
| `ParametricPlot[{Cos[t], Sin[t]} Exp[-t/10]]` | `{-8, 40}` | 36 | six turns inward |
| `PolarPlot[1 + Cos[theta]]` | `{0, 2 Pi}` | 3 | cardioid once |
| `PolarPlot[Cos[3 theta]]` | `{0, Pi}` | 6 | three petals once |
| `PolarPlot[Cos[5 theta/3]]` | `{0, 3 Pi}` | 6 | five petals, closed |
| `PolarPlot[theta]` | `{0, 6 Pi}` | 0 | three turns |
| `PolarPlot[1/Cos[theta]]` | `{-1.43, 1.43}` | 7 | the line `x == 1`, `y` within `+-7` |
| `PolarPlot[Sqrt[Cos[2 theta]]]` | `{0, 2 Pi}` | 14 | both lobes |

Each estimate takes a few milliseconds (the slowest above 36 ms); the routines
5–30 ms. `leaks --atExit` over the reference scripts: 0 leaks.

### 14.8 Open issues

- (Fixed in v0.7664, §15.4.) ParametricPlot's automatic `PlotRange` did not clip a
  pole the way Plot's y-band does: `ParametricPlot[{1/t, t}]` drew over a correct
  window but its x-range was set by the samples next to `t = 0`. (Several polar
  asymptotic directions per closing angle: fixed in v0.7665, §15.5.)
- (Fixed in v0.7666, §15.6.) A disk parametrised as `{r Cos[t], r Sin[t]}` got `r`
  in `{-10, 10}` and two periods of `t`: the disk was right, but covered four times.
- (Fixed in v0.7667, §15.7.) `ContourPlot` drew a pole's sign change as a curve
  (`y == x + 1/x` showed the line `x == 0`).

## 15. Asymptotic behaviour as a feature (v0.7663)

`Plot`EstimatePlotRange`AsymptoticBehavior[f, x]` describes each end:
`<|"-Infinity" -> desc, "Infinity" -> desc|>`, desc =
`<|"Kind" -> k, "Leading" -> term, "Asymptote" -> line, "Oscillates" -> b|>`.
Code: `src/graphics/plotrange_asymptotic.c` (`pr_asymptotic`, one side at a time,
declared in `plotrange_internal.h` with the `PrAsym` record).

### 15.1 One side

1. **The ladder.** `f` at `side (1.0731 10^k + 0.37)`, `k = 4 .. 12`: in machine
   arithmetic, else with 40-digit arguments, keeping `log10 |f|` (MPFR keeps its
   exponent: `E^x` at `10^12` is a magnitude, not a hole). The rungs are off the
   integers because `Zeta` vanishes at every negative even integer (at
   `-10^k` it read as the constant 0). A side where fewer than five rungs are
   real and some are complex at 40 digits is `"Undefined"` (`Log[x]` at
   `-Infinity`, `Sqrt[1 - x^2]`); this is decided before `Limit` is asked,
   which answers `Infinity` for `Log[x]` at `-Infinity`.
2. **Oscillation.** A `Sin`/`Cos`/`Tan`/`Cot`/`Sec`/`Csc` or a wave whose argument
   `u` grows without bound out there (`|u|` increasing over `10^4, 10^8, 10^12` and
   at least one more turn), confirmed by `f` less its chord turning at least twice
   over four local periods `2 Pi/|u'|` near `10^3` (else near `10^6`). Less the
   chord: `x + Sin[x]` never decreases, but it oscillates about its trend. A band
   that underflows to 0 (`E^-x Sin[x]` at `10^3`) says nothing.
3. **The symbolic route** (Mathilda's `Limit`, each call under
   `TimeConstrained[_, 0.15 s]` within the estimator's budget, quiet; skipped for
   a body held because it calls a conditional definition (§13), or one `Solve`
   must not see): `L = lim f` finite is `"Constant"` (leading term `L`, exact).
   Infinite: `a = lim f/x` finite and non-zero is `"Linear"` (leading `a x`; the
   asymptote `a x + b` when `b = lim f - a x` is finite); `a = 0`:
   `q = lim f/Log|x|` finite is `"Logarithmic"` (leading `q Log|x|`; `q = 0`,
   slower than a logarithm, has no leading term); otherwise the order
   `p = lim Log|f|/Log|x|`: finite is `"Polynomial"` with leading `c x^p`
   (`c = lim f/x^p`; `|x|^p` toward `-Infinity` for a non-integer `p`), infinite
   `"Exponential"` with leading term the summand `t` of `f` with `lim t/f == 1`
   (`E^x + x`: `E^x`), or `f` itself when it is not a sum. An unbounded side that
   oscillates and fits none of these (`Limit` answers `Indeterminate` for
   `x Sin[x]`) is `"OscillatoryUnbounded"`; `x + Sin[x]` is `"Linear"` with no
   asymptote and `"Oscillates" -> True`.
4. **The numeric route**, when the symbolic one declines. Oscillating: the range
   and largest `|f|` over the two bands (decaying to under a tenth: `"Constant"`;
   growing by 2: `"OscillatoryUnbounded"`; else `"Oscillatory"`), or the ladder's
   largest `|f|` near and far. Otherwise over the real prefix of the ladder (past
   it even 40 digits overflow: `Gamma` at `10^8`): settled (the estimator's
   limit test) is `"Constant"`; the growth per decade `p_k` rising past 3 by half
   is `"Exponential"`; settling to `0` with equal steps of `f` `"Logarithmic"`;
   to `1` `"Linear"`, with the asymptote when the offset `f - a x` settles; to
   another `p` `"Polynomial"`. The numeric route gives no leading term.

| `f` | `-Infinity` | `Infinity` |
|---|---|---|
| `x + 1/x` | Linear, `x`, `x` | Linear, `x`, `x` |
| `(2 x^2 + 1)/x^2` | Constant, `2`, `2.` | Constant, `2`, `2.` |
| `x^3 - x` | Polynomial, `x^3` | Polynomial, `x^3` |
| `E^x` | Constant, `0`, `0.` | Exponential, `E^x` |
| `E^x + x` | Linear, `x`, `x` | Exponential, `E^x` |
| `Log[x]` | Undefined | Logarithmic, `Log[x]` |
| `Sqrt[1 - x^2]` | Undefined | Undefined |
| `Sin[x]` | Oscillatory | Oscillatory |
| `Sin[x]/x` | Constant, `0`, `0.`, oscillates | Constant, `0`, `0.`, oscillates |
| `x Sin[x]` | OscillatoryUnbounded | OscillatoryUnbounded |
| `ArcTan[x]` | Constant, `-Pi/2`, `-1.5708` | Constant, `Pi/2`, `1.5708` |
| `(x^2 + 1)/(x - 1)` | Linear, `x`, `1. + x` | Linear, `x`, `1. + x` |
| `x + Sin[x]` | Linear, `x`, none, oscillates | Linear, `x`, none, oscillates |
| `Sqrt[x]` | Undefined | Polynomial, `Sqrt[x]` |
| `Log[1 + E^(2 x)]` | Constant, `0` | Linear, `2 x`, `2. x` |

Each answer takes 0–11 ms (`E^x + x`: 10 ms, the summand limits).

The leak test of `E^x + x` found a lower-layer leak: the Gruntz engine behind
`Limit` interned a fresh dummy symbol (`$gzN$`, `N` ever increasing) for every
rewrite, nine per `Limit[E^x + x, x -> Infinity]` and hundreds for
`Limit[x/(E^x + x), x -> Infinity]`, and the symbol table kept them all. The
counter now restarts at each outermost `gruntz_limit` call (the memo tables are
cleared there too, and the dummies carry no definitions), so repeated limits
reuse the same names.

**HorizontalAsymptotes** now reads the same answer (`pr_asym_horizontal`): a
`"Constant"` side's limit, `Missing["Undefined"]`, `Missing["Unbounded"]` for
the growing kinds, `Missing["Oscillating"]` for the two oscillating ones,
`Missing["Unknown"]`. Its previous numeric reading at `10^6 .. 10^12` is gone;
the five answers its tests pin are unchanged.

### 15.2 The Plot window: oblique asymptotes

After the scale widening (§10.2) of a window chosen from a hull or from no
features, each side whose curve grows linearly (a cheap gate first: `f/x` at
`10^6` and `10^8` agree on a non-zero slope) asks for its asymptotic behaviour,
and a `"Linear"` side with a line `a x + b`, `a != 0`, widens until the curve is
within 5% of the window's vertical extent of the line, at the end and at 1.25,
1.6 and 2 times it -- the rule ContourPlot applies to the branches of `x y == 1`
(§14.3). The vertical extent is the robust range of 201 samples
(`plot_robust_yrange`, the plotter's own pole clipping) joined with the line's
value at the end being widened. The end grows by 15% of the window until close,
then is bisected (the extent is re-measured at every step); at most four window
widths, unchanged when not reached.

Golden table (205 Plot/Plot3D windows, regenerated from the v0.7662 binary
before the change): one window changed.

| `f` | before | after | why |
|---|---|---|---|
| `Sqrt[x^2 - 4]` | `{-4, 4}` | `{-6.5, 6.5}` | the window from the domain ends `+-2` stopped where the branches still bend; now they are seen straightening along `y = +-x` (rendered: an improvement) |

Every rational function of the table with an oblique asymptote --
`(x^2 + 1)/(x - 1)`, `(x^3 + 1)/(x^2 + 1)`, `(x^4 + 1)/(x^3 + 2)`,
`(x - 2)^2/(x + 1)`, `x^3/(x^2 - 1)` -- is unchanged: the pole's clipped spike
makes the picture tall enough that the curve is already within 5% of its line at
the window's ends. Outside the table: `x E^(1/x)` `{-0.5, 1.5}` ->
`{-0.6, 2.8}`, `Sqrt[x^2 + 4 x]` `{-6, 2}` -> `{-8.5, 4.5}`, `x^2/Sqrt[x^2 + 1]`
`{-3, 3}` -> `{-3.5, 3.5}`. Time over the table: 2.4 s, unchanged.

### 15.3 The curve plots

- **ContourPlot asymptotes** (`pc_explicit_asymptotes`). A curve that is the
  graph of a function -- `h` linear in `y` with a coefficient free of `y`
  (`y == f(x)`, `x y == 1`), or likewise in `x` -- has its horizontal and
  oblique asymptotes from the asymptotic behaviour of
  `Together[y - h/h_y]` (in a nested one-variable scope). Each line the scan of
  §14.3 found is replaced by the exact one (the scan's branch angle kept); one it
  missed is added: `y == x + 1/Log[x^2 + 2]` approaches `y == x` too slowly for
  the chords to settle by `10^8`, and had none. The reference windows of §14.7
  are unchanged.
- **ParametricPlot as `t -> +-Infinity`** (`pr_curve_asymptote`,
  `pp_asym_widen`). Each component's behaviour gives the curve's asymptote: `x`
  tends to a constant while `y` grows -- the line `x == c` -- or the reverse; both
  growing, `y == m x + c` from `m = lim y/x` and `c = lim y - m x`. The t-window
  (from a hull or a lone feature) widens until the curve is within 5% of its
  extent along the line (robust, so a pole's spike does not count) of it: the
  branch runs along the line, and for `x y == 1` in its square window the two
  measures agree. `{1/t, t}` (the curve `x y == 1`) `{-2, 2}` -> `{-4, 4}`, the
  reach ContourPlot gives it; `{t, 1/t}` and the hyperbola
  `{t + 1/t, t - 1/t}` likewise; `{t^2, 1/t}` `{-1.8, 1.8}` -> `{-2.8, 2.8}`.
  `{Sinh[t], Cosh[t]}` (asymptote `y == x`) and the other references are
  unchanged.
- **PolarPlot**'s asymptotic directions are finite angles, where a behaviour at
  infinity does not apply; the parametric reading of `{r Cos[theta], r Sin[theta]}`
  does apply to a non-periodic radius as `theta -> +-Infinity` (`r -> 0` is a
  spiral into the origin, no line), so the polar window is unchanged here.

### 15.4 ParametricPlot clips its poles (v0.7664; open issue 1 of §14.8)

The estimate of `{1/t, t}` was right, but the plotter set the drawn x-range from
the samples next to `t = 0` and drew the pole as one stroke across the picture.
Now the plotter does what Plot does with a pole (`src/graphics/parametricplot.c`,
sharing `src/graphics/plot.c`):

- **Breaks.** `plot_pole_exclusions` -- Plot's `Exclusions -> Automatic` collector
  restricted to the pole kinds (`Tan`/`Sec`/`Cot`/`Csc` arguments, negative integer
  powers), each located by bisection on a 400-point grid -- runs over both
  components; the curve is sampled piece by piece between the poles inside the
  range (an epsilon gap at each, many pieces sharing four grids' worth of
  `PlotPoints`). A pole at an end of the range is left to the sampler, which already
  makes it a gap: the audit pins `PolarPlot[1/t, {t, 0, 2 Pi}]`'s 159 samples, and
  cutting it there started the curve at `r = 1.6 10^5`.
- **Scale.** A piece's flatness test is read against the robust diagonal of the whole
  curve (robust ranges of `x` and `y` over 401 uniform samples), not the piece's own
  extent, which the pole's values make huge.
- **Band.** Plot's band (now `plot_band_trim`, shared) is read per coordinate against
  `t`: at a break where both neighbours run away beyond the robust range, the tail
  is trimmed to it, the outer endpoints and the interior turning points kept. When
  any coordinate was trimmed, the Graphics carries `PlotRange -> {{x0, x1}, {y0,
  y1}}` (only for an automatic range and no `RegionFunction`).

| Plot | drawn range before | after |
|---|---|---|
| `ParametricPlot[{1/t, t}]` (t in `{-4, 4}`) | `x` to `+-10^5`, one stroke through the pole | `{{-2.97, 2.97}, {-4, 4}}`, two branches (the picture of `ContourPlot[x y == 1]`) |
| `ParametricPlot[{t, Tan[t]}, {t, -3, 3}]` | `y` to `+-10^5` | `y` in `+-6.4`, three branches |
| `PolarPlot[Tan[t], {t, 0, 2 Pi}]` | `y` to `+-10^5` | `{{-1, 1}, {-4.3, 4.3}}` |

A curve without poles (`{Cos[t], Sin[t]}`, the cycloid) carries no `PlotRange` and
samples exactly as before; `PlotRange -> All` keeps everything.

### 15.5 PolarPlot with several asymptotic directions (v0.7665)

`pq_pole_window` required exactly one pole of `r` per closing angle; with more
(`Tan[theta]`: `Pi/2` and `3 Pi/2` in `{0, 2 Pi}`; the hyperbola
`1/(1 + 2 Cos[theta])`) the window stayed `{0, T}` and the plotter drew every
asymptotic direction to `10^5`. Now any number of poles is accepted: the window is
`{p0, p0 + T}` for the first pole `p0`, each end cut where `|r|` passes five times
its median, the cut started midway to the nearest other pole (half the closing
angle when there is one, as before -- the old start `a + T/2` lands on a pole of
`Tan`). The poles inside the window are cut by the plotter (§15.4): ParametricPlot,
to which PolarPlot delegates, breaks the curve there and trims the tails from the
drawn range. One direction (`1/Cos[theta]` `{-1.43, 1.43}`, `2/(1 - Cos[theta])`)
is unchanged.

| `r` | window | drawn range |
|---|---|---|
| `Tan[theta]` | `{0, 2 Pi}` -> `{-4.51, 1.37}` | `{{-1, 0.98}, {-4.9, 4.9}}`: both branches along `x == +-1` |
| `1/(1 + 2 Cos[theta])` | `{0, 2 Pi}` -> `{-4.07, 1.98}` | `{{-2, 3}, {-4, 4.6}}`: both branches of the hyperbola |
| `1/Sin[2 theta]` | `{0, 2 Pi}` -> `{0.07, 6.21}` | `{{-7.1, 7.1}, {-6.7, 5.7}}`: four arms along the axes' parallels |
| `Cot[theta]` | `{0, 2 Pi}` -> `{0.20, 6.09}` | `{{-4.9, 4.9}, {-1, 0.98}}` |
| `1 + Sec[theta]` | `{0, 2 Pi}` -> `{-4.62, 1.46}` | `{{0, 2}, {-10.2, 10.2}}`: the conchoid |

Rendered and judged by eye: each shows every branch, none a spike.

### 15.6 A region parametrisation covers each point once (v0.7666)

`ParametricPlot`EstimatePlotRange[{x, y}, u, v]` unioned the Plot3D windows of the
components, which give a periodic direction two periods and a sign-free radius
`{-10, 10}`: `{r Cos[t], r Sin[t]}` drew the disk four times. `pp_region_once`
(`plotrange_curves.c`) now follows the 2-D estimate:

1. **Closing period per parameter.** Plot's structural period of the List of
   components in `u` (the other parameter a constant, as in §7), checked at nine
   scattered `(u, v)` -- every component repeats after `P` -- then the least divisor
   `P/k`, `k <= 24`, that still repeats. Such a parameter gets `{0, T}`.
2. **Radial partner.** When the other parameter `v` has no period, its window
   straddles 0, and the point at `(u + T/2, -v)` is the point at `(u, v)` (nine
   scattered points), `v` and `-v` trace the region twice; `v` is restricted to
   `{0, max(|vmin|, vmax)}`. (Halving the period instead would keep a sign-free
   radius; `r >= 0` is the familiar polar picture.)

| region | before | after |
|---|---|---|
| `{r Cos[t], r Sin[t]}, r, t` | `{{-10, 10}, {-2 Pi, 2 Pi}}` | `{{0, 10}, {0, 2 Pi}}` |
| `{r Cos[2 t], r Sin[2 t]}, r, t` | `{{-10, 10}, {-Pi, Pi}}` | `{{0, 10}, {0, Pi}}` |
| `{r Cos[t], 2 r Sin[t]}, r, t` (ellipse) | `{{-10, 10}, {-2 Pi, 2 Pi}}` | `{{0, 10}, {0, 2 Pi}}` |
| `{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u]}, u, v` | `{-2 Pi, 2 Pi}` both | `{0, 2 Pi}` both |
| `{(1 + r) Cos[t], (1 + r) Sin[t]}, r, t` | `{{-11, 9}, {-2 Pi, 2 Pi}}` | `{{-11, 9}, {0, 2 Pi}}` (the half-turn is `r -> -2 - r`, not `-r`: kept) |
| `{u, v}, u, v` | `{-10, 10}^2` | unchanged |

Rendered with `Mesh -> 6`: one set of rings and spokes, no doubled lines.

### 15.7 ContourPlot does not draw a pole as a curve (v0.7667)

Marching squares connects every edge whose values change sign; across a pole the
sign changes without a zero, so `ContourPlot[y == x + 1/x]` drew the line `x == 0`
(75 of its 213 segments) and `y == Tan[x]` the lines `x == +-Pi/2`. The fix is in
the plotter (`src/graphics/contourplot.c`, `contour_pole_edges`), not the estimator,
and uses a magnitude test rather than `Plot3D`EstimatePlotRange`SingularCurves`:
the singular-curve routine gives bounding points of the curves, not the grid edges
they cross, and runs the whole 2-D pool.

- Every grid edge whose two values straddle a level (the level nearest the edge's
  midpoint) is bisected 12 times toward the sign change, in world coordinates. At a
  zero, `|f - level|` at the bracket ends shrinks; across a pole it grows past both
  original end values (or `f` is not real at a midpoint). One byte per edge.
- A segment of a cell with an end on such an edge is not drawn. The other segments
  keep their linear interpolation, so a curve without poles is byte-identical (the
  circle keeps its 152 segments).
- Equations (the single level 0, and each equation of a list) are always scanned;
  the levels of a function only when it compiled -- an interpreted body would pay a
  bisection per crossing edge per level. The compiled body is kept until the
  marching for this.

| Plot | segments before | after |
|---|---|---|
| `ContourPlot[y == x + 1/x, {x, -4, 4}, {y, -4, 4}]` | 213 (75 along `x == 0`) | 138 (none) |
| `ContourPlot[y == Tan[x], {x, -3, 3}, {y, -3, 3}]` | 355 (two vertical lines) | 205 |
| `ContourPlot[1/x + y, {x, -3, 3}, {y, -3, 3}]` | 1353 near `x = 0` | 602 (the genuine level curves crowd the pole) |

Rendered before and after. Left open: in the function case one short stub remains
near `x = 0` where several levels meet within one cell.

## 16. Damped and growing oscillation (v0.7672)

`Plot`EstimatePlotRange`DampedOscillation[f, x]` answers, per end,
`<|"PseudoPeriod" -> T, "Envelope" -> env, "Kind" -> k, "Rate" -> r,
"Direction" -> "Decay" | "Growth"|>` or `None`. Code: `pr_damped` in
`src/graphics/plotrange_asymptotic.c` (the `PrDamped` record in
`plotrange_internal.h`).

### 16.1 Detection

1. **Gate.** No `Sin`/`Cos`/`Tan`/`Cot`/`Sec`/`Csc`/wave with an argument in `x`:
   `None` (`E^(-x)`), at no cost to the estimator.
2. **Symbolic.** `f` less its additive constants (`E^(-x/3) Cos[2 x] + 1`
   oscillates about 1) must be one product. Each factor in `x` is periodic
   (`pr_period_q`, not quasi-periodic) or an envelope factor (holding no wave);
   a wave that is not periodic (`Sin[x^2]`) sends `f` to the numeric route. With
   at least one of each, the pseudo-period is the period of the periodic part
   (`Sin[x] + Sin[2 x]` counts, `2 Pi`), the envelope the product of the rest,
   exact. It is read at `side (1.0731 10^k + 0.37)`, `k = 1 .. 4`, as
   `ln |env|` (machine, else a 40-digit probe; `10^5` is left out because
   `E^(-x^2)` there is past even MPFR's exponent range). Not monotone, or not
   moving: no damping (a constant envelope is a plain oscillation). The kind is
   the model whose rate over consecutive rungs -- `d ln env/dx`,
   `d ln env/d(x^2)`, `d ln env/d ln|x|` -- agrees over the last two pairs within
   1% (`E^(-x) (1 + x)`: `-0.9974`, `-0.9997`, exponential); none: `"Other"`.
   A Gaussian's centre is `b/(2c)` from `ln env` at `-1, 0, 1`.
3. **Numeric.** The fastest wave's local period at `10^2` and `10^3` must agree
   (a steady wave). `f` is sampled along the tail from one period out, 24
   samples per period, at most 4000, stopping where the swing stays below
   `1e-250` (underflow) or passes `1e250`. The extrema are refined by a parabola
   and the half-swings `|y_k - y_(k+1)|/2` between successive extrema are the
   envelope -- an offset cancels. Each local period must be within 5% of the mean
   (twice the mean extremum spacing is the pseudo-period), and the log of the
   half-swings must move by more than 1 over the later two thirds; that stretch is
   split in two halves and fitted by least squares against `|t|`, `t^2` and
   `ln|t|`; the model whose two slopes agree within 5% (the closest) is the kind.

| `f` | `-Infinity` | `Infinity` |
|---|---|---|
| `E^(-x/10) Sin[x]` | `2 Pi`, `E^(-x/10)`, Exponential 0.1, Growth | `2 Pi`, `E^(-x/10)`, Exponential 0.1, Decay |
| `E^(-x) Cos[5 x]` | `2 Pi/5`, `E^(-x)`, Exponential 1, Growth | same, Decay |
| `E^(-x^2) Cos[10 x]` | `Pi/5`, `E^(-x^2)`, Gaussian 1, Decay | same |
| `E^(x/5) Sin[3 x]` | `2 Pi/3`, `E^(x/5)`, Exponential 0.2, Decay | same, Growth |
| `Sin[x]/x` | `2 Pi`, `1/x`, Algebraic 1, Decay | same |
| `E^(-Abs[x]) Sin[2 x]` | `Pi`, `E^(-Abs[x])`, Exponential 1, Decay | same |
| `E^(-x) (Sin[x] + Sin[2 x])` | `2 Pi`, `E^(-x)`, Exponential 1, Growth | same, Decay |
| `Exp[-x/10] Sin[x] + 0.1 E^(-x) Cos[x]` (numeric) | `6.2833`, unknown, Exponential 1.0, Growth | `6.2832`, unknown, Exponential 0.100, Decay |
| `x Sin[x]` | `2 Pi`, `x`, Algebraic 1, Growth | same |
| `E^(-x)`, `Sin[x]`, `Sin[x^2]` | `None` | `None` |

### 16.2 Readers

- **AsymptoticBehavior.** A side that oscillates and is `"Constant"` (decaying
  to its limit) or `"OscillatoryUnbounded"` asks `pr_damped`; when the direction
  agrees, the description gains `"Envelope"`, and a growing side with no leading
  term takes the envelope as its `"Leading"` (`E^(-x/10) Sin[x]` at `-Infinity`:
  `E^(-x/10)`; `x Sin[x]`: `x`). Every other answer keeps its four fields.
- **Zeros, Extrema, InflectionPoints.** A finite answer of at least four points
  for a damped oscillation is an infinite set with half the pseudo-period as its
  period: `E^(-x^2) Cos[10 x]`'s extrema (`Tan[10 x] == -x/5`, no `Solve`
  family) were 80 points running out to `x = -26` where the curve underflows;
  now `<|"Points" -> {-0.616, -0.308, 0., 0.308, 0.616}, "Infinite" -> True,
  "Period" -> 0.314|>`.

### 16.3 The window

At the end of the 1-D estimate (`pr_damped_window`), for the sides whose kind is
Exponential or Gaussian (an algebraic envelope, `Sin[x]/x`, keeps its window, which
already shows the decay): the anchor is the origin, joined with the envelope's
peak when it decays on both sides (a Gaussian's centre; the corner of
`E^(-Abs[x])`, found on the window by sampling and a golden-section search). A
decaying side ends where the envelope is 5% of its anchor value (`ln 20/lambda`,
or `sqrt(ln 20/c)` from a Gaussian's centre), at least half a pseudo-period; a
growing side where it has grown by `e^(1/2)` (`1/(2 lambda)`), at most two
pseudo-periods -- further, the growth dominates the picture and the decay is a
flat line. Sides without such an envelope keep their end; the window is then
finalised (nice rounding). The reading gets its own 0.2 s and 24 probes past a
spent budget: `E^(-x) (Sin[x] + Sin[2 x])` spends the estimate's 2 s on its 403
features first.

The task asked for at least three pseudo-periods on a decaying side; with
`E^(-Abs[x]) Sin[2 x]` that is `+-9.4`, where the curve is flat beyond `+-3`, so
the floor is half a pseudo-period. Rendered and judged: every case shows the
decay to the 5% level and the first swings of the growth.

Golden table (205 Plot/Plot3D windows plus the cases of this section and §17,
regenerated from the v0.7668 binary before the change): four of the 205 changed,
all damped oscillations.

| `f` | before | after | why |
|---|---|---|---|
| `E^(x/10) Sin[x]` | `{-13, 7}` | `{-30, 6}` | decay to 5% at `-30`, growth by `e^(1/2)` to 5 |
| `Exp[-x^2] Sin[10 x]` | `{-1.3, 1.3}` | `{-1.8, 1.8}` | Gaussian to 5% (`sqrt(ln 20) = 1.73`) |
| `Exp[-x] Cos[5 x]` | `{-1.3, 1.3}` | `{-0.6, 3}` | decay to 5% at 3, growth to `-0.5` |
| `Cos[x] Exp[-x^2/100]` | `{-13, 13}` | `{-18, 18}` | Gaussian `c = 0.01`: `sqrt(ln 20/0.01) = 17.3` |

Of the added cases: `E^(-x/10) Sin[x]` `{-7, 13}` -> `{-6, 30}`;
`E^(-x^2) Cos[10 x]` `{-1.3, 1.3}` -> `{-1.8, 1.8}`; `E^(x/5) Sin[3 x]`
`{-6.5, 2.5}` -> `{-15, 3}`; `E^(-Abs[x]) Sin[2 x]` `{-5, 5}` -> `{-3, 3}`;
`E^(-x) (Sin[x] + Sin[2 x])` `{-6.5, 6.5}` -> `{-0.6, 3.2}`;
`E^(-x/3) Cos[2 x] + 1` `{-3.5, 3.5}` -> `{-1.5, 9}`; `Sin[x]/x` and `E^(-x)`
unchanged.

## 17. Issues #343–#345 (v0.7669–v0.7671)

### 17.1 A pole and a finite limit collapsed the window (#343, v0.7669)

`x/(x - 3)` got `{2.999995, 3.000023}` (since v0.7646). The trace: the features
were `0 3 3.00001`. `f''` is sampled as `Together` gives it,
`6/(-27 + 27 x - 9 x^2 + x^3)`; the expanded cubic is rounding noise within
`(27 eps)^(1/3) ~ 2e-5` of 3, and the machine bisection of `f''`'s sign change
stopped at `3.0000092`. The 40-digit check (#337) only confirms that a sign change
exists on the grid interval -- it does, at the pole -- not where it is. The two
points beside the pole outnumbered the zero in `pr_select`'s outlier rule
(the zero was a smaller cluster 3 / 9e-6 hull widths away) and the window was
padded around them.

- **Placement.** A derivative's sign change whose `|f_k|` just beside the
  bisected point is undefined or above the smaller bracket value (a pole; at a
  zero it is below both) is checked at 40 digits at `xz -+ 1e-9 max(1, |xz|)`,
  and when the signs there agree it is bisected again at 40 digits on the grid
  interval (`pr_hp_refine_sign`; about 35 probes, a value that is not real ends
  it at the pole itself). `f''` of `x/(x - 3)` changes sign at `3`.
- **Weighing.** `pr_select` counts the features of a cluster as distinct points
  (`1e-4 max(1, |x|)` apart): the same point found to two tolerances can no longer
  outvote a feature elsewhere.

The golden table did not catch it because it was recorded at v0.7651, after the
regression, and asserts that windows do not change, not that they are right:
its one linear quotient with a zero off the pole, `(2 x + 1)/(x - 4)`, was
recorded collapsed. The issue's cases are now in the table and in
`test_pole_with_finite_limit`.

| `f` | before | after |
|---|---|---|
| `(2 x + 1)/(x - 4)` (in the 205) | `{3.99996, 4.000008}` | `{-7.5, 6.5}` |
| `x/(x - 3)` | `{2.999995, 3.000023}` | `{-4.5, 4.5}` |
| `(x + 1)/(x - 3)`, `1 + 4/(x - 3)` | same | `{-7, 5}` |
| `(x + 1)/(x - 2)` | `{1.999986, 2.000003}` | `{-5.5, 3.5}` |
| `(x - 1)/(x + 2)` | `{-2.000003, -1.999986}` | `{-3.5, 5.5}` |
| `(3 x - 1)/(x + 4)` | `{-4.000008, -3.99996}` | `{-6.5, 7}` |
| `(x + 1)/(x - 1/2)` | `{0.4999985, 0.5000075}` | `{-3.4, 1.4}` |
| `10/(1 - E^(-x/5)/2)` | `{-3.46579, -3.46563}` | `{-14, 7}` |
| `x^2/(x^2 - 4)` | `{-4.5, 4.5}` | `{-4, 4}` |
| `(x^2 - 1)/(x^2 - 9)` | `{-6.5, 6.5}` | `{-6.5, 6}` |

The last two lose a duplicate pole (`+-2.0000022`); the asymmetry of the last is
`pr_extend_to_limit` reading a sample that lands on the pole on one side only
(left open). Rendered: every window shows the zero, the pole and both branches;
the plotter's vertical range still trims the far branch of `x/(x - 3)` near the
top of the picture.

### 17.2 InterpolatingFunction domains (#345, v0.7670)

`pr_interp_window` walks the body for calls whose head is an
`InterpolatingFunction` (or `Derivative[n][InterpolatingFunction[...]]`) with an
argument in the variable and reads the domain from the object's first argument,
`{{xmin, xmax}, ...}`, dimension by argument position -- no probing of values. The
argument `x` maps to the domain itself; an affine one (four values, the other
variable at 0) maps it back (`y[2 x]` on `{0, 10}` -> `{0, 5}`); any other is
skipped. Several domains intersect; disjoint ones give their hull. The window is
that interval, exact, before any other stage: `Plot` (also for a List of curves),
`ParametricPlot` (the `t`-domain), `Plot3D` and `ContourPlot` of a function (both
axes from a 2-D object; one axis when only it is interpolated).

| body | before | after |
|---|---|---|
| `y[x]` of `y' == -y`, `y[0] == 1` on `{0, 10}` | `{-2, 2}` | `{0, 10}` |
| `y' == y (1 - y)`, `y[0] == 1/10` | `{-2, 2}` | `{0, 10}` |
| `y'' == -y` on `{0, 12}` | `{-10, 10}` | `{0, 12}` |
| `Interpolation[Table[{k, k^2}, {k, 2, 10}]][x]` | `{-10, 10}` | `{2, 10}` |
| `y[2 x]`, `y[x - 3]`, `y'[x]`, `y[x]^2 + 1` | | `{0, 5}`, `{3, 15}`, `{0, 12}`, `{0, 10}` |
| `ParametricPlot` `{x[t], y[t]}` on `{0, 7}` | | `{0, 7}` |
| `Plot3D` of a 2-D `Interpolation` on `{0, 4} x {-1, 3}` | | `{{0, 4}, {-1, 3}}` |

Golden table: unchanged.

### 17.3 Close curves and rounding noise (#344, v0.7671)

The zeros of `g - h` join the window of `Plot[{g, h}]` (§10). Curves that stay
close cancel in `g - h` as written: `2 x` against `((x + 0.1)^2 - x^2)/0.1`
differ by the constant `0.1`, `x` against `(x^3 + 1)/(x^2 + 1)` by
`(x - 1)/(x^2 + 1)`, and far out the machine samples of the written difference
are noise whose sign changes read as crossings near `10^8`.
`pr_difference_exact` (used by the window and by `Intersections`) rationalizes
approximate numbers (`Rationalize[_, 0]`: `0.1` is `1/10`) and takes `Together`
when it is at most twice the size -- the first pair becomes the constant `-1/10`,
the second a stable quotient -- and every crossing the window keeps must pass
the 40-digit zero test (`pr_hp_zero` at `x0 -+ 1e-6 max(1, |x0|)`).

| `{f, g}` | before | after |
|---|---|---|
| `{2 x, ((x + 0.1)^2 - x^2)/0.1}` (and the `1/10` form) | `{-1.4*^8, 1.4*^8}` | `{-11, 10}` |
| `{3 x^2, ((x + 0.1)^3 - x^3)/0.1}` | `{-1.4*^8, 1.4*^8}` | `{-11, 10}` (crossing at `-1/30`) |
| `{3 x^2 - 1, (((x + 0.1)^3 - (x + 0.1)) - (x^3 - x))/0.1}` | `{-1.4*^8, 1.4*^8}` | `{-11, 10}` |
| `{x, (x^3 + 1)/(x^2 + 1)}` | `{-2*^8, 2*^8}` | `{-10, 11}` (crossing at 1) |
| `{2 x, (2 x^7 + 5 x^2 + 4 x + 1)/(x^6 + 6 x^2 + 1)}` | `{-1.1*^8, 1.1*^8}` | `{-10, 11}` |

`{Sin[x], Cos[x]}`, `{x, x^2}`, `{x^2, 2 - x^2}`, `{Exp[x], x + 2}` unchanged;
golden table otherwise unchanged.

## 18. The field plots: DensityPlot, VectorPlot, StreamPlot (v0.7709)

Three more estimators and the iterator-less forms of their plots. Code:
`src/graphics/plotrange_fields.c`; the rewrite is §14.1's with two new kinds
(`PR_KIND_DENSITY`, `PR_KIND_VECTOR`). Tests: `tests/test_plot_range_fields.c`.
Reference: `docs/spec/builtins/graphics.md`.

| Call | Result |
|---|---|
| `DensityPlot`EstimatePlotRange[f, x, y]` / `[f]` / `[{f1, ...}, x, y]` | `{{xmin, xmax}, {ymin, ymax}}`: `Plot3D`EstimatePlotRange` outright |
| `VectorPlot`EstimatePlotRange[{vx, vy}, x, y]` / `[{vx, vy}]` | `{{xmin, xmax}, {ymin, ymax}}`: the phase portrait |
| `VectorPlot`EstimatePlotRange[{{vx, vy}, {wx, wy}, ...}, x, y]` | the hull of the fields' windows |
| `StreamPlot`EstimatePlotRange[...]` | the same as VectorPlot's |

`DensityPlot[f]`, `DensityPlot[f, x, y]`, `VectorPlot[{vx, vy}]`,
`VectorPlot[{vx, vy}, x, y]`, `StreamPlot[...]` likewise (with options) are
rewritten through `plot_auto_range_rewrite_kind`; `Head::novar` when the body
does not have two free variables; explicit iterators are untouched. None of the
three has an arity-table entry, so no minimum changed.

### 18.1 What the plots show

A density plot colours the surface `z = f(x, y)`: everything a reader needs of
it is what Plot3D needs, so its window is Plot3D's and it has no routine of its
own. A vector plot and a stream plot draw the same thing, the **direction
field** of `F = (P, Q)`, and a reader reads a phase portrait from it: where the
flow stops and what it does there (the equilibria and their type), where the
field is singular, the closed orbits that attract or repel the flow, and the
separatrices that divide the plane into basins. None of these is a feature of
`P` or `Q` alone -- the surface windows of the components miss the van der Pol
cycle and the pendulum's separatrices -- so the field has an estimator of its
own, shared by both plots.

### 18.2 The features (`vf_open`)

- **Equilibria.** `Solve[{P == 0, Q == 0}]` (then NSolve on the box) through
  `pr_solve_2d`, and on the grids `[-S, S]^2`, `S = 1, 10, 100` (41 x 41),
  Newton's method from every cell where both components change sign (or vanish),
  kept within two cells: Solve's declines (`{Cos[x] - y, y - x}`) and its
  two-parameter families (`{Sin[x y], Cos[x + y]}`) are covered. A point counts
  when `|F|` there is below `1e-8` of `|F|` a step `1e-3 max(1, |p|)` away (a zero of
  a numerator at a pole is not one). **Classification** from the Jacobian
  (symbolic partials, else central differences) by trace and determinant: saddle
  (`det < 0`), node (real eigenvalues), focus, centre (`tr = 0`, `det > 0`),
  degenerate (`det = 0`, relative `1e-9`). The **Poincare index** is `sign(det)`
  for a hyperbolic point and the winding number of `F` on a small circle for a
  degenerate one (`{x^2 - y^2, 2 x y}`, the field `z^2`: index 2). An equilibrium
  without a Jacobian (on a domain boundary: `{Sqrt[x], y - 1}` at `(0, 1)`) is
  degenerate of unknown index.
- **Periodic directions**: `pr_period_q` of the List `{P, Q}` per variable.
- **Singular sets**: the zero sets of `Denominator[Together[P]]` and of `Q`'s,
  read through their bounding points (`{h, h_y}`, `{h, h_x}`, as the 2-D
  estimator reads a curve). A point is **isolated** when `h` keeps one sign and
  stays above 1% of its maximum on circles of radius `1e-3` and `1e-2` about it
  (a curve crosses the circle; a square `(x - y)^2` touches 0 along its line); an
  isolated singular point gets its index and the mean radial and tangential parts
  of `F/|F|` on a circle (source, sink, vortex, spiral source/sink, saddle for
  index -1). A curve is unbounded when `h` changes sign on circles of radius
  `10^4` and `10^5` (3600 points each).
- **Nullclines** `vx == 0`, `vy == 0`: the bounding points of the numerators'
  curves, unbounded by the same ring test.

Then, in the provisional window (the features above through §18.3's rule):

- **Neighbourhoods.** Each node, focus and centre in the window is shown out to
  the scale of its direction field (below), at most halfway to the nearest other
  equilibrium; the window is then chosen again. Around a saddle the
  separatrices carry the structure.
- **Limit cycles** (`vf_cycles_about`). Every closed orbit of a planar field
  encloses stationary points of total index +1, so the cycles are sought about
  the equilibria and isolated singular points of index +1 in the window (at most
  four, nearest the window's centre first). Along a ray from the point, the
  **Poincare return map**: from radius `r`, the trajectory is followed (RK4 on
  the unit direction field, step `0.02` times the distance from the point, halved
  while the direction turns by more than 0.05 rad in a step -- the bends near a
  saddle are followed as accurately as the straight stretches) until its winding
  angle about the point reaches `2 Pi`; the crossing is interpolated, the drift
  is `(P(r) - r)/r`. 28 radii from `10^-3 L` to `10^2 L` (`L` the window's
  half-width). A trajectory that leaves the disc of radius `10^3 L` escapes, and so
  do all from larger radii (a closed orbit enclosing the start would trap it); one
  that reaches another stationary point, stalls, or has not begun to turn in 1000
  steps gives no return. A sign change of the drift between neighbouring radii
  (both above `10^-4`, the integrator's accuracy) is a cycle, refined by bisection
  in `r` to `10^-9`; its extent is one turn followed in the direction in which it
  attracts (an unstable cycle repels too fast to be followed forward: the field
  `r (r^2 - 1) (r^2 - 4)` grows by about `e^150` per turn at `r = 2`). When every
  return closes to `10^-4` the point is a nonlinear centre; a linear centre whose
  returns drift near it is reclassified as the weak focus it is (`{y, -x - x^2 y}`:
  stable focus; Lotka-Volterra's `(1, 1)` stays a centre).
- **Separatrices** (`vf_follow`). From each saddle in the window (at most
  eight), along its two eigenvectors, the four branches: the unstable manifold
  forward, the stable one backward in time, from `1e-4` of the window (or of the
  nearest equilibrium) off the saddle, with step `0.02` times the distance to the
  nearest equilibrium (at most `0.01 W`). A branch ends at an equilibrium it
  comes within `10^-3 W` of (its own saddle only after leaving it: a homoclinic
  loop), escapes beyond `5 W`, or is unresolved (20000 steps, undefined, out of
  time). The equilibria checked are those within `1.2 W`, refreshed every 32
  steps (a periodic field has hundreds).

### 18.3 The window (`vf_choose`)

- **Features**: the equilibria, isolated singular points, the bounding points of
  singular curves and of bounded nullclines, the limit cycles' extents, and the
  extents of the separatrices that connect a saddle to an equilibrium (a branch
  that escapes says nothing about a finite window).
- **Per axis**: a periodic direction gets two periods `[-P, P]`. Otherwise the
  hull of the features -- every one, not Plot's outlier rule: an equilibrium far
  from the others is still part of the portrait (and the rule dropped a saddle
  behind the cluster of separatrix ends near a node). **Infinitely many**
  equilibria (a family varying along that axis, or features crowding the outer
  decades): `[-S, S]`, the least `S` on the 1-2-5 ladder whose *square* holds five
  equilibria -- counted in the plane, since the zeros of `Sin[x y]` crowd each axis
  near 0 while lying far out along the other.
- **Padding**: a quarter of the larger hull width on each side of both axes; an
  axis with a single coordinate takes the other's width; the neighbourhoods of
  the nodes, foci and centres are added whole (they are a margin of their own);
  no axis narrower than a quarter of the other.
- **A lone point** (one equilibrium or singular point, nothing else): the scale
  of its **direction field** -- the least radius `rho` (ladder `10^-3 .. 10^4`
  times `max(1, |p|)`, factor 1.25) at which the directions of `F` at `rho` and at
  `rho/2` differ by more than 0.3 rad in one of 16 directions; half-width
  `2 rho`. A field homogeneous about the point (linear; `{-y, x}/(x^2 + y^2)`;
  the dipole) has the same directions at every radius and no scale: half-width 3.
- **No feature at all** (`{1, x^2}`, `{Log[x], 1/y}`): the Plot3D windows of the
  components, unioned, then trimmed like the rest to where the whole field is
  real.
- **Safeguards** (`pr_finalize_2d`) on `If[Im[P] == 0 && Im[Q] == 0, P^2 + Q^2]`
  (held: `Sqrt[x]^2` evaluates to `x`, real where `Sqrt[x]` is not): sanity, the
  domain trim (`{Sqrt[x], y - 1}` starts at `x = 0`), 20% defined, nice rounding,
  the default `[-10, 10]^2` (domain-trimmed) as the fallback; ends are tidied to
  their short decimals (`-0.3`, not `-0.30000000000000004`).

### 18.4 Routines

| Routine | Built on |
|---|---|
| `VectorPlot`EstimatePlotRange`Equilibria` | the equilibria with type, eigenvalues and index, sorted; infinitely many: those in the estimated window, `"Infinite" -> True`, `"Period"` |
| `VectorPlot`EstimatePlotRange`Singularities` | the isolated singular points with type and index, and the singular curves' bounding points (`"Infinite"` by the ring test) |
| `VectorPlot`EstimatePlotRange`Nullclines` | the bounding points of `vx == 0` and `vy == 0`, `"Infinite"` by the ring test |
| `VectorPlot`EstimatePlotRange`LimitCycles` | `vf_cycles_about`: centre, a point of the cycle, its extent, stability |
| `VectorPlot`EstimatePlotRange`Separatrices` | `vf_follow`: per branch the saddle, the manifold, where it goes (`To`) or comes from (`From`), its extent |

No routine for DensityPlot (its features are Plot3D's, which have theirs) and
none for StreamPlot (its portrait is VectorPlot's). Nullclines overlap
`Plot3D`EstimatePlotRange`ZeroCurves` of each component as
`PolarPlot`EstimatePlotRange`OriginPassages` overlaps `Zeros`: the same
machinery under the field's name, the two curves labelled.

### 18.5 Reference cases (rendered and judged by eye)

Rendered with `Export` to PDF (PNG export needs an OpenGL context, which a
headless session lacks) and converted to PNG. Times are the estimator's alone.

| Case | Window | ms | Verdict |
|---|---|---|---|
| `VectorPlot[{y, -x}]` | `{-3, 3}^2` | 15 | centre, self-similar |
| `VectorPlot[{x, -y}]` | `{-3, 3}^2` | 8 | saddle, both eigen-directions |
| `StreamPlot[{y, -x - x^3}]` | `{-5, 5}^2` | 18 | orbits turning from ellipses to lens shapes |
| `StreamPlot[{y, (1 - x^2) y - x}]` | `{{-3.5, 3.5}, {-4.5, 4.5}}` | 173 | the van der Pol cycle whole, flow onto it from both sides |
| `StreamPlot[{-y + x (1 - x^2 - y^2), x + y (1 - x^2 - y^2)}]` | `{-1.8, 1.8}^2` | 80 | the unit cycle, spiral inside |
| `StreamPlot[` two cycles `r = 1, 2]` | `{-3, 3}^2` | 134 | both cycles, stable inside unstable |
| `StreamPlot[{x (1 - y), y (x - 1)}]` | `{-0.3, 1.8}^2` | 20 | saddle and the centre's orbits |
| `StreamPlot[{x (3 - x - 2 y), y (2 - x - y)}]` | `{{-0.8, 4.2}, {-1.2, 2.8}}` | 48 | all four equilibria, the saddle's separatrix between the basins |
| `StreamPlot[{y, x - x^3}]` | `{{-2.2, 2.2}, {-1.5, 1.5}}` | 32 | both homoclinic loops and the centres inside |
| `StreamPlot[{y, -Sin[x]}]` | `{{-2 Pi, 2 Pi}, {-3, 3}}` | 55 | two periods, the separatrices (`|y| <= 2`) and the rotations above them |
| `StreamPlot[{y, -Sin[x] - y/5}]` | `{{-2 Pi, 2 Pi}, {-2.6, 2.6}}` | 536 | spirals into the foci, separatrices whole |
| `VectorPlot[{-y, x}/(x^2 + y^2)]` | `{-3, 3}^2` | 23 | vortex, scale-free |
| `StreamPlot[{2 x y, y^2 - x^2}/(x^2 + y^2)^2]` | `{-3, 3}^2` | 37 | the dipole's loops |
| `StreamPlot[{x, y}/(x^2 + y^2 - 1)]` | `{-1.5, 1.5}^2` | 48 | the singular circle and the flow across it |
| `StreamPlot[{Sqrt[x], y - 1}]` | `{{0, 3}, {-2, 4}}` | 30 | starts at the domain edge, the equilibrium on it |
| `StreamPlot[{Sin[x y], Cos[x + y]}]` | `{-5, 5}^2` | 1075 | a dozen equilibria of an infinite set |
| `StreamPlot[{Log[x], 1/y}]` | `{{0, 10}, {-10, 10}}` | 40 | no point feature: surface windows, trimmed to `x > 0` |
| `DensityPlot[Sin[x] Cos[y]]` | `{-2 Pi, 2 Pi}^2` | 0 | two periods |
| `DensityPlot[Exp[-(x^2 + y^2)] Sin[3 x]]` | `{{-5, 5}, {-1.5, 1.5}}` | 151 | the wave packet (Plot3D's window) |

Scaling a field's picture scales the window: `{y, (1 - x^2/100) y - x}` is van
der Pol with `x -> 10 x`, and its window is exactly ten times (`{{-35, 35},
{-45, 45}}`). `leaks --atExit` over the reference cases and every routine: 0
leaks.

### 18.6 Open issues

- Semi-stable cycles (the drift touches 0 without changing sign) are not found,
  and a cycle that encloses no equilibrium in the provisional window is not
  sought.
- A weak focus whose drift stays below `10^-4` a turn at every radius tried
  (cubic in `r` near the point) is reported a centre.
- A featureless field keeps the components' surface windows, which know nothing
  of the flow (`{Log[x], 1/y}` is `{0, 10}` wide; its interesting region is near
  `x = 1`, `y = 0`).
- Poles written through `Tan`/`Sec` (no denominator after `Together`) are not
  singular sets of the field; a periodic field still gets two periods.

## 19. ComplexPlot and ComplexPlot3D: a rectangle of the complex plane

The window of a domain colouring is a rectangle of the z-plane, given like the
iterator `{z, zmin, zmax}` by two complex corners. The picture shows the phase of
`f` as hue and its modulus as lightness (`L = |f|/(1 + |f|)`: black at zeros, white
at poles), so what a reader must see are the points where the phase winds (zeros
and poles, with their orders), the points where it is discontinuous on every small
circle (branch points, and the principal cuts that leave them), the points where
every value is taken (essential singularities, accumulation points of zeros or
poles), the period of a periodic `f`, and for a lone feature the scale at which the
modulus is readable. Code: `src/graphics/plotrange_complex.c`; tests:
`tests/test_plot_range_complex.c`.

| Call | Result |
|---|---|
| `ComplexPlot`EstimatePlotRange[f, z]` / `[f]` | `{zmin, zmax}`, the corners `xmin + I ymin`, `xmax + I ymax` |
| `ComplexPlot`EstimatePlotRange[{f1, f2, ...}, z]` | the hull of the windows, made square about its centre |
| `ComplexPlot3D`EstimatePlotRange[f, z]` / `[f]` | the same window (delegates: the surface `|f|` coloured by `Arg[f]` has the same features) |
| `ComplexPlot[f]`, `ComplexPlot[f, z]`, `ComplexPlot3D[f]`, ... with or without options | rewritten to `{z, zmin, zmax}` by `plot_auto_range_rewrite_kind` (`PR_KIND_COMPLEX`); no unique free variable: `ComplexPlot::novar`, unevaluated |

The window is **square**: ComplexPlot draws at `AspectRatio -> 1`, and a domain
colouring distorted by unequal axes loses the right angles between its phase and
modulus lines (it is a conformal picture).

### 19.1 Candidates

One pool per function (`cz_pool_build`), as in §12: every candidate tagged with the
feature it is sought as, then confirmed or dropped by the numbers.

| Kind | Symbolic source | Numeric source |
|---|---|---|
| zero | `Solve[f == 0, z]` over the complexes (NSolve when it declines) | argument-principle grids |
| pole | `Solve[Denominator[Together[f]] == 0]`; `Cos[u] == 0` for `Tan[u]`, `Sec[u]` (and `Sin`, `Cosh`, `Sinh` for `Cot`/`Csc`, `Tanh`/`Sech`, `Coth`/`Csch`); `u == -k` for `Gamma[u]`, `u == 1` for `Zeta[u]` | the grids |
| branch point | for each multivalued occurrence `h[u]`: `Solve[u == b]` for every branch value `b` of `h`, `Denominator[Together[u]] == 0` for `b = Infinity` | — |
| essential singularity | the poles of the argument `u` of a transcendental head (`Exp`, `b^u`, the trigonometric and hyperbolic functions, `Gamma`, `Erf`, `Zeta`) | the accumulation points of solution families |

A Solve family (`C[1]`) contributes its members `C = -3 .. 3`, and records its
value at `C -> Infinity` (an accumulation point when finite: `1/(2 Pi C[1])` at 0).

**Branch values** (`cz_branch_heads`): `Log` 0 and `Infinity` (logarithmic);
`u^(p/q)` (`Sqrt` included) 0 and `Infinity` (algebraic, exponent `p/q`; an
irrational or complex exponent is logarithmic); `ArcSin`, `ArcCos` `+-1` (exponent
1/2) and `Infinity`; `ArcTan`, `ArcCot` `+-I`; `ArcSinh` `+-I`, `ArcCosh` `+-1`
(1/2), both logarithmic at `Infinity`; `ArcTanh`, `ArcCoth` `+-1`; `ArcSec`,
`ArcCsc`, `ArcSech` `+-1` (1/2) and 0; `ArcCsch` `+-I` and 0; `ProductLog` `-1/E`
(1/2); `LogGamma` 0. `u^v` with both in `z` is logarithmic at the zeros of `u`.

**The grids.** On `40 x 40` cells over `[-S, S]^2`, `S = 1, 10` (and 100 when
nothing at all was found), the phase's wrapped differences around each cell's four
corners sum to `2 Pi m`; a cell with `m != 0` is refined by Newton's method on `f`
(`m > 0`) or `1/f` (the derivative by a central difference; at most two cells
away). This finds the zeros Solve gives up on: `E^z == z` gives Solve one branch,
`-ProductLog[-1]`, and the grid the branches `k = +-1` (`2.06 +- 7.59 I`). A cell
crossed by a cut has an arbitrary winding; the circle test drops what it gives. The
nodes sit `0.12` and `0.23` of a cell off the axes, are evaluated from the origin
outward, and a nonzero winding is checked on the edges sampled twice (and four
times) as finely; a slow body gets coarser grids (§19.8).

### 19.2 Confirmation

Each candidate is looked at on circles about it (`cz_ring`, 64 samples), of radius
`rho = 1e-3 max(1, |z0|)` kept within a quarter of the distance to the nearest
other candidate, and `rho/4`:

- **Zero / pole of order m**: the same winding number `m != 0` on both circles
  (argument principle), no discontinuity on either, and `log |f|` growing between
  them at that rate (`(mean log10|f|(rho) - mean log10|f|(rho/4))/log10 4` within
  `0.25 |m| + 0.15` of `m`). A denominator root cancelled into a zero is reported as
  a zero.
- **Discontinuity** on a circle: a step between neighbouring samples more than six
  times the median step that keeps at least half its size when its arc is sampled
  16 times more finely (a smooth step shrinks 16-fold).
- **Branch point** of occurrence `h[u]` at branch value `b`: `f` discontinuous on
  both circles, and `h` does branch there -- with `k` the order of `u - b` at `z0`
  (the winding of `u - b`; of `1/u` for `b = Infinity`), logarithmic when `k != 0`,
  algebraic `(u - b)^(p/q)` when `k p/q` is not an integer. So `Sqrt[z^2]`, cut along
  the imaginary axis through 0, has no branch point (`k = 2`), while `Log[z^2]` does.
  When `u` is itself cut at `z0` the discontinuity of `f` decides alone.
- **Essential singularity** (Casorati--Weierstrass): the spread `max - min` of
  `log10 |f|` on a circle of radius `rho` (half the distance to the nearest
  confirmed feature, at most `max(1, |z0|)/2`) and on one of radius `rho/4`: at
  least doubled (plus one decade) and above three decades. At a pole or a zero the
  spread does not depend on the radius; at `Exp[1/z]` it is `0.87/rho` decades.
  When the values overflow (`E^(1/z)` within `1/709` of 0) the circles grow by 4.
  An accumulation point of confirmed zeros, poles or branch points (two confirmed
  members of a family) is reported too: `Tan[1/z]` at 0.

**Infinite sets.** A family with two confirmed members makes its kind infinite.
The set's period is read from its points (`cz_set_period`): the least translation
that maps every point whose image stays in the set's bounding box onto another
point, kept when it divides the period of `f` or when no two points are closer
(the zeros of `Sin[z]/z` miss 0, and `4 Pi` maps them into themselves inside
their box; `Tan`'s two pole families `-Pi/2 + 2 Pi k`, `Pi/2 + 2 Pi k` interleave
into period `Pi`). Representatives (`cz_representatives`): with a period `P` the
points within `2 |P|` of the origin, as the 1-D routines keep them; accumulating
at a point, the 12 farthest from it; otherwise the points within four typical
spacings beyond the one nearest the origin, ties kept (`Gamma`: `0 .. -4`).

**Partial searches.** The grids see `[-10, 10]^2`, and NSolve of a transcendental
equation returns the roots in a region of its own choosing (`BesselJ[0, z]`:
twenty zeros out to `-49`, not symmetrically). Their points are marked, and for the
window a kind with eight or more marked points is read through the representatives
rule as if it were infinite: `BesselJ[0, z]` `{-55 - 40 I, 25 + 40 I}` ->
`{-17 - 15 I, 14 + 16 I}` (and, cut by its growth, §19.8, `{-12 - 10 I, 8 + 10 I}`), `AiryAi[z]` `{-31 - 15 I, -1 + 15 I}` -> `{-7.6 - 3 I,
-1.6 + 3 I}`. Solve's finite answers are never cut (the 100 roots of `z^100 - 1`,
the roots of a polynomial wherever they are); the routines report everything found.

### 19.3 The period of f

`cz_period_walk`: every occurrence of `z` must lie inside a periodic head whose
argument is `a z + b` with `a` a nonzero number -- `Sin`, `Cos`, `Sec`, `Csc`:
`2 Pi/a`; `Tan`, `Cot`: `Pi/a`; `Exp`, `Sinh`, `Cosh`, `Sech`, `Csch`: `2 Pi I/a`;
`Tanh`, `Coth`: `Pi I/a`; `b^(a z + c)`: `2 Pi I/(a Log[b])` -- and the periods of
the occurrences must be parallel and commensurate (the ratio `p/q` with `q <= 64`
to `1e-9`); their common multiple is the candidate. `Sin[z] + Exp[z]` has periods
`2 Pi` and `2 Pi I` and none in common: not periodic, as it should be (only an
elliptic function has two independent periods, and none of these heads makes one).
The candidate is verified at nine scattered points (`|f(z + P) - f(z)| <= 1e-7
(|f(z)| + 1e-3)`, at least five defined) and reduced to its least divisor `P/k`,
`k <= 24`, that also holds: `Sin[z]^2` -> `Pi`, `Sin[(1 + I) z]` -> `Pi - Pi I`.

### 19.4 The window

- **Periodic `f`**: two periods along the period's direction, centred on the
  origin there; across it, the features of the strip (each feature reduced into one
  period about the origin) at twice their half-extent, centred on the origin when
  they lie well inside. A real or imaginary period keeps its exact multiples, and
  the other side of the square matches (`Sin[z]`: `{-2 Pi - 2 Pi I, 2 Pi + 2 Pi I}`;
  `Exp[z]` likewise, two periods along the imaginary axis).
- **Several features**: the smallest circle enclosing them (`cz_enclosing`,
  Welzl's incremental construction), centre `c`, radius `R`; the half-width is
  `R + min(R, d/2)`, `d` the median distance from a feature to its nearest
  neighbour: each feature is seen with half a spacing around it, and two features
  at twice their distance (`z^2 - 1` -> `{-2 - 2 I, 2 + 2 I}`). The circle, not the
  bounding box, because the roots of unity must be centred on the origin in every
  orientation.
- **A lone feature** (or none): the modulus scale. Circles of radius `10^-6 ..
  10^6` (eight per decade) about the feature; the window's half-width is the end of
  the first radius range on which `|f|` stays within `[1/2, 2]` on the whole circle
  (bisected): where the lightness has left the readable middle of the ramp
  (`z` -> `+-2`, `z^2` -> `+-1.5`, `1/z` -> `+-2`, `Sqrt[z]` -> `+-4`, `5 z` ->
  `+-0.4`). A run that never ends (`f` tends to a nonzero constant: the essential
  singularity of `Exp[1/z]` is seen inside the radius where its run starts,
  `1/Log[2]`) gives its start. With no feature at all the window is twice the end
  of the run about the origin, so that `f` is seen leaving the band (`Exp[z^2]`:
  `+-1.8`, its four sectors). No readable circle: `+-10`, or `max(1, |c|/2)` about a
  lone feature.
- **Growth** (§19.8): a periodic or multi-feature square is cut down, or moved, to
  where `|f|` stays within 1000-fold of its level across the features, when it
  grows faster than any power past that (`MathieuC[3, 1, z]` `+-2.2`;
  `Exp[Exp[z]]` moved to `Re z <= 2`, two periods kept).
- **Safeguards**: the square is rounded outward to a nice step on both axes and
  then to equal widths (exact periodic ends kept), each axis through `pr_sane`
  (finite, ordered, `<= 1e15`, minimum width `max(1e-10, 1e-6 |centre|)`), and at
  least 20% of a `41 x 41` grid defined (`11 x 11` for a slow body or past the
  budget); else `{-10 - 10 I, 10 + 10 I}`. A constant body, a body undefined
  everywhere (`Indeterminate + z`) and a feature beyond `1e12` (`z - 10^20`) take
  the fallback.

Budgets: the 2-D estimator's (`PR_BUDGET_2D`, 3 s per function, scaled by
`MATHILDA_TC_SCALE`), each Solve `PR_SOLVE_SECS` and NSolve `PR_NSOLVE_SECS` under
`pr_guarded` (TimeConstrained, `$RecursionLimit` overflow contained), every probe
quiet. Typical bodies take 1-10 ms (5 000-10 000 compiled values); `Zeta[z]`
0.6 s (~1 000 values, 0.5 ms each, interpreted; it was 1.5-2 s).

### 19.5 Routines

| Routine | Answer |
|---|---|
| `ComplexPlot`EstimatePlotRange`Zeros[f, z]` | `{{z0, m}, ...}`, sorted by real then imaginary part; an infinite set `<|"Points" -> ..., "Infinite" -> True, "Period" -> P, "AccumulatesAt" -> z1|>` |
| `ComplexPlot`EstimatePlotRange`Poles[f, z]` | `{{z0, m}, ...}`, the same convention (`Gamma[z]`: infinite, no period) |
| `ComplexPlot`EstimatePlotRange`BranchPoints[f, z]` | the finite branch points, the same convention (`Log[Sin[z]]`: infinite, period `Pi`) |
| `ComplexPlot`EstimatePlotRange`BranchCuts[f, z]` | per multivalued occurrence `<|"Function" -> h[u], "Cut" -> cond, "Lines" -> {Line[...], ...}|>`: `cond` the principal cut in `u` (`Log`, `Sqrt`: `Im[u] == 0 && Re[u] < 0`; `ArcSin`: `Im[u] == 0 && Abs[Re[u]] >= 1`; `ArcTan`: `Re[u] == 0 && Abs[Im[u]] >= 1`; ...), the lines its preimage in the estimated window |
| `ComplexPlot`EstimatePlotRange`EssentialSingularities[f, z]` | the essential singularities and accumulation points |
| `ComplexPlot`EstimatePlotRange`Period[f, z]` | the least period (a machine number, the one with a positive real part, or the positive imaginary one), or `None` |

All take `[f, z]` or `[f]` (the single free variable), and a list gives a list.
The cut's lines (`cz_trace_cut`): for each segment `s + d t` of the head's cut in
the `u`-plane, the crossings of `Im[(u - s)/d] == 0` on the edges of a `96 x 96`
grid over the window, bisected, kept where `u` is continuous (not its pole, nor
its own cut), `0 <= Re[(u - s)/d] <= len`, and `f` itself jumps across (so a cut
that the rest of `f` cancels, or a table entry that disagreed with the kernel's
branch, draws nothing); the crossings are joined cell by cell and chained into
polylines.

### 19.6 Reference cases (rendered and judged)

PNG export needs an OpenGL context, which the agent session lacks; each case was
exported with `Export["case.pdf", ComplexPlot[f, PlotPoints -> 150]]` (the same
Graphics) and converted to PNG for viewing. ComplexPlot3D has no PDF projection;
its window is the same.

| Case | Window | ms | Verdict |
|---|---|---|---|
| `z` | `{-2 - 2 I, 2 + 2 I}` | 1 | the zero, the colour wheel saturated to the edge |
| `z^2` | `+-1.5` | 1 | double winding, readable |
| `z^2 - 1` | `+-2` | 1 | both zeros |
| `(z^2 + 1)/(z^2 - 1)` | `+-1.8` | 1 | two zeros, two poles |
| `z^5 - z + 1` | `{-2 - 1.8 I, 1.6 + 1.8 I}` | 2 | all five roots |
| `1/((z - 1)(z + 1)(z - I))` | `+-1.8` | 4 | three poles |
| `Sin[z]` | `+-2 Pi` (exact) | 1 | two periods; the zeros on the axis, growth toward `+-I Infinity` white |
| `Tan[z]` | `+-Pi` | 1 | two periods; zeros and poles alternate, `+-I` above and below |
| `Exp[z]` | `+-2 Pi` | 1 | two periods along the imaginary axis |
| `Cosh[z]` | `+-2 Pi` | 4 | zeros `+-I Pi/2 + 2 Pi I k` |
| `Sqrt[z]` | `+-4` | 1 | branch point and cut |
| `Log[z]` | `{-0.5 - I, 1.5 + I}` | 1 | branch point, cut, the zero at 1 |
| `Sqrt[z^2 - 1]` | `+-2` | 1 | branch points `+-1`, cuts `[-1, 1]` and the imaginary axis |
| `ArcTan[z]` | `+-1.5` | 1 | branch points `+-I`, cuts outward |
| `ArcCosh[z]` | `+-2` | 1 | the cut `(-Infinity, 1]` |
| `ProductLog[z]` | `{-0.6 - 0.4 I, 0.2 + 0.4 I}` | 4 | branch point `-1/E` and the zero at 0 |
| `Log[z + 5]` | `{-5.5 - I, -3.5 + I}` | 2 | branch point, zero at `-4` |
| `Log[Sin[z]]` | `+-2 Pi` | 2 | branch points `Pi k`, the cuts where `Sin` is negative, double zeros |
| `Exp[1/z]` | `+-1.8` | 4 | the essential singularity's circles |
| `Sin[1/z]` | `+-0.35` | 1 | zeros crowding 0 |
| `Tan[1/z]` | `+-0.65` | 2 | zeros and poles crowding 0 |
| `Exp[z^2]` | `+-1.8` | 7 | no feature: the four sectors |
| `Gamma[z]` | `{-4.6 - 2.6 I, 0.6 + 2.6 I}` | 4 | poles `0 .. -4` |
| `Sin[z]/z` | `+-11` | 2 | zeros `+-Pi .. +-3 Pi`; cut by growth from `+-18`, where `|f|` reached `10^6.3` off the axis |
| `E^z - z` | `{-13 - 11 I, 9 + 11 I}` | 2 | the three zeros nearest the origin; moved left, off the growth of `E^z` |
| `BesselJ[0, z]` | `{-12 - 10 I, 8 + 10 I}` | 8 | the zeros to `+-8` (a partial set, cut; by growth from `{-17 - 15 I, 14 + 16 I}`, `10^6` at the corners) |
| `z^(1/3)` | `+-8` | 1 | branch point; `|z|^(1/3)` reaches 2 at 8 |
| `Zeta[z]` | `{-9 - 5.5 I, 2 + 5.5 I}` | 620 | the pole 1 and the trivial zeros to `-8`; the first nontrivial zero (`14.1 I`) is beyond the grids (open issue) |

`leaks --atExit` over the estimator, every routine and the rewritten plots of the
reference cases: 0 leaks (the plotters' own argument array, which `builtin_complexplot`
and `builtin_complexplot3d` leaked on every call, is now freed).

### 19.7 ComplexPlot3D: the vertical range, the box and the legend

The rectangle above is the horizontal window. The vertical range of the surface
`|f|` was a 95th-percentile clamp of the sampled heights: every height above the
percentile was set to it, so any function whose top 5% is genuine growth was cut
and flattened into plateaus that looked like data (`MathieuC[3, 1, z]` on
`±2 ± 2 I`: range `{0, 95.65}` where `|f|` reaches 418 at the corners, with flat
tops over all four corners; `Sin[z]`, `Exp[z]`, `z^2` likewise capped). It is now
Plot3D's automatic range (§10.3, `grid_band_trim`), through the same routine:
`plot3d_height_band` (`plot3d.c`, declared in `plot3d.h`) reads a plain height
grid and calls back for its off-grid probes, and Plot3D and ComplexPlot3D are its
two callers.

- **Nothing runs away**: the range is `[min, max]` of the heights, whatever the
  growth. `MathieuC` `{0.012, 418.06}`, `Exp[z]` `{0.135, 7.389}`, `z^2` `{0, 8}`.
- **A side runs away** (a spike outside the robust band, a local extreme with a
  jump wider than the band, confirmed by `grid_runaway`): the band is trimmed to
  one band width past the robust band, as before, and then extended over the
  smooth part of the surface (`band_extend_smooth`). Each sample is followed up
  its steepest 8-neighbour to the extreme it climbs to; that extreme is a spike
  when it borders an undefined sample (a pole on a grid point, an overflow), is
  not resolved by the grid (`extreme_resolved`: the rise into it is more than
  three times the rise before it, which the sample nearest a `1/r` pole always
  shows, `(e + 2h)/e` with `e <= h/sqrt 2`, and smooth growth never does), or
  runs away; else it is smooth, and the band reaches the highest sample that
  climbs to a smooth extreme. So the poles are clipped and the rest is kept:
  `Gamma[z]` on `±4 ± 4 I` `{4.5e-6, 6.0}` (its rise to `Γ(4) = 6` at `Re z = 4`;
  the trimmed band alone gave 1.83 and clipped it). This applies to Plot3D too.
- **Past a trimmed band** the heights are held 5% above it (Plot3D's rim), and the
  renderer clips at `PlotRange` (`render3d.c`, `clip3_polygon`), so a pole leaves
  through the top of the box; a cell climbing out of the box is redrawn from
  `4 x 4` sub-cells of real values. No polygon stands inside the box at a false
  height.
- A constant modulus gets a box around its level (`3` -> `{1.5, 4.5}`); an
  explicit `PlotRange` (`All`, a range) is the user's, with the true heights
  (audit ComplexPlot3D#1); `PlotRange -> Automatic` is the default.

**The box.** The Graphics3D carried no `BoxRatios`, so the renderer drew true
proportions: `4 x 4 x 418` is a needle. It now gets `BoxRatios -> {1, 1, 0.4}`,
Plot3D's default, unless the call gives one (`AspectRatio` shapes the image, not
the box, and passes through beside it).

**The legend.** `PlotLegends -> Automatic` attached ComplexPlot's
`$StreamColorBar[-Pi, Pi, "Cyclic"]` and the renderer drew it, but the surface
was coloured by `thermal_rgb` of the phase, so the bar described a different
colouring (and the thermal ramp has a seam at `Arg = ±Pi`). The surface is now
coloured by the `"Cyclic"` ramp of the phase (ComplexPlot's hue without its
lightness), and the bar is its legend; an explicit `ColorFunction` ramp names
its own bar, as in ComplexPlot.

| Case | PlotRange z before | after | max polygon z after | true max `|f|` |
|---|---|---|---|---|
| `MathieuC[3, 1, z]`, `±2 ± 2 I` | `{0, 95.65}` (plateaus) | `{0.012, 418.06}` | 418.06 | 418.06 |
| `Sin[z]`, `±2 ± 2 I` | `{0, 3.40}` | `{0, 3.762}` | 3.762 | 3.762 |
| `Exp[z]`, `±2 ± 2 I` | `{0, 6.05}` | `{0.135, 7.389}` | 7.389 | 7.389 |
| `1/z`, `±2 ± 2 I` | `{0, 1.97}` (plateau) | `{0.354, 2.59}` | 2.70 (clipped) | pole |
| `1/(z^2 + 1)`, `±2 ± 2 I` | `{0, 1.45}` | `{0.124, 2.53}` | 2.65 (clipped) | poles |
| `Gamma[z]`, `±4 ± 4 I` | `{0, 2.74}` | `{4.5e-6, 6.0}` | 6.3 (clipped) | poles |
| `Zeta[z]`, `{-1 - 2 I, 3 + 2 I}` | `{0, 2.13}` | `{0.083, 6.41}` | 6.72 (clipped) | pole |
| `Tan[z]`, `±2 ± 2 I` | `{0, 2.79}` | `{0, 3.80}` | 3.99 (clipped) | poles |
| `z^2`, `±2 ± 2 I` | `{0, 5.80}` | `{0, 8}` | 8 | 8 |
| `3` | `{0, 3}` | `{1.5, 4.5}` | 3 | 3 |
| `Exp[1/z]`, `±1 ± I` | `{0, 7.19}` | `{3.7e-44, 10.35}` | 10.87 (clipped) | essential |

Tests: `tests/test_plot_range_complex.c` (`test_complexplot3d_*`).

### 19.8 Growth and cost (`MathieuC[3, 1, z]`)

`ComplexPlot3D[MathieuC[3, 1, z]]` took ~22 s: the estimate 4 s and `{-10 - 10 I,
10 + 10 I}`, the grid the rest. `MathieuC` grows double-exponentially in `Im z`
(`|f|` ~ `10^8` at `3 + 5 I`, `10^455` at `5 + 7 I`, `10^5201` at `10 + 10 I`), so on
that square the structure -- the zeros on the real axis and the oscillation near
it -- is a speck in a clipped wall.

**Why the estimate was slow.** Not the number of values (2 400, fewer than a typical
body's 7 000) but where they came from. The body compiles (`autocompile_new_z`),
and the compiled machine kernel declines where `|f|` is large; `cz_at` then asked
the interpreter, which computes an overflowing `MathieuC` at arbitrary precision,
10-20 ms a value, for a number the estimator cannot read (it reads machine values
only) -- 246 of them in the `S = 10` grid were 3.15 s of the 4 s. That grid ran the
3 s budget out, so the classification never ran (no feature confirmed), the lone-
feature scale found nothing and the window fell back to `+-10`. Three more costs
showed once that was fixed: Newton's method never met its `1e-13` step test at the
noise floor of the kernel's values and ran all 40 steps (120 values) from every
winding cell; a `40 x 40` grid over `[-10, 10]^2` reads a phase that turns by 270
degrees along a cell edge (where `f` grows) as -90, so cells of an entire function
showed windings of -1 and Newton's method ran from each; and the real zeros were
never found by the grid at all: its nodes sat `0.0023` of a cell off the real axis,
where the phase turns by very nearly `Pi` between two nodes and the sign of the turn
is decided by rounding (the zeros came from NSolve, on one side only).

**The fixes** (`plotrange_complex.c`):

- *The interpreter's useless values* (`cz_at`). An interpreter value that costs more
  than 0.2 ms and is no machine number or exceeds `10^15` is recorded; a *survey* of
  a region (the grids' nodes, the defined-check, the growth transects) does not ask
  the interpreter within 1.5 sampling steps of a recorded point, and records the
  skipped point too -- so the skipped set spreads through the region where the
  kernel declines next to a useless value and stops where the kernel works again.
  The grid evaluates its nodes from the origin outward, so that region is entered
  from inside and skipped alike in every direction (row by row it was entered from
  below, and skipped down to the real axis on one side only). Local evaluations (the
  circles and Newton steps about a feature) always ask: `MathieuC`'s kernel declines
  at a real zero too, at a tiny imaginary part, where the interpreter is cheap and
  right.
- *Newton's method* stops at a step below `1e-8` of the size that no longer halves.
- *Cell windings* are checked on 8 boundary points (16 when they disagree); a cell
  whose readings differ is unresolved and gives 0.
- *The grid nodes* sit `0.12` and `0.23` of a cell off the axes.
- *Cost-aware sizes*: each grid is sized from the measured cost per value so far
  (`CZ_GRID_SECS` = 0.05 s, at least `10 x 10` cells), its Newton refinements run
  nearest the origin first within the same budget (at least 200 values), a body over
  20 us a value gets 32-point circles, and the defined-check over 0.1 ms a value a
  `7 x 7` grid.

**Growth** (`cz_growth_fit`). *Displayable* means `|f|` within `CZ_GROWTH_DECADES =
3` decades (1000-fold) of its level at the features: DiscretePlot's faster-than-
power growth cut (`PD_GROWTH`), and what the periodic windows judged readable already
reach (`Exp[z]` 535 at `2 Pi`, `Sin[z]` and `Cosh[z]` 268). It is one bound for both
plotters: ComplexPlot's lightness `|f|/(1 + |f|)` is white from `|f|` ~ 20, so a
growth to 1000 is a white margin round the structure, not its whole picture; and
ComplexPlot3D's surface runs to the true maximum of `|f|` when nothing runs away
(`plot3d_height_band`, §19.7), so beyond 1000-fold the structure is a flat floor
under a wall (`MathieuC` on `+-10`: the band reached `10^5201`).

- The *level* of `|f|` on a transect is the upper quartile of `log10 |f|` over its
  samples (an undefined value -- an overflow, a skipped value -- counts as above
  every level): not the median, which is 1 across `Exp[Exp[z]]`'s growth (huge where
  `Cos[Im z] > 0`, tiny where it is negative), nor the maximum, which a pole on the
  transect sets.
- The *features' box* is the bounding box of the features the window was chosen
  from, padded by half their median spacing (at least `H/8`; `c +- H/4` with none).
  Its *level* `L0` is read along the two lines through the centre across the box:
  the larger of those that are calm (largest value within 3 decades of their median),
  the lower if neither is. The box itself is not read: `MathieuC`'s zeros on the
  imaginary axis (`+-1.49 I`, `+-2.04 I`, `+-2.39 I`, ...) put its corners at
  `10^3.5`. A line can be the growth itself (`Erf`'s imaginary axis); and the larger
  calm line, because `Sin[z]/z` decays along the real axis (`10^-0.9`) and that level
  would cut off its zeros at `+-3 Pi`.
- The *features that must stay* are the members of a finite set found whole, and
  -- whatever set they belong to -- the features nearest the centre: those within
  one typical spacing beyond the nearest one (`MathieuC`'s real zeros `+-1.207` and
  its zeros `+-1.49 I`). Representatives of an infinite or partial set farther out
  may be cut.
- Each *side* is read outward from the box of the features that must stay, on
  transects across the box of the nearest features, padded by half their spacing
  (`MathieuC` grows in `Im z`, not along the real axis; `Exp[Exp[z]]` toward `+Re z`
  only; a periodic `f`'s box spans a whole period along it): the end and the middle
  first (a side within the bound there is not cut), then 12 transects and 6
  bisections to where the level passes `L0 + 3`. A side whose first transect is
  already past the bound cannot be cut outside what must stay; it waits a round
  for the other axis to be cut. Each round reads every side across the cuts of
  the round before, so the order of the sides does not matter. The cut is made only
  when the growth is faster than any power: the rise over the outer half of the
  distance at least 1.5 times that over the quarter before (`r^k` rises by
  `k log10 2` over both, an exponential twice as much over the outer half).
- The *square* is then the largest inside the cut sides, moved as little as
  possible (the moved side on a nice step), never smaller than what must stay nor
  than the features' spacing; exact period multiples survive on the period's axis
  when the half-width is kept (`Exp[Exp[z]]`: `{-10.57 - 6.28 I, 2 + 6.28 I}`).
- A growth along the diagonals is seen on the square's own *boundary* (the level of
  its four edges): while that passes the bound, faster than any power, the square
  shrinks about its centre (bisected), with the same floor (`AiryBi[z]`, which grows
  in the sectors `|Arg z| < Pi/3`: `{-5.5 - 5 I, 4.5 + 5 I}`).

**With an accurate kernel (v0.7742).** The first version of this rule read every
side across the whole features' box, started each at the features that must stay
(then only the whole finite sets), and applied the sides one after another, each
across the cuts of the ones before. When `MathieuC`'s machine kernel began to answer
throughout the growth region (it had declined there, so those values were
undefined), its sides toward `+-Re z` started on the imaginary axis, which is calm
(`|f|` = 1.03, 1.13, 0.20, 0.12 at `y` = 0 .. 3) while `|f|` is `10^3` a little off
it, were cut at `+-0.07`, and the sides toward `+-I Infinity`, then read across that
sliver, along the calm axis: `{-0.2 - 0.02 I, 0.2 + 0.38 I}`, missing the real zeros
`+-1.207`; `MathieuS[2, 1, z]` `{-0.03 + 0.29 I, 0.03 + 0.35 I}`. Nothing false had
been found -- the features were right -- the cut closed in on the centre. The three
guards above (the nearest features always stay, the transects cross their box only,
rounds independent of order) and the floor at the features' spacing make the window
the same with either kernel; the boundary check then catches the diagonal growth the
narrower transects no longer see.

The lone-feature and no-feature windows are not read: they end where `|f|` leaves
`[1/2, 2]` (twice that with none), well inside the bound.

On main v0.7742 (accurate Mathieu kernel; before: without this change):

| `f` | window before | after | max `log10 |f|` before -> after | estimate ms before -> after | plot 3D / 2D ms before -> after |
|---|---|---|---|---|---|
| `MathieuC[3, 1, z]` | `+-8` | `+-2.2` | 1292 -> 3.3 | 1310-1370 -> 390-405 | 9221 / 3456 -> 778 / 1150 |
| `MathieuS[2, 1, z]` | `+-4` | `+-2.4` | 22.3 -> 3.8 | 1180-1240 -> 466-497 | 1610 / 3057 -> 767 / 1359 |
| `Exp[Exp[z]]` | `+-2 Pi` | `{-10.57 - 2 Pi I, 2 + 2 Pi I}` | 232.6 -> 3.2 | 6-9 -> 7 | 1139 / 642 -> 276 / 638 |
| `BesselJ[0, z]` | `{-17 - 15 I, 14 + 16 I}` | `{-12 - 10 I, 8 + 10 I}` | 6.0 -> 3.4 | 6-8 -> 8 | 230 / 627 -> 277 / 593 |
| `Sin[z]/z` | `+-18` | `+-11` | 6.3 -> 3.4 | 1 -> 2 | |
| `Erf[z]` | `+-6.5` | `+-3` | 17.3 -> 3.2 | | |
| `AiryBi[z]` | `{-7 - 6.5 I, 6.5 + 7 I}` | `{-5.5 - 5 I, 4.5 + 5 I}` | 7.5 -> 4.5 | | |
| `Zeta[z]` | `{-9 - 5.5 I, 2 + 5.5 I}` | same | 1.0 | 1750-2310 -> 620-650 | (grid interpreted: ~38 s / ~147 s, unchanged) |
| `Exp[z]`, `Sin[z]`, `Cosh[z]`, `Tan[z]`, `Gamma[z]`, `Exp[z^2]`, `1/(z^2 + 1)`, `Log[z]`, `Sqrt[z]`, `z^5 - 1`, `AiryAi[z]`, `3` | unchanged | unchanged | <= 2.8 | 1-16 -> 3-13 | ~0.2 / 0.4 s |

On the older kernel (v0.7715, which declined in the growth) the estimate was 4 s
and `+-10` for both `MathieuC` and `MathieuS`, now `+-2.2` in 0.35 s / 0.5 s.
`MathieuC`'s estimate (~24 000 values) is now the kernel's 15-40 us a value in the
growth band, and the 60 genuine zeros of `MathieuC` in `[-10, 10]^2` it classifies;
`Zeta`'s plot grid is interpreted throughout: neither is the window's choice. The
cost of the last estimate is `plot_estimate_complex_cost` (values, interpreted,
wasted: interpreter values that gave no machine number), which the tests bound
instead of the time.

### 19.9 Open issues

- The lightness is absolute (`L = |f|/(1 + |f|)`), so a window chosen for its
  features is black where `|f|` is tiny everywhere (`z^2 - 10^-6`: the two zeros at
  `+-10^-3` in a window `+-0.002` where `|f| <= 10^-5`). A scale-free shading
  (log-modulus contours) in ComplexPlot would remove the conflict.
- Zeros Solve does not give and the grids do not reach stay unseen (`Zeta`'s
  nontrivial zeros, the far branches of `E^z == z`); a zero set known to be infinite
  only from the grid is reported as finite.
- A branch point masked by a pole of larger modulus (`Gamma[z] + Log[z]` at 0) is
  reported as the pole alone: the jump of the logarithm is too small beside `1/z`
  for the discontinuity test.
- The cut tracer joins the four crossings of a cell by the shorter pairing, so two
  cuts crossing at a critical point of `u` (`Sqrt[z^2 - 1]` at 0) come out as two
  L-shaped polylines; the set of points is right.
- Doubly periodic (elliptic) functions are not read as periodic: no head in the
  structural walk makes one.
- `Exp[10^6 z]`: the period check overflows at the probe points and the window
  falls back to `+-10`.

## 20. The 3-D plots: ContourPlot3D, RegionPlot3D, ParametricPlot3D

Three more estimators and the iterator-less forms of their plots. Code:
`src/graphics/plotrange_3d.c`; tests: `tests/test_plot_range_3d.c`. The 2-D
machinery is generalised rather than copied: the scope holds up to three
variables (`PR_MAX_VARS`), `pr_read_solutions`, `pr_value_at`, `pr_call_vars`
and the rewrite take a third; the curve helpers `pc_collect_equations`,
`pc_collect_boundaries`, `pc_indicator`, `pc_tidy`, `pp_is_curve` are shared
from `plotrange_curves.c`; the window selection (`pr_select`), the safeguards
(`pr_sane`), the Solve/NSolve budgets and the quiet, budgeted, overflow-contained
evaluation are the existing ones.

| Call | Result |
|---|---|
| `ContourPlot3D`EstimatePlotRange[f \| lhs == rhs \| {...}, x, y, z]` / `[f]` | `{{xmin, xmax}, {ymin, ymax}, {zmin, zmax}}` |
| `RegionPlot3D`EstimatePlotRange[pred, x, y, z]` / `[pred]` | the same |
| `ParametricPlot3D`EstimatePlotRange[{x, y, z}, t]` / `[{x, y, z}]` | `{tmin, tmax}`; `[{x, y, z}, u, v]` (or two free variables): `{{umin, umax}, {vmin, vmax}}` |

### 20.1 The rewrite

Three kinds join `PrPlotKind`: `PR_KIND_CONTOUR3D` and `PR_KIND_REGION3D` (three
iterators) and `PR_KIND_PARAMETRIC3D` (one, or two for a surface, explicitly or by
the number of free variables, exactly as ParametricPlot). `builtin_contourplot3d`,
`builtin_regionplot3d` and `builtin_parametricplot3d` plot the rewritten call when
`plot_auto_range_form` accepts theirs; the explicit-iterator forms are untouched.
The arity minimum of ContourPlot3D, RegionPlot3D and ParametricPlot3D is 1. A body
without three (one, two) free variables is `<Head>::novar` and stays unevaluated.

### 20.2 Implicit surfaces (ContourPlot3D equations, RegionPlot3D boundaries)

For each surface `h == 0` (`ps_open`), tagged points -- the 3-D analogue of §14.3:

| Tag | Source |
|---|---|
| `XEXT` / `YEXT` / `ZEXT` | `Solve` (NSolve on `|x|, |y|, |z| < 100` when it declines) of `{h, h_y, h_z}` etc.: the points where the normal is along an axis, the extremes of that coordinate; skipped when a partial vanishes identically (the cylinder along `z`: the "extreme" is a line, NSolve would invent a point on it) |
| `SING` | among those, the points where the gradient is negligible beside its size `1e-3` away (cone vertices, crossings of sheets) |
| `NEAR` | `{h, y h_z - z h_y, z h_x - x h_z, x h_y - y h_x}`: the gradient parallel to the position, the points nearest (farthest from) the origin (the vertices `(1, 1, 1)` ... of `x y z == 1`); skipped when that holds identically (a sphere about the origin) |
| `AXIS` | the zeros of `h(x, 0, 0)`, `h(0, y, 0)`, `h(0, 0, z)` (`pr_solve_1d`) |
| `GRID` | on grids `[-S, S]^3`, `S = 1, 10, 100` (25^3 nodes), every sign change along a grid edge, placed by interpolation (dropped when `|h|` at the edge's midpoint exceeds both ends: a pole); the finest grid whose crossings stay clear of its faces holds the surface, and its six extreme crossings, bisected, are features. Periodic axes span two periods and their faces do not count. A surface that reaches the faces of a grid and is held by none is **unbounded** -- not only at `S = 100`: `1/x + 1/y + 1/z == 1` hugs the coordinate planes between the nodes of the widest grid |
| `INTER` | for two surfaces, `Solve` of `{h_1, h_2, (grad h_1 x grad h_2)_k}`: the extremes of their intersection curve along each axis |

**Asymptotic cone** (`ps_cone`). An unbounded surface is shown until it has come
close to its asymptotic cone, the 3-D analogue of §14.3's asymptotes. The surface
is traced on the sphere of radius `rho` (a 48 x 96 grid in the polar and azimuthal
angles, every crossing of the numerator of `Together[h]` bisected in the angles);
the distance of the trace from the surface at `R = 10^6`, which stands for the
cone, is read to first order as `|h(R q)| / (R |grad h(R q)|)` at each scaled
trace point `q`, and `d(rho)` is `rho` times the largest. The surface approaches a
cone through the origin when `d` falls toward 0 over `rho = 10^2, 10^3, 10^4`
(each at most 0.7 of the last). The window then grows to the innermost `rho <= 100`
from which on `d(rho) <= 0.1 rho`, 5% of the window's width `2 rho`, as a branch in
§14.3 is followed until it stays within 5% of its line.

Three choices were measured and dropped:

- **A cube's faces as the trace.** A cone meets a cube along its edges
  (`x^2 + y^2 == z^2` touches the face `x = rho` only at its edge), where the
  trace degenerates to points; the one-sheet hyperboloid read as having no cone.
- **Linear interpolation of the crossings.** The cylinder's trace is a circle of
  angular radius `1/rho` about the poles, far inside a grid step; interpolated
  it was placed at a fifth of that, and the cylinder read as approaching the
  `z` axis.
- **A Hausdorff distance between the traces at `rho` and `10^6`.** Both are
  samplings on the same grid lines, and where the curve runs along a grid line
  one trace has points the other lacks: a floor of half a step (`x y z == 1`: `d`
  rose from 6 to 600). The first-order distance to the far surface itself has no
  floor.

`d` falls for the hyperboloids (`~1/rho`) and `x y z == 1` (`~rho^(-1/2)`); it is
constant for a cylinder and for a plane off the origin, and grows for a paraboloid,
so none of those is extended (a plane's "asymptote" is itself, offset: §20.7). A
cone through the origin is its own cone (`d = 0`) and is not extended either.

**Window** (`p3_window`). Per axis, the points' coordinates go through
`pr_select`; the hull gets 10% when every surface is bounded, else 25%. An axis
whose features share one coordinate (the waist `z = 0` of the hyperboloid), or
has none (the cylinder along `z`), takes the widest other axis's width, centred on
that coordinate. A **lone feature point** (every axis at one coordinate) takes
eight radii of the larger principal curvature there (`ps_curvature`: the Hessian
restricted to the tangent plane over `|grad h|`; the paraboloid's vertex: radius
`1/2`, half-width 4), or 2 at a singular point, as §14.3's single point. An
unbounded picture is made a cube (each axis keeps its centre), extended to its
cones, cubed again, and then **trimmed to the extent** of the surfaces inside it
(a 25^3 grid; an axis is shrunk to the crossings' extent plus 5% of the box when
that is under 90% of it): the paraboloid `z == x^2 + y^2` occupies only `z >= 0`
of its cube `{-4, 4}^3`, and its disc of radius 2 at `z = 4`, so the box becomes
`{{-2.4, 2.4}, {-2.4, 2.4}, {-0.4, 4}}`. Ends are rounded to a nice step and tidied
(`pc_tidy`).

**RegionPlot3D.** Every comparison gives a boundary surface; its features are kept
only on the region's boundary (inside and outside points on a small sphere: the
six axis directions, the eight diagonals, then 114 Fibonacci directions, so that a
wide region decides in a few probes and a sharp corner is still seen), with the
extremes of the boundaries' intersection curves and the region on the grids (the
bounding box of the inside nodes of the finest grid that holds it, each extreme
bisected to the boundary). **Bounded**: no point of the region on the spheres of
radius `10^4, 10^5, 10^6` (2000 Fibonacci points each). A bounded region is shown
whole with a 10% margin, whatever its boundaries do beyond it; outside a bounded
boundary 50% (`x^2 + y^2 + z^2 > 1` -> `{-2, 2}^3`); otherwise 25%, a cube, and
the cones of the boundaries.

### 20.3 ContourPlot3D of a function

ContourPlot3D draws three level surfaces `f = c`, spaced over the range of `f` in
the box. What the reader needs to see is where those surfaces are born, vanish and
change shape -- the critical points of `f` -- and the features of `f` that bend
them: zero, singular and jump sets, domain boundaries, periods. Each of the three
coordinate **sections** through the origin (through 1 when the section degenerates:
`x y z` along `z = 0` is 0) is a function of two variables whose window the 2-D
estimator already gives (`Plot3D`EstimatePlotRange`: its critical points, zero,
singular and jump curves, domain, periods, sections, grids); each axis takes the
hull of its two sections' windows. The 3-D critical points (`Solve` on the gradient,
NSolve on the box) and the bounding points of the zero surface then join: an axis
that does not yet contain them grows to them with 10% of their spread. A periodic
axis keeps two periods `{-P, P}`; an axis `f` does not mention takes the widest
other's width. A list of functions gives the hull.

### 20.4 ParametricPlot3D

- **Space curves** are ParametricPlot's curve estimator (§14.4) read over three
  components: `pp_curvature` is `|r' x r''| / |r'|^3` and `pp_scale` measures 3-D
  distances (plane curves keep their exact 2-D arithmetic), the closing period is
  read over all three components (the trefoil `{0, 2 Pi}`, Viviani's curve
  `{1 + Cos[t], Sin[t], 2 Sin[t/2]}` `{0, 4 Pi}`), and a quasi-periodic one gets two
  periods of its slowest component.
- **Helix** (`pp_translation_period`): when the curve repeats only up to a
  translation, `r(t + T) = r(t) + shift` with `shift != 0`, it is drawn for two such
  turns, `{0, 2 T}`. `T` is the common period of the periodic components, checked
  (with its divisors `T/k`, `k <= 24`) by the differences `r(t + T) - r(t)` being
  one constant vector at nine scattered `t`: `{Cos[t], Sin[t], t/5}` and
  `{Cos[t], Sin[t], t + Sin[3 t]/5}` -> `{0, 4 Pi}`, `{Cos[2 t], Sin[2 t], t}` ->
  `{0, 2 Pi}`. Only for space curves: the plane cycloid would change from its
  three arches (`{-10, 10}`, §14.7).
- **Asymptotes** of a space curve: each coordinate projection's asymptote (§15.3,
  `pr_curve_asymptote`), each end going as far as the furthest projection asks.
- **Surfaces** are §15.6's region parametrisation over three components: the Plot3D
  window of each component, unioned, then each point covered once. `pp_region_once`
  gains two cases, both from the half-turn symmetry `(u + T/2, -v) ~ (u, v)`: a
  *periodic* `v` needs only half its period (the sphere
  `{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}` -> `{{0, 2 Pi}, {0, Pi}}`; before, both
  periods covered it twice); a non-periodic `v` straddling 0 is radial (`v >= 0`,
  as in §15.6) only when `v = 0` is a single point (a centre: the disk, the
  paraboloid `{r Cos[t], r Sin[t], r^2}`), otherwise (the Moebius strip, whose
  `v = 0` is its centre circle) `v` keeps both signs and `u` is halved
  (`{(1 + v Cos[u/2]) Cos[u], ...}` -> `u` in `{0, 2 Pi}`). The torus has no such
  symmetry: one period in each angle. The double cone `{r Cos[t], r Sin[t], r}` has
  none either (`-r` is the other nappe) and keeps `r` in `{-10, 10}`.

### 20.5 Routines

| Routine | Built on |
|---|---|
| `ContourPlot3D`EstimatePlotRange`SingularPoints` | the `SING` points and `Solve[{h, h_x, h_y, h_z}]`, both checked by the gradient test |
| `ContourPlot3D`EstimatePlotRange`SurfaceExtremes` | the `XEXT`/`YEXT`/`ZEXT` points, classified by the surface's local graph `x_k = c + q(others)`, `q = -(Hessian block)/(2 h_k)`: definite -> `Min`/`Max`, indefinite or singular -> dropped (the hyperboloid's waist) |
| `ContourPlot3D`EstimatePlotRange`CriticalPoints` | the gradient's zeros (as in §20.3), classified by Sylvester's criterion on the Hessian: `Minima`, `Maxima`, `Saddles`, `Degenerate` |
| `ContourPlot3D`EstimatePlotRange`AsymptoticCone` | `ps_cone`: `<\|"Bounded", "Cone", "Radius"\|>` |
| `RegionPlot3D`EstimatePlotRange`Bounded` | the sphere test of §20.2 |
| `ParametricPlot3D`EstimatePlotRange`TranslationPeriod` | `pp_translation_period`: `<\|"Period" -> T, "Shift" -> {dx, dy, dz}\|>` or `None` |
| `ParametricPlot3D`EstimatePlotRange`CoveringPeriods` | the periodic parameters' extents after `pp_region_once` (`{2 Pi, Pi}` for the sphere) |

Not duplicated: the closing period, cusps and self-intersections of a space curve
are ParametricPlot's routines, which read a List of components
(`ParametricPlot`EstimatePlotRange`ClosingPeriod[{Cos[t], Sin[t], Sin[2 t]}]` is
`2 Pi`); a function's sections are Plot3D's.

### 20.6 Reference cases (rendered and judged by eye)

No OpenGL context was available to `Export` in the session (`Export::nogl`; the GL
probe crashes), so every case was rendered from the plotter's own `Graphics3D`: its
polygons and lines written out and drawn by gnuplot (`pm3d depthorder`, lit), in the
estimated box. Times are single estimates with four builds running on the machine.

| Case | Window | ms | Verdict |
|---|---|---|---|
| `ContourPlot3D[x^2 + y^2 + z^2 == 1]` | `{-1.2, 1.2}^3` | 7 | whole sphere, small margin |
| `ContourPlot3D[x^2/4 + y^2 + z^2/9 == 1]` | `{{-2.4, 2.4}, {-1.2, 1.2}, {-4, 4}}` | 7 | axes independent |
| `ContourPlot3D[(Sqrt[x^2 + y^2] - 2)^2 + z^2 == 1]` | `{{-4, 4}, {-4, 4}, {-1.2, 1.2}}` | 197 | torus whole, hole visible |
| `ContourPlot3D[x^2 + y^2 - z^2 == 1]` | `{-2.8, 2.8}^3` | 37 | waist and flare toward the cone |
| `ContourPlot3D[z^2 - x^2 - y^2 == 1]` | `{-2.8, 2.8}^3` | 33 | both sheets, their vertices and flare |
| `ContourPlot3D[x y z == 1]` | `{-4, 4}^3` | 38 | four sheets, each seen hugging its planes (2-D `x y == 1`: `{-4, 4}^2`) |
| `ContourPlot3D[z == x^2 + y^2]` | `{{-2.4, 2.4}, {-2.4, 2.4}, {-0.4, 4}}` | 14 | bowl filling the box |
| `ContourPlot3D[z == x y]` | `{-8, 8}^3` | 11 | saddle and its hyperbolic cuts; roomy (eight radii at curvature 1) |
| `ContourPlot3D[x + y + z == 1]` | `{-0.3, 1.3}^3` | 7 | the triangle through the three axis crossings |
| `ContourPlot3D[x^2 + y^2 == z^2]` | `{-2, 2}^3` | 14 | double cone, vertex at the centre |
| `ContourPlot3D[x^2 + y^2 == 1, x, y, z]` | `{{-1.2, 1.2}, {-1.2, 1.2}, {-1.5, 1.5}}` | 8 | cylinder, a height of its own scale |
| `ContourPlot3D[{x^2 + y^2 + z^2 == 4, z == x^2}]` | `{{-2.4, 2.4}, {-3, 3}, {-3, 3}}` | 23 | sphere whole, the parabolic cylinder through it |
| `ContourPlot3D[x^4 + y^4 + z^4 - 2 (x^2 + y^2 + z^2)]` | `{-3.5, 3.5}^3` | 214 | level surfaces around the 27 critical points |
| `ContourPlot3D[x Exp[-x^2 - y^2 - z^2]]` | `{{-2.6, 2.6}, {-1.5, 1.5}, {-1.5, 1.5}}` | 200 | the two lobes and the zero plane |
| `ContourPlot3D[Sin[x] Sin[y] Sin[z]]` | `{-2 Pi, 2 Pi}^3` | 382 | two periods each way |
| `ContourPlot3D[(x - 3)^2 + (y - 3)^2 + (z - 3)^2]` | `{-7, 13}^3` | 20 | nested spheres about the minimum (the 2-D paraboloid's `{-10, 10}` shifted) |
| `RegionPlot3D[x^2 + y^2 + z^2 < 1]` | `{-1.2, 1.2}^3` | 7 | ball, small margin |
| `RegionPlot3D[z > x^2 + y^2 && z < 4]` | `{{-2.4, 2.4}, {-2.4, 2.4}, {-0.4, 4.4}}` | 18 | whole bowl with its lid |
| `RegionPlot3D[0 < x < 1 && 0 < y < 2 && 0 < z < 3]` | `{{-0.1, 1.1}, {-0.2, 2.2}, {-0.4, 3.4}}` | 60 | the box, each axis its own margin |
| `RegionPlot3D[x^2 + y^2 + z^2 > 1]` | `{-2, 2}^3` | 8 | the ball's complement around it |
| `RegionPlot3D[x y z > 1]` | `{-4, 4}^3` | 43 | four unbounded parts |
| `RegionPlot3D[x^2 + y^2 < 1 && x^2 + z^2 < 1]` | `{-1.2, 1.2}^3` | 14 | Steinmetz solid whole |
| `ParametricPlot3D[{Cos[t], Sin[t], t/5}]` | `{0, 4 Pi}` | 3 | two turns of the helix |
| `ParametricPlot3D[{Sin[t] + 2 Sin[2 t], Cos[t] - 2 Cos[2 t], -Sin[3 t]}]` | `{0, 2 Pi}` | 8 | trefoil once |
| `ParametricPlot3D[{1 + Cos[t], Sin[t], 2 Sin[t/2]}]` | `{0, 4 Pi}` | 7 | Viviani's curve closed |
| `ParametricPlot3D[{Cos[t], Sin[t], Cos[Sqrt[2] t]}]` | `{0, 4 Pi}` | 7 | two loops of a curve that never closes |
| `ParametricPlot3D[{t, t^2, t^3}]` | `{-1.1, 1.1}` | 11 | twisted cubic about its flat point |
| `ParametricPlot3D[{t Cos[t], t Sin[t], t}]` | `{-6.5, 6.5}` | 52 | conical spiral, two turns each side |
| `ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}]` | `{{0, 2 Pi}, {0, Pi}}` | 12 | sphere once (one set of meridians) |
| `ParametricPlot3D[{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u], Sin[v]}]` | `{{0, 2 Pi}, {0, 2 Pi}}` | 12 | torus once |
| `ParametricPlot3D[{(1 + v Cos[u/2]) Cos[u], ..., v Sin[u/2]}]` | `{{0, 2 Pi}, {-12, 10}}` | 71 | covered once, but far too wide (open issue 1) |

### 20.7 Open issues

1. A surface parameter with no features of its own gets the 2-D estimator's window
   of the components (`{-10, 10}` for a linear one): the Moebius strip's width
   `v in {-12, 10}` folds through itself, and the graph `{u, v, u^2 - v^2}` has `z` up
   to 100. The parametrisation's own scale (where `r_u x r_v` degenerates, or the
   curvature of the image) would serve better.
2. An asymptote that is offset from the origin (a plane off it, a cylinder's axis,
   the planes `x == 1` ... of `1/x + 1/y + 1/z == 1`) is not followed; only cones
   through the origin are (the 2-D scan of §14.3 follows offset lines).
3. A space curve whose only features are one axis crossing and the vertex of its
   distance gets a narrow window: `{Log[t], Sqrt[t], 1/t}` -> `{0.9, 1.26}`, since the
   domain end and pole at 0 are undefined in the distance and dropped, as for the
   plane `{Sqrt[t], 1/t}`, which its asymptote rescues.
4. A tiny surface (`10^20 (x^2 + y^2 + z^2) == 1`) gets `{-2, 2}^3`: the shared
   per-axis selection collapses coordinates below `1e-9`, as ContourPlot does for
   the circle.
5. The saddle `z == x y` at eight radii of curvature (`{-8, 8}^3`) is roomier than
   the 2-D parabola's `{-4, 4}` at the same rule; a saddle has no "inside" to fill.

## 21. DiscretePlot, RevolutionPlot3D, SphericalPlot3D (v0.7710)

Three more estimators and the iterator-less forms of their plotters. Code:
`src/graphics/plotrange_discrete.c`; the shared machinery (scope, guarded
evaluation, pools, `pr_select`, `pr_widen_1d`, `pr_finalize_1d`, the
ParametricPlot estimator) through `plotrange_internal.h`. Tests:
`tests/test_plot_range_discrete.c`. Reference: `docs/spec/builtins/graphics.md`.

| Call | Result |
|---|---|
| `DiscretePlot`EstimatePlotRange[f \| {f1, ...}, n]` / `[f]` | `{nmin, nmax}` (integers) |
| `RevolutionPlot3D`EstimatePlotRange[f \| {x, z} \| {{f1}, ...}, t]` / `[f]` | `{tmin, tmax}` |
| `SphericalPlot3D`EstimatePlotRange[r, theta, phi]` / `[r]` | `{{0., Pi}, {0., 2 Pi}}`, always |

**Rewrite.** Three kinds join `PrPlotKind` (`PR_KIND_DISCRETE`, `_REVOLUTION`,
`_SPHERICAL`) and `plot_auto_range_rewrite_kind` as in §14.1:
`DiscretePlot[f]`, `DiscretePlot[f, n]`, `RevolutionPlot3D[f]`,
`RevolutionPlot3D[f, t]`, `SphericalPlot3D[r]`, `SphericalPlot3D[r, t]`,
`SphericalPlot3D[r, t, p]` (each with options) become the explicit calls;
DiscretePlot's bounds are written as integers, SphericalPlot3D's as the exact
`0, Pi, 2 Pi`. RevolutionPlot3D keeps its full default turn. The arity minimum
of all three is 1. No free variable is `<Plotter>::novar` and the call stays
unevaluated -- except that a spherical radius of one free variable is read as a
function of the polar angle, and a constant as a sphere (as `PolarPlot[2]` is a
circle, issue #353); three free variables are `SphericalPlot3D::novar`.

### 21.1 DiscretePlot: the sequence at the integers

`f` is read **at the integers only**. Every value is `f` evaluated at the exact
integer (the held body with the variable bound, under `TimeConstrained` 0.05 s
per value, a `$RecursionLimit` overflow contained), never a machine sample of a
continuous reading: `Prime[n]`, `n!`, `Binomial`, `Mod[n, 3]` and `(-1)^n` have
no useful one, and the body is evaluated at each integer as written, because
evaluated once with `n` symbolic `Boole[PrimeQ[n]]` is already 0. A recursive
definition evaluated once at a symbolic `n` overflows; the overflow is contained
there too (`pd_eval_body`), or its sticky unwinding mode would keep every user
rule from firing in the integer evaluations that follow.

**Probes.** Every integer of `[-64, 64]` (read outward from 0, so a spent
budget loses the far ends first), then blocks of six consecutive integers at
`+-2^7 .. +-2^13`. Between consecutive probes a change of definedness, of the
sign of `f`, or of the sign of the forward difference `f(k + 1) - f(k)` is
bisected to the integer. Values are kept as a double, `log|f|` and a sign, so
`n!` at 8192 is read; a value past the machine range is read by `N[Log[Abs]]`.
Equality and zero are relative (`1e-10` of the values plus `1e-13` of the
median `|f|`; a zero exact, or below `1e-12` of its neighbours): a tolerance
relative to the largest value would call every `2^n` below `2^24` zero.

**Domain** (`Domain`): the runs of defined integers, `+-Infinity` for a run
that reaches the outermost probe; a timed-out value is not a domain end.

**Period** (`Period`): the least `p` with `f(k + p) == f(k)` at every dense
integer (at least two repetitions there) and at the ladder points against their
representative; for a longer period, the least integer multiple of the
structural period (Plot's, §4.1) verified at scattered integers (`Sin[Pi n/50]`
-> 100). 1 is a constant; a structural period with no integer multiple is
quasi-periodic (`Sin[n]`: `Missing["QuasiPeriodic", 2 Pi]`). `Sin[Pi n]` is
the constant 0 -- its continuous reading, period 2, never enters.

**Features** (`SignChanges`, `Extrema`): a strict sign change between `k` and
`k + 1` is placed at `k + 1/2`, a zero at `k` (not one inside a run of zeros:
the tails of `Binomial[10, n]` are not sign changes); an extremum needs defined
neighbours on both sides, a plateau counting at both its ends; domain run ends.
Far features come from the probe transitions, and from the **continuous
extension** where the probes are sparse: Plot's pool of `f` (its estimator
candidates) proposes positions beyond the dense range, and each is kept only
when the integers beside it show the feature (`(n - 1500) (n - 1600)`: both
zeros lie between the ladder points 1024 and 2048, which see the same sign).
A kind whose two outermost ladder blocks on a side both hold one continues
without end (the infinite-set convention).

**Growth** (`Growth`), per side, from the largest `|f|` in the blocks at
`2^10 .. 2^13`: settled `(L_(j+1) - L_j)/log 2` is a polynomial of that degree
(near 0: bounded); settled `(L_(j+1) - L_j)/2^j` an exponential of base
`e^rate`; a rate that grows by a constant `c log 2` per doubling is
factorial-type, `log|f| ~ c n log n` (`n!`, `n^n`: order 1).

**Limit** (`Limit`), per side: `Limit` of the evaluated body (when the limit of
`f(x)` exists it is that of `f(n)`) when the ladder values approach it, else
the ladder values settling (Aitken on `f(2^11), f(2^12), f(2^13)`). Either is
believed only when 48 integers scattered through `[2^12, 2^13]` stay within
half the largest deviation over the dense range: `Limit[Boole[PrimeQ[n]]]` of
the evaluated body is 0, and the primes near 6000 are 1 away.

**Window** (`pd_window`):
1. Defined nowhere: `{-10, 10}`. A constant: `{-10, 10}` placed in the domain.
2. Periodic: two periods, `{-p, p}` (from the domain start when it is later).
3. Otherwise the features through `pr_select` (need 6; the wave scale of a
   quasi-periodic `f`), a lone feature ten steps to each side (Plot's
   `c +- |c|/10` zooms for the resolution of doubles, which the integers do not
   need), placed in the domain.
4. Per free side: a growth faster than any power ends where `|f|` has grown
   1000-fold over the features (at least five steps past them) -- the growth
   shows, the values before it stay readable; a converging side extends until
   `f` stays within 5% of the visible deviation from its limit, at most ten
   window widths; an eventually constant tail keeps a margin of one step (10%
   of the hull).
5. Each side ends before the first value that cannot be drawn: past the machine
   range, or over the per-value time (`(n!)!`: `{0, 5}`).
6. Integers, at least 20 steps (the width of `{-10, 10}`) where an end is free.

### 21.2 RevolutionPlot3D: the profile

**Height `f`.** The profile is `{t, f(t)}`: `t` is the radius. A negative `t`
revolves to radius `|t|` with height `f(t)`, a second and different surface
`z = f(-r)` (`t^3` over `{-1, 1}` would draw `z = r^3` and `z = -r^3`), so the
profile does not need a negative radius and gets none while `f` is real at
positive `t`. The window is read from the surface's **axial section**, the even
function `f(|t|)` that a plane through the axis cuts: its features are `f`'s at
`t > 0` (from `f`'s own pool -- `Abs` would hide the zeros and extrema from
`Solve`) mirrored, plus the axis `t = 0` where `f` is defined there; Plot's
selection and widening (on the section's samples) give its window `[-R, R]`,
and the profile is `{0, R}` through `pr_finalize_1d` (domain trim:
`Sqrt[t - 1]` starts at 1). A periodic `f` gets `R` = its period: two periods
across the surface, Plot3D's convention per axis. When `f` is real only at
negative `t` (`Sqrt[-t]`) the plotter's revolution of `|t|` is the only surface
there is: `{-R, 0}` from `f(-|t|)`.

**Curve `{x, z}`.** Here the profile may cross the axis as part of the curve
(the circle that revolves to a sphere), so negative `x` is allowed, as the
plotter allows it. The window is `ParametricPlot`EstimatePlotRange`'s; then,
when the profile is **mirror-symmetric** about a parameter `c`
(`x(c + u) == -x(c - u)`, `z(c + u) == z(c - u)`: its two halves about `c` are
mirror images across the axis and revolve to the same surface), only one half
is kept -- the one at positive radius. `c` is a zero of `x` (the profile meets
the axis there), tested at nine scattered `u`. A closed profile drawn once
(`{0, T}`) keeps the half period between consecutive centres (the sphere
`{Cos[t], Sin[t]}` -> `{-Pi/2, Pi/2}`); an open one the side at positive radius
from the centre, as far as the farther end (`{t, t^2}` -> `{0, 1.4}`). The torus
(`x` never 0) and `{t, t^3}` (not symmetric: `z = +-r^3` are both drawn) keep
their whole interval. A triple `{x, y, z}` is a space curve: ParametricPlot's
interval. Several profiles: the hull.

### 21.3 SphericalPlot3D: nothing to estimate

`r(theta, phi)` is a function on the sphere of directions, and the canonical
ranges `theta` in `[0, Pi]`, `phi` in `[0, 2 Pi]` cover every direction exactly
once. A narrower range leaves out part of the surface; a wider one draws part
of it twice. Neither symmetry nor periodicity helps: a radius of period
`2 Pi/k` in `phi` has `k` distinct lobes around the axis, each needed; a
radius not real in some directions (`Sqrt[Cos[theta]]`) is simply absent there,
which the plotter already does with the canonical ranges (restricting `theta`
would change the sampling density only, not the picture). So
`SphericalPlot3D`EstimatePlotRange` returns the canonical ranges for every body
(the safeguards are trivially met), and exists so that the plotter's
iterator-less form has the same API as the others.

### 21.4 Routines

| Routine | Built on |
|---|---|
| `DiscretePlot`EstimatePlotRange`Domain` | the probes, transitions bisected (`pd_domain`) |
| `DiscretePlot`EstimatePlotRange`SignChanges` | the dense scan, probe transitions, confirmed continuous candidates; `k + 1/2` or `k` |
| `DiscretePlot`EstimatePlotRange`Extrema` | the same scan: `<\|"Maxima" -> ..., "Minima" -> ...\|>` |
| `DiscretePlot`EstimatePlotRange`Period` | `pd_period` |
| `DiscretePlot`EstimatePlotRange`Growth` | `pd_growth` |
| `DiscretePlot`EstimatePlotRange`Limit` | `pd_limit` with the scattered-tail check |
| `RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry` | `rv_mirror_centres` (zeros of `x` via `pr_zeros_set`, nine-point test) |

No routine duplicates an existing one: the continuous Zeros, Extrema, Period and
HorizontalAsymptotes answer a different question (`Sin[Pi n]` has zeros and
extrema in every unit interval of `x` and none as a sequence); the zeros of a
profile's `x` are `Plot`EstimatePlotRange`Zeros`; SphericalPlot3D has no feature
to find.

### 21.5 Reference cases (rendered and judged)

DiscretePlot (exported to PDF, rasterized, inspected):

| Case | Window | ms | Verdict |
|---|---|---|---|
| `Prime[n]` | `{1, 21}` | 16 | starts at the domain, 21 primes |
| `n!` | `{0, 7}` | 43 | growth shows (5040), earlier values at the axis as they must be |
| `1/n` | `{-20, 20}` | 3 | 0 skipped, both approaches to 0 |
| `Binomial[10, n]` | `{-3, 13}` | 24 | the support and a margin of zeros |
| `n^2 - 10` | `{-10, 10}` | 3 | crossings at `+-3.5`, minimum |
| `Mod[n, 3]` | `{-3, 3}` | 1 | two periods |
| `(-1)^n` | `{-2, 2}` | 1 | two periods |
| `Sin[Pi n/6]` | `{-12, 12}` | 3 | two periods of 12 |
| `Sin[Pi n]` | `{-10, 10}` | 2 | the constant 0 (not the continuous period) |
| `Sin[n]` | `{-10, 10}` | 24 | quasi-periodic, three turns of the wave |
| `2^n` | `{-10, 10}` | 4 | growth to 1024, approach to 0 |
| `E^n` | `{-13, 7}` | 4 | cut at 1097; the flat side fills the 20 steps |
| `(1 + 1/n)^n` | `{-23, 21}` | 444 | both approaches to `E` (from above on the left), gap at `-1, 0` |
| `(-1)^n/n` | `{-20, 20}` | 11 | the damped alternation |
| `Fibonacci[n]` | `{-10, 10}` | 188 | alternation for `n < 0`, growth for `n > 0` |
| `(n - 1000)^2 + 5` | `{990, 1010}` | 3 | the far minimum, ten steps each side |
| `Sqrt[n - 1000]` | `{1000, 1020}` | 23 | starts at the far domain end |
| `Boole[PrimeQ[n]]` | `{-10, 10}` | 2 | the primes (and their negatives); no false limit |
| `KroneckerDelta[n]` | `{-2, 2}` | 13 | the spike, one step of margin |
| `(n!)!` | `{0, 5}` | 387 | ends before 720!, which cannot be drawn |
| `Sum[1/k^2, {k, 1, n}]` | `{-1, 19}` | 342 | the approach to `Pi^2/6` |
| `Prime[n] - 1000` | `{1, 253}` | 23 | the far sign change at 168.5 inside, Plot's padding |
| `n (-1)^n` | `{-10, 10}` | 21 | the widening alternation |

RevolutionPlot3D (the surface drawn as a projected wire mesh over the window
and the full turn -- Graphics3D does not export in a session without OpenGL --
and inspected):

| Case | Window | ms | Verdict |
|---|---|---|---|
| `t^2` | `{0, 10}` | 1 | paraboloid, Plot's `x^2` scale |
| `t^3 - 3 t` | `{0, 3.6}` | 2 | the ring trough at `r = 1` and the rise |
| `Exp[-t^2]` | `{0, 2}` | 3 | the whole bump |
| `Cos[t]` | `{0, 2 Pi}` | 0 | peak, trough ring, crest ring |
| `Sqrt[t - 1]` | `{1, 2}` | 3 | the hole of radius 1 and the rise |
| `Log[t]` | `{0, 2}` | 1 | the funnel and the zero ring at `r = 1` |
| `t Exp[-t]` | `{0, 7}` | 2 | the crest ring at `r = 1` and the decay |
| `Sqrt[-t]` | `{-10, 0}` | 2 | real only at negative `t`: revolved `|t|` |
| `{Cos[t], Sin[t]}` | `{-Pi/2, Pi/2}` | 11 | the sphere once |
| `{2 Cos[t], Sin[t]}` | `{-Pi/2, Pi/2}` | 13 | the spheroid once |
| `{2 + Cos[t], Sin[t]}` | `{0, 2 Pi}` | 8 | the torus (no halving) |
| `{t, t^2}` | `{0, 1.4}` | 5 | the paraboloid once |
| `{t, t^3}` | `{-1.3, 1.3}` | 5 | both sheets `z = +-r^3` |
| `{Cosh[t], t}` | `{-2.4, 2.4}` | 124 | the catenoid's waist and flare |

SphericalPlot3D: `1 + Cos[t]^2`, `1 + Sin[3 p] Sin[t]/3`, `Sqrt[Cos[t]]` (the
upper half, where real) and `2` drawn the same way over the canonical ranges:
every surface whole, once; 0 ms.

`leaks --atExit` over the reference calls: 0 leaks, except under an evaluation
that `TimeConstrained` interrupts inside GMP (`(n!)!` at 9 and 10), where
`TimeConstrained[(10!)!, 0.05]` alone leaks the same way (open issue below).

### 21.6 Open issues

- A recursive user definition without a base case at negative `n`
  (`a[n_] := a[n] = a[n - 1] + a[n - 2]` with only `a[0]`, `a[1]`) spends 38 ms
  on every negative probe before `$RecursionLimit`; the budget runs out with
  the domain read to about `+-40`, and the window is `{0, 40}`.
- A value capped by `$RecursionLimit` (a deep but terminating recursion) reads
  as undefined, so the domain ends there (`c[n]` defined by `c[n - 1] + 1`:
  `{{0, 1019}}`); the plotter cannot evaluate past it either.
- `TimeConstrained` interrupting a large GMP computation leaks its buffers
  (pre-existing; seen through the per-value guard of `(n!)!`).
- The rewritten `DiscretePlot[1/n]` draws over a window that contains 0, and
  the plotter itself then reports `Power::infy` there (the estimator is quiet;
  the plotter's sampling is not).
- `RevolutionPlot3D[f(t, p)]` with the angle in the body, and
  `RevolutionPlot3D[f, t, {p, a, b}]`, are not rewritten (one free variable, no
  iterator after it).
