# Plot range estimation: `Plot`EstimatePlotRange` and `Plot3D`EstimatePlotRange`

Status: design, 2026-12-31. Implementation in `src/graphics/plotrange.c`.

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
401 points on `[-S, S]` for `S = 1, 10, 100`. Between consecutive samples:

- a defined/undefined transition is bisected to a domain endpoint;
- a strict sign change of `f`, `f1` or `f2` (or an exact zero sample) is bisected
  to a zero / critical point / inflection — across a pole the bisection converges
  to the pole, which is a feature either way;
- (uniform grids) a jump: `|Δf|` more than 20 times both neighbouring `|Δf|`,
  bisected by keeping the half with the larger difference; kept only if the
  difference does not shrink below a quarter of its initial value (a steep smooth
  step shrinks, a jump or a pole does not).

Bisection stops at a relative width of `1e-9` of the grid scale or 50 steps. The
stage stops at the global budget (§5); at most 4096 features.

### 4.4 Window selection

Features are sorted.

1. **Unbounded features.** If the symbolic stage found a family, or the numeric
   stage found at least 3 features in each of the two outermost populated decades
   `|x| ∈ [10^d, 10^(d+1))` with `d >= 3` on a side (`x Sin[x]`, `Sin[x] + Sin[Sqrt[2] x]`,
   `Sin[Sqrt[x]]`), there are infinitely many features: the window is the smallest
   symmetric `[-S, S]`, `S` on the 1-2-5 ladder from `1e-6` to `1e4`, holding at
   least 12 features (at least `S = 10^-6`, at most the default `10`).
2. **Far outliers.** Repeatedly split at the largest gap; if the side with fewer
   features (on a tie: none) is separated by a gap more than 20 times the width of
   the other side (floored at `1e-6 * max |x|`), drop it. `(x - 10^8)(x^2 - 1)`
   keeps the cluster at `[-1, 1]`.
3. **Hull and padding.** For the hull `[a, b]` of width `W`: pad by `W/2` each
   side. A single point `c` (`W` negligible) gets `[c - h, c + h]` with
   `h = max(10, |c|/10)`.

No features at all: the default `[-10, 10]`.

## 5. Budgets

| Stage | Budget |
|-------|--------|
| each Solve | 0.25 s (`TimeConstrained`) |
| each NSolve | 0.2 s |
| symbolic stage total | 1.2 s |
| numeric stage | until 2.0 s since entry (checked per sample row) |
| Plot3D: gradient Solve/NSolve | 0.5 s / 0.3 s; curve bounding Solves 0.2 s each; sections reuse the 1-D stages with half budgets; total 3 s |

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
   of `gfx_nice_step(W, 20)`; trimmed and periodic ends are kept exact.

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
5. **Grid scan.** On 41 × 41 grids over `[-S, S]^2`, `S = 1, 10, 100`, a cell
   is a feature when `f` changes sign, definedness changes, or a jump appears
   (as in 1-D, along both axes); cells where both `f_x` and `f_y` change sign are
   critical candidates.
6. **Per-axis selection.** The x-coordinates of all features go through §4.4, as
   do the y-coordinates, so anisotropic scales (`Sin[100 x] + y^2`) get
   independent axes. An axis with no localized feature (a valley `x^2` along `y`)
   takes the other axis's window width centred at 0; with neither, `[-10, 10]^2`.
7. **Safeguards** §6 per axis, and the defined fraction on a 41 × 41 grid. Domain
   trim in 2-D: each axis is shrunk to the bounding box of the defined samples
   (expanded by one grid step, clipped to the window).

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
