# Plot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Plot[f, {x, xmin, xmax}, opts...]`**

Adaptively samples f over \[xmin, xmax\], displays the resulting curve in an interactive window, and returns it as a Graphics\[...\] object. A list of functions Plot\[{f1, f2, ...}, {x, xmin, xmax}\] draws each on the same axes in a distinct palette colour. Options: PlotPoints (initial sample count, default 50), MaxRecursion (adaptive refinement depth, default 6), MaxPlotPoints (overall point cap, default Infinity), Mesh (All overlays the evaluation points as dots; default None), PlotRange, PlotRangePadding, AspectRatio, PlotStyle, Axes, AxesLabel, AxesOrigin, AxesStyle, TicksStyle, LabelStyle, Frame, FrameLabel, FrameStyle, FrameTicks, RotateLabel, GridLines, GridLinesStyle, Prolog, Epilog, PlotLabel, Background, ImageSize, ColorFunction (a function, or named ramp: "Rainbow"/"CoolTones"/"WarmTones"/"Greyscale"/"Temperature"), ColorFunctionScaling (default True), Filling (Axis/Bottom/Top/a number), FillingStyle, PlotLegends (Automatic/"Expressions"/an explicit list), RegionFunction, Exclusions. Plot\[f\], Plot\[f, x\] (and with options) choose the range automatically with Plot\`EstimatePlotRange.

## Examples (22)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}]
Out[1]= -Graphics-

In[2]:= Plot[1/x, {x, -2, 2}]
Out[2]= -Graphics-

In[3]:= Plot[Sin[x], {x, a, b}]
Out[3]= Plot[Sin[x], {x, a, b}]

In[4]:= Plot[{Sin[1/x], Cos[1/x]}, {x, -Pi, Pi}]
Out[4]= -Graphics-
```

### Options (4)

```mathematica
In[5]:= Plot[Sin[x] + Sin[7 x], {x, -2, 2}, Mesh -> All]
Out[5]= -Graphics-

In[6]:= Plot[Sin[x], {x, 0, 2 Pi}, GridLines -> Automatic, Epilog -> {Red, Point[{0, 0}]}, AxesOrigin -> {0, 0}]
Out[6]= -Graphics-

In[7]:= Plot[Sin[x], {x, 0, 2 Pi}, ColorFunction -> "Rainbow", Filling -> Axis]
Out[7]= -Graphics-

In[8]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotLegends -> "Expressions"]
Out[8]= -Graphics-
```

### Applications (14)

One function

```mathematica
In[9]:= Plot[Sin[x], {x, 0, 2 Pi}]
Out[9]= -Graphics-
```

Several functions, each in its own colour

```mathematica
In[10]:= Plot[{Sin[x], Cos[x], Sin[2 x]}, {x, 0, 2 Pi}]
Out[10]= -Graphics-
```

The curve breaks at each pole, and the height is limited

```mathematica
In[11]:= Plot[Tan[x], {x, -2 Pi, 2 Pi}]
Out[11]= -Graphics-
```

Evaluate computes the derivative before x gets numbers

```mathematica
In[12]:= Plot[Evaluate[D[Sin[x]^2, x]], {x, 0, 3}]
Out[12]= -Graphics-
```

Styles and labels; the legend is drawn in the plot window and in PDF files

```mathematica
In[13]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {Red, Directive[Blue, Dashed]}, PlotLegends -> {"sin", "cos"}]
Out[13]= -Graphics-
```

Fill between the two curves

```mathematica
In[14]:= Plot[{x, x^2}, {x, 0, 1}, Filling -> {1 -> {2}}]
Out[14]= -Graphics-
```

Fill down to the axis

```mathematica
In[15]:= Plot[x^3 - x, {x, -1.5, 1.5}, Filling -> Axis, FillingStyle -> LightBlue]
Out[15]= -Graphics-
```

Eleven points, equally spaced in x

```mathematica
In[16]:= Plot[Sin[x], {x, 0, 2 Pi}, Mesh -> 11, MeshStyle -> Red]
Out[16]= -Graphics-
```

The full height, coloured along x

```mathematica
In[17]:= Plot[Sin[x]/x, {x, -20, 20}, PlotRange -> All, ColorFunction -> "Rainbow"]
Out[17]= -Graphics-
```

A power is a straight line on logarithmic axes

```mathematica
In[18]:= Plot[x^2, {x, 1, 1000}, ScalingFunctions -> {"Log10", "Log10"}]
Out[18]= -Graphics-
```

Frame, labels and title

```mathematica
In[19]:= Plot[Sin[x], {x, 0, 6}, Frame -> True, FrameLabel -> {"t", "u"}, PlotLabel -> "wave"]
Out[19]= -Graphics-
```

Excluded points cut the curve: three pieces

```mathematica
In[20]:= Length[Cases[Plot[Floor[x], {x, 0, 3}, Exclusions -> {1, 2}], _Line, Infinity]]
Out[20]= 3
```

Without exclusions the jumps are joined

```mathematica
In[21]:= Length[Cases[Plot[Floor[x], {x, 0, 3}, Exclusions -> None], _Line, Infinity]]
Out[21]= 1
```

The part x < 0 has no real value and is left out

```mathematica
In[22]:= Length[Cases[Plot[Sqrt[x], {x, -1, 1}], _Line, Infinity]]
Out[22]= 1
```

## Algorithm

plot.c — Plot[f, {x, xmin, xmax}, opts...].

HoldAll, like Table/Do: f and the iterator spec must not be pre-evaluated (x has no value yet). Splits trailing options into the sampler's own (PlotPoints/MaxRecursion/MaxPlotPoints/Mesh/RegionFunction/ Exclusions/ColorFunction/Filling/..., consumed here) and everything else (PlotRange/AspectRatio/PlotStyle/Axes/.../ImageSize, copied through onto the resulting Graphics[...] unevaluated -- render.c is the single place that interprets those, whether reached via Plot's auto-display or a later Show[]).

## Implementation notes

**Algorithm.** `builtin_plot` is `HoldAll`, so the body `f` and the iterator
`{x, xmin, xmax}` reach it unevaluated. `plot_range_bounds` checks the iterator and turns
its limits into machine numbers through `numericize_bound`, so `2 Pi` or `Sqrt[2]` are valid
limits. Limits in reverse order are accepted; equal limits or limits that are not numbers send
a message (`Plot::plld`, `Plot::plln`) and the call returns `NULL`. `split_options` partitions the trailing `Rule`s into a
`PlotSampleOpts` bundle consumed here and a pass-through array that is each
`evaluate`d once (so `Red` becomes `RGBColor[...]`) and copied onto the result;
a trailing argument that is not a `Rule`, or a known option with a bad value,
makes the whole call decline. A `List` first argument is the multi-curve form.
`build_plot_primitives` shadows the iterator symbol and samples each curve with
`sample_lines`, which: splits the range at `Exclusions`; compiles the body once
with `autocompile_new` (falling back to the interpreter per-point when it
cannot); samples in scaled (`ScalingFunctions`) world space; and feeds each
sub-range to the shared adaptive sampler `plot_sample_adaptive`
(`src/graphics/sampling.c`). That sampler refines **by vertical deviation**: at
each interval midpoint plus the ¼ and ¾ probes it measures the gap to the chord
(clamped into a robust median/MAD display band) and keeps subdividing while
`dev >= FLAT_TOL * yspan` (`FLAT_TOL = 0.0006`) or the chord exceeds
`MAX_CHORD_FRAC = 0.08`, down to `MaxRecursion` levels. Three probes rather than
one defeat periodic aliasing (a `Sin[22 x]` that looks flat on the coarse grid),
and a probe landing in a gap localises a hidden singularity. Non-finite,
complex, or `RegionFunction`-rejected points mark a break, so each contiguous run
of valid points becomes its **own** `Line[...]` — this is how a pole or a
non-real stretch splits the curve instead of bridging it. `ColorFunction` emits
a coloured two-point `Line` per segment; `Filling` emits `Opacity`+`Polygon`
strips; `Mesh` appends the sample `Point`s. The result is an inert
`Graphics[prims, opts..., $PlotResample[...]]`, the last a held metadata node
that lets the renderer re-sample on zoom.

**Data structures.** `PlotSampleOpts` (the full option bundle); `PlotEvalCtx`
(`var`, `body`, `RegionFunction`, the two `ScalingFunctions`, the compiled
`AutoCompiled*`); `PlotPoint {double x, y; bool valid; bool break_before}` from
`sampling.h`; `Range1D` for exclusion sub-ranges. Colours for multi-curve plots
come from `palette_color` — a baked 10-entry `ColorData[97]` table cycled by
`i % 10`. `$PlotResample[var, {bodies}, {opts[10]}]` carries the 10 sampler
parameters so a magnified view re-runs the sampler over the visible band.

**Complexity / limits.** `plot_points` initial evaluations (default **50**) plus
adaptive refinement up to `2^MaxRecursion` (default **6**) extra intervals, ~3–4
evaluations per subdivision, capped by `MaxPlotPoints` (default unbounded).
Default `AspectRatio` is `1/GoldenRatio`, default `PlotStyle` colour
`RGBColor[0.2, 0.4, 0.8]`, `Axes -> True` injected unless `Frame` is given.
Sampling is one-dimensional: `RegionFunction` only rejects points, it does not
clip the curve.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Floor](../../arithmetic/Floor/), [Ceiling](../../arithmetic/Ceiling/), [Round](../../arithmetic/Round/), [IntegerPart](../../arithmetic/IntegerPart/), [FractionalPart](../../arithmetic/FractionalPart/), [UnitStep](../../elementary-functions/UnitStep/), [HeavisideTheta](../../special-functions/HeavisideTheta/)

- Source: [`src/graphics/plot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `AspectRatio` | `1/GoldenRatio` | height divided by width: `Automatic` keeps equal units on both axes, `Full` fills the picture, or a positive number |
| `Axes` | `True` | `True` or `False` |
| `ColorFunction` | `Automatic` | a function of the x and y values that returns a colour, or a ramp name: `"Viridis"`, `"Magma"`, `"Plasma"`, `"Inferno"`, `"Cividis"`, `"Haze"`, `"Jet"`, `"Cyclic"`, `"Rainbow"`, `"Temperature"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"BlueGreenYellow"` |
| `ColorFunctionScaling` | `True` | `True` passes values scaled to 0 to 1 to the colour function, `False` passes the actual values |
| `Exclusions` | `Automatic` | places where the curve is broken: `Automatic` finds jumps and poles, `None` joins everything, or a value, an equation `x == a`, or a list of these |
| `Filling` | `None` | `None`, `Axis`, `Bottom`, `Top`, a height `y`, or rules such as `{1 -> Axis}` or `{1 -> {2}}` for single curves |
| `FillingStyle` | `Automatic` | a colour, `Opacity` or `Directive`; `Automatic` uses the curve colour with opacity 0.3 |
| `Frame` | `False` | `True`, `False`, or `{{left, right}, {bottom, top}}` with `True` or `False` for each side |
| `MaxPlotPoints` | `Infinity` | largest number of samples, a positive integer or `Infinity` |
| `MaxRecursion` | `6` | how often an interval may be halved where the curve bends: an integer from 0 to 15, or `Automatic` |
| `Mesh` | `None` | points on the curve: `None` or `Automatic` for none, `All` for the sample points, `Full` for the first samples, a number `n` of equally spaced points, or a list of x values `{x1, x2, ...}` |
| `MeshStyle` | `Automatic` | style of the mesh points: a colour or `Directive`; `Automatic` uses the colour of the curve |
| `PlotLegends` | `None` | `Automatic` or `"Expressions"` for the plotted expressions, or a list of labels |
| `PlotPoints` | `50` | number of first samples, an integer of at least 2 |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number `s`, `{ymin, ymax}` or `{{xmin, xmax}, {ymin, ymax}}`; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour or `Directive`, or a list with one entry for each curve, used in turn |
| `RegionFunction` | `None` | a test `f[x, y]`; only points where it gives `True` are drawn |
| `ScalingFunctions` | `None` | `"Log"`, `"Log2"`, `"Log10"`, `"Reverse"` or `None` for both axes, or `{sx, sy}` for each |

Any other option is passed to the resulting [`Graphics`](Graphics.md), for example `AxesLabel`, `FrameLabel`,
`PlotLabel`, `GridLines`, `ImageSize` or `Epilog`.

### Notes

`Plot[f, {x, xmin, xmax}]` draws `f` for real `x`. `Plot` holds its first argument and evaluates it for each
number, so wrap a function that must be computed first, such as a derivative or a `Table` of curves, in
`Evaluate`.

The curve is sampled at `PlotPoints` places and refined where it bends. Where `f` is not a real number, and
at jumps and poles, the curve is broken into separate lines. A narrow spike between two samples can be missed:
raise `PlotPoints` to find it. In the plot window, zooming samples the visible part again.

Several functions take the colours of a fixed palette of ten. The result is a `Graphics` object, so `Show`
can combine it with other plots and drawings.
