# PolarPlot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolarPlot[r, {theta, tmin, tmax}, opts...]`**

Plots the polar curve r(theta) by converting to Cartesian coordinates {r\*Cos\[theta\], r\*Sin\[theta\]} and sampling adaptively over \[tmin, tmax\]. Returns a Graphics\[...\] object (auto-displayed).

**`PolarPlot[{r1, r2, ...}, {theta, tmin, tmax}, opts...]`**

Multiple polar curves in distinct palette colours.

**`PolarPlot[r], PolarPlot[r, theta] (with or without options)`**

choose the angle range with PolarPlot\`EstimatePlotRange (one closing angle of a closed curve: Cos\[3 theta\] over {0, Pi}). Negative r values are plotted in the opposite direction (standard polar convention). Default AspectRatio -\> 1 (equal axes). Options (same as ParametricPlot): PlotPoints          - initial sample count per curve (default 75) MaxRecursion        - adaptive refinement depth (default 6) MaxPlotPoints       - total point cap (default Infinity) Mesh                - All/True: overlay evaluation dots; None (default) ColorFunction       - f\[t\] or "Rainbow" (sweeps scaled theta) ColorFunctionScaling - True (default): normalise theta to \[0,1\] RegionFunction      - f\[x,y\] mask PlotStyle           - color/style directive(s) PlotLegends         - Automatic / "Expressions" / label list PolarAxes           - option keyword (accepted; polar grid overlay not yet rendered) Standard Graphics options (AspectRatio, Axes, PlotRange, AxesLabel, Frame, GridLines, PlotLabel, Background, ImageSize, Prolog, Epilog) pass through to the Graphics\[...\] result.

## Examples (15)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= PolarPlot[1, {t, 0, 2Pi}]
Out[1]= -Graphics-

In[2]:= PolarPlot[Sin[2t], {t, 0, 2Pi}]
Out[2]= -Graphics-
```

### Options (3)

```mathematica
In[3]:= PolarPlot[{1, 2}, {t, 0, 2Pi}, PlotStyle -> {Blue, Red}]
Out[3]= -Graphics-

In[4]:= PolarPlot[t, {t, 0, 4Pi}, ColorFunction -> "Rainbow"]
Out[4]= -Graphics-

In[5]:= PolarPlot[Sin[2t], {t, 0, 2Pi}, Mesh -> All, PlotLabel -> "Rose"]
Out[5]= -Graphics-
```

### Applications (10)

Constant radius: the unit circle

```mathematica
In[6]:= PolarPlot[1, {t, 0, 2 Pi}]
Out[6]= -Graphics-
```

A rose with four petals

```mathematica
In[7]:= PolarPlot[Sin[2 t], {t, 0, 2 Pi}]
Out[7]= -Graphics-
```

A cardioid

```mathematica
In[8]:= PolarPlot[1 + Cos[t], {t, 0, 2 Pi}]
Out[8]= -Graphics-
```

A spiral, coloured along the angle

```mathematica
In[9]:= PolarPlot[t, {t, 0, 4 Pi}, ColorFunction -> "Rainbow"]
Out[9]= -Graphics-
```

Two curves

```mathematica
In[10]:= PolarPlot[{1, 2}, {t, 0, 2 Pi}, PlotStyle -> {Blue, Red}]
Out[10]= -Graphics-
```

A family of limacons; Evaluate makes the table first

```mathematica
In[11]:= PolarPlot[Evaluate[Table[1 + k Cos[t], {k, 0, 2}]], {t, 0, 2 Pi}]
Out[11]= -Graphics-
```

An ellipse about its focus, with points at equal angles

```mathematica
In[12]:= PolarPlot[1/(1 + 0.6 Cos[t]), {t, 0, 2 Pi}, Mesh -> 11, MeshStyle -> Red]
Out[12]= -Graphics-
```

A margin and a frame

```mathematica
In[13]:= PolarPlot[Cos[5 t], {t, 0, Pi}, PlotRange -> 1.2, Frame -> True]
Out[13]= -Graphics-
```

A half circle of radius 2

```mathematica
In[14]:= AbsoluteOptions[PolarPlot[2, {t, 0, Pi}], PlotRange]
Out[14]= {PlotRange -> {{-2.0, 2.0}, {0.0, 2.0}}}
```

The same curve as ParametricPlot

```mathematica
In[15]:= PolarPlot[1, {t, 0, Pi}][[1]] === ParametricPlot[{Cos[t], Sin[t]}, {t, 0, Pi}, PlotPoints -> 75][[1]]
Out[15]= True
```

## Algorithm

polarplot.c — PolarPlot[r, {theta, tmin, tmax}, opts...]

HoldAll: r and the iterator are unevaluated on entry, exactly like ParametricPlot. The implementation converts the polar body r(theta) into the Cartesian pair {r*Cos[theta], r*Sin[theta]} and delegates to builtin_parametricplot, so all adaptive sampling, option handling, multi-curve paletting, ColorFunction, Mesh, PlotLegends, etc. come for free without duplicating any logic.

## Implementation notes

**Algorithm.** `builtin_polarplot` is a thin `HoldAll` wrapper with no sampling
logic of its own. `make_polar_pair` rewrites the polar body `r` and iterator
variable `theta` into the Cartesian pair `{r Cos[theta], r Sin[theta]}`; a
`List` body `{r1, r2, ...}` maps each `ri` to its own pair, producing a
`List`-of-`List`s so `ParametricPlot`'s multi-curve detection fires. It then
synthesises a `ParametricPlot[param_body, iter, opts..., PlotPoints -> 75]` call
and delegates to `builtin_parametricplot`, freeing the synthetic call afterward.
All adaptive sampling, `ColorFunction`, `Mesh`, `PlotLegends` and option handling
therefore come from `ParametricPlot`; negative `r` falls out naturally from the
`r Cos`/`r Sin` rewrite (the point reflects through the origin). `PolarPlot`
injects `PlotPoints -> 75` only when the caller has not already passed
`PlotPoints` — more initial seeds than `ParametricPlot`'s 50 because a polar
curve spans a full `2 Pi` and tight petals otherwise render angular. The result
is the `Graphics[prims, opts...]` object `ParametricPlot` returns.

**Data structures.** None beyond the synthesised `ParametricPlot[...]` `Expr`
tree handed to the delegate; all sample buffers belong to `ParametricPlot`.

**Complexity / limits.** Same cost profile as `ParametricPlot`'s curve form with
`PlotPoints = 75`, `MaxRecursion = 6`, default
`AspectRatio -> Automatic`, `PlotStyle`
colour `RGBColor[0.2, 0.4, 0.8]`, all inherited. The `PolarAxes` option is
accepted but its polar grid overlay is not yet rendered (see
[`PolarAxes`](PolarAxes.md)).

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [ParametricPlot](../../graphics/ParametricPlot/)

- Source: [`src/graphics/polarplot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/polarplot.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `AspectRatio` | `Automatic` | height divided by width: `Automatic` keeps equal units on both axes, `Full` fills the picture, or a positive number |
| `Axes` | `True` | `True` or `False` |
| `ColorFunction` | `Automatic` | a function of x, y and the parameter that returns a colour, or a ramp name: `"Viridis"`, `"Magma"`, `"Plasma"`, `"Inferno"`, `"Cividis"`, `"Haze"`, `"Jet"`, `"Cyclic"`, `"Rainbow"`, `"Temperature"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"BlueGreenYellow"`. A ramp follows the parameter |
| `ColorFunctionScaling` | `True` | `True` passes values scaled to 0 to 1 to the colour function, `False` passes the actual values |
| `MaxPlotPoints` | `Infinity` | largest number of samples, a positive integer or `Infinity` |
| `MaxRecursion` | `6` | how often an interval may be halved where the curve bends: an integer from 0 to 15, or `Automatic` |
| `Mesh` | `None` | points on the curve: `None`, `Automatic` (none), `All`, `Full`, a number or angles `{{t1, t2, ...}}` |
| `MeshStyle` | `Automatic` | style of the mesh points: a colour or `Directive`; `Automatic` uses the colour of the curve |
| `PlotLegends` | `None` | `Automatic` or `"Expressions"` for the plotted expressions, or a list of labels |
| `PlotPoints` | `75` | number of first samples, an integer of at least 2 |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number `s`, `{ymin, ymax}` or `{{xmin, xmax}, {ymin, ymax}}`; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour or `Directive`, or a list with one entry for each curve, used in turn |
| `PolarAxes` | `False` | accepted; the polar grid is not drawn |
| `RegionFunction` | `None` | a test `f[x, y, t]` or `f[x, y]`; only points where it gives `True` are drawn |

Any other option is passed to the resulting [`Graphics`](Graphics.md), for example `Frame`, `PlotLabel` or
`ImageSize`.

### Notes

`PolarPlot[r, {t, tmin, tmax}]` draws the curve at distance `r` from the origin in the direction of the angle `t`,
in radians, measured from the positive x axis. A negative `r` puts the point on the opposite side, which
is why `Sin[2 t]` has four petals.

It rewrites the radius as the point `{r Cos[t], r Sin[t]}` and calls `ParametricPlot`, so sampling and options are
the same, with more first samples. Both axes have the same unit, so circles look round.
