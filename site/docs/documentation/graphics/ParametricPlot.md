# ParametricPlot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ParametricPlot[{fx, fy}, {t, tmin, tmax}, opts...]`**

Adaptively samples the parametric curve (fx(t), fy(t)) over \[tmin, tmax\] and returns a Graphics\[...\] object (auto-displayed). The body may be any expression that evaluates to a 2-element {x,y} list (not just a literal {fx,fy}). Multiple curves: ParametricPlot\[{{fx1,fy1}, ...}, {t,...}\]. Two-iterator (filled region) form: ParametricPlot\[body, {t,...}, {r,...}\] samples a PlotPoints x PlotPoints grid and emits Polygon\[\] quads. Default AspectRatio -\> 1 (both axes equally important). Options: PlotPoints (default 50 for curves, 75 for the two-iterator region form), MaxRecursion (default 6), MaxPlotPoints, Mesh (All: dots for curves, grid lines for regions; n: n points equally spaced in t along a curve), PlotLegends (Automatic/"Expressions"/{labels...}: draws a legend), ColorFunction ("Rainbow", or f\[x, y, t\] for a curve / f\[t, r\] for a region, each argument scaled to \[0, 1\]), ColorFunctionScaling (default True), RegionFunction (f\[x,y\] mask), PlotStyle, AspectRatio, Axes, PlotRange, PlotRangePadding, AxesLabel, AxesOrigin, Frame, FrameLabel, GridLines, Prolog, Epilog, PlotLabel, Background, ImageSize (all passed through to Graphics). ParametricPlot\[{fx, fy}\], ParametricPlot\[{fx, fy}, t\] and ParametricPlot\[{fx, fy}, u, v\] (with or without options) choose the parameter ranges with ParametricPlot\`EstimatePlotRange (one closing period of a closed curve).

## Examples (20)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}]
Out[1]= -Graphics-

In[2]:= ParametricPlot[{Sin[2 t], Sin[3 t]}, {t, 0, 2 Pi}]
Out[2]= -Graphics-

In[3]:= ParametricPlot[{{Cos[t], Sin[t]}, {2 Cos[t], Sin[t]}}, {t, 0, 2 Pi}]
Out[3]= -Graphics-

In[4]:= ParametricPlot[2 {Cos[t], Sin[t]}, {t, 0, 2 Pi}]
Out[4]= -Graphics-

In[5]:= ParametricPlot[{r Cos[t], r Sin[t]}, {t, 0, 2 Pi}, {r, 1, 2}]
Out[5]= -Graphics-

In[6]:= ParametricPlot[r^2 {Sqrt[t] Cos[t], Sin[t]}, {t, 0, 3 Pi/2}, {r, 1, 2}]
Out[6]= -Graphics-
```

### Options (3)

```mathematica
In[7]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}, ColorFunction -> (Hue[#] &)]
Out[7]= -Graphics-

In[8]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}, RegionFunction -> Function[{x, y}, x > 0]]
Out[8]= -Graphics-

In[9]:= ParametricPlot[{r Cos[t], r Sin[t]}, {t, 0, 2 Pi}, {r, 1, 2}, Mesh -> All]
Out[9]= -Graphics-
```

### Applications (11)

A curve given by two coordinates: the unit circle

```mathematica
In[10]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}]
Out[10]= -Graphics-
```

A Lissajous figure

```mathematica
In[11]:= ParametricPlot[{Sin[2 t], Sin[3 t]}, {t, 0, 2 Pi}]
Out[11]= -Graphics-
```

Any expression that gives a pair

```mathematica
In[12]:= ParametricPlot[2 {Cos[t], Sin[t]}, {t, 0, 2 Pi}]
Out[12]= -Graphics-
```

Two curves

```mathematica
In[13]:= ParametricPlot[{{Cos[t], Sin[t]}, {2 Cos[t], Sin[t]}}, {t, 0, 2 Pi}, PlotStyle -> {Red, Blue}]
Out[13]= -Graphics-
```

Two parameters fill a region: a ring

```mathematica
In[14]:= ParametricPlot[{r Cos[t], r Sin[t]}, {t, 0, 2 Pi}, {r, 1, 2}, PlotPoints -> {30, 4}]
Out[14]= -Graphics-
```

The image of a rectangle with its grid lines

```mathematica
In[15]:= ParametricPlot[{x + y/2, y}, {x, 0, 2}, {y, 0, 1}, PlotPoints -> 12, Mesh -> {5, 3}, MeshStyle -> Red]
Out[15]= -Graphics-
```

Seven points, equally spaced in t

```mathematica
In[16]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}, Mesh -> 7, MeshStyle -> Red]
Out[16]= -Graphics-
```

Coloured along the parameter

```mathematica
In[17]:= ParametricPlot[{t Cos[t], t Sin[t]}, {t, 0, 6 Pi}, ColorFunction -> "Viridis"]
Out[17]= -Graphics-
```

Keep only part of the curve

```mathematica
In[18]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}, RegionFunction -> Function[{x, y, t}, t < 4]]
Out[18]= -Graphics-
```

A cycloid with a chosen shape

```mathematica
In[19]:= ParametricPlot[{t - Sin[t], 1 - Cos[t]}, {t, 0, 6 Pi}, AspectRatio -> 1/2]
Out[19]= -Graphics-
```

Mesh points at given parameter values

```mathematica
In[20]:= ParametricPlot[{t, t^2}, {t, 0, 2}, Mesh -> {{0.5, 1}}][[1, -1]]
Out[20]= Point[{{0.5, 0.25}, {1.0, 1.0}}]
```

## Algorithm

parametricplot.c — ParametricPlot[body, {t, tmin, tmax}, opts...]

```text
                 — ParametricPlot[body, {t, tmin, tmax}, {r, rmin, rmax}, opts...]
```

HoldAll: the body and all iterator specs are unevaluated when received.

One-iterator form:

```text
  body must evaluate to {x, y} for each t. Single body or
  {body1, body2,...} (list of bodies) for multi-curve.
  Adaptive 2D sampling with a Euclidean chord-deviation flatness test.
  Output: Graphics[{Line[...], ...}, opts].
```

Two-iterator form:

```text
  body evaluates to {x, y} for each (t, r) pair.
  Samples a PlotPoints x PlotPoints grid and builds Polygon[] quads,
  like Plot3D but mapped back into the xy-plane.
  Output: Graphics[{Polygon[...], ...}, opts].
```

In both forms the body can be any expression that evaluates to a 2-element numeric list: a literal {fx, fy}, or a computed form such as r^2 * {Sqrt[t] Cos[t], Sin[t]}, as long as the result has head List and exactly two finite-real elements.

## Implementation notes

**Algorithm.** `builtin_parametricplot` is `HoldAll`. `is_iterator` tests each
trailing `{var, min, max}` spec; one iterator is the **curve** form, two is the
**filled region** form. The body is any expression that must evaluate to a
2-element list of finite reals — a literal `{fx, fy}` or a computed form such as
`r {Cos[t], Sin[t]}`. Two evaluation paths live in `ParamEvalCtx`: a compiled
fast path (`param_ctx_compile`, all-or-nothing, firing only for a *literal*
2-element `List` whose two coordinates each compile with `autocompile_new`) and
an interpreter fallback (`param_eval_at` → `eval_body_xy`, which binds the
iterator via an OwnValue and checks the result is a finite real pair). The
one-iterator form (`build_param_curve` → `param_sample`) runs its **own**
adaptive bisection (`param_subdivide`), the same three-probe refinement as `Plot`
but measuring **Euclidean chord deviation normalised by the bounding-box
diagonal** (neither axis is privileged for a parametric curve), deliberately kept
at the same tolerance `PARAM_FLAT_TOL = 0.0006`; invalid or region-rejected
samples break the polyline into separate `Line[...]` runs (one coloured two-point
`Line` per segment under `ColorFunction`). The two-iterator form
(`build_param_region`) samples a **uniform `n x n`** `(t, r)` grid, maps each pair
to `(x, y)`, and emits one filled `Polygon[{p00, p10, p11, p01}]` per cell whose
four corners are all valid — no adaptivity — with `Mesh -> All` overlaying the
grid edges as `Line`s. A `List`-of-`List`s body is the multi-curve form, each
sub-body drawn in a `palette_color` with non-colour directives given their own
`List` scope. The result is an inert `Graphics[prims, opts...]`.

**Data structures.** `ParamEvalCtx` (iterator vars, body, `acx`/`acy` compiled
coordinates, `RegionFunction`); `ParamPt`/`ParamBuf` growing sample buffers; the
option bundle from `split_options_param`.

**Complexity / limits.** `PlotPoints` initial samples (default **50** for the
curve, **75** for the region) plus refinement to `MaxRecursion = 6` for the
curve; the region grid is uniform with no refinement and drops any cell with an
invalid corner (no partial-triangle handling). Default
`AspectRatio -> Automatic` (equal units on both axes),
`Axes -> True`, `PlotStyle` colour `RGBColor[0.2, 0.4, 0.8]`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [ParametricPlot3D](../../graphics/ParametricPlot3D/), [All](../../expression-information/All/), [Plot](../../graphics/Plot/), [PolarPlot](../../graphics/PolarPlot/), [Tan](../../elementary-functions/Tan/), [Sec](../../elementary-functions/Sec/), [Cot](../../elementary-functions/Cot/), [Csc](../../elementary-functions/Csc/)

- Source: [`src/graphics/parametricplot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/parametricplot.c)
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
| `MaxRecursion` | `6` | for curves, how often an interval may be halved: an integer from 0 to 15, or `Automatic`; surfaces use the `PlotPoints` grid |
| `Mesh` | `None` | for a curve, points: `None`, `Automatic` (none), `All`, `Full`, a number or parameter values `{{t1, t2, ...}}`; for a region, grid lines on the surface: `None`; `Automatic` (15 in each direction); a number `n`; `{m1, m2}` with one value per direction, each a number or a list of positions; `All` or `Full` for every sample line |
| `MeshStyle` | `Automatic` | style of the mesh points or lines: a colour, `Thickness`, `Opacity` or `Directive` |
| `PlotLegends` | `None` | `Automatic` or `"Expressions"` for the plotted expressions, or a list of labels |
| `PlotPoints` | `Automatic` | samples along each parameter: an integer of at least 2 or `{n1, n2}`; `Automatic` is 50 for a curve and 75 for a region |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number `s`, `{ymin, ymax}` or `{{xmin, xmax}, {ymin, ymax}}`; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour or `Directive`, or a list with one entry for each curve, used in turn |
| `RegionFunction` | `None` | a test `f[x, y, t]` or `f[x, y]`; only points where it gives `True` are drawn |

Any other option is passed to the resulting [`Graphics`](Graphics.md), for example `Frame`, `PlotLabel` or
`ImageSize`.

### Notes

`ParametricPlot[{fx, fy}, {t, tmin, tmax}]` draws the curve of the points `{fx, fy}`. With a second range,
`{u, umin, umax}`, it fills the region covered by the points. By default both axes have the same unit, so
a circle looks round.

Curves are refined where they bend, measured in the plane, so neither axis is preferred. A point that is
not a pair of real numbers breaks the curve. Regions are not refined: they use the `PlotPoints` grid, and a
cell with a bad corner is left out. A region with many points makes a large figure.

`PolarPlot` is the special case of a radius given as a function of the angle.
