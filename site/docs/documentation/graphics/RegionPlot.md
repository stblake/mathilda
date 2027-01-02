# RegionPlot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RegionPlot[pred, {x, xmin, xmax}, {y, ymin, ymax}, opts...]`**

Draws the part of a rectangle where pred is True. A list of predicates overlays multiple regions in one Graphics. PlotStyle sets the fill, BoundaryStyle the outline. PlotPoints sets the sampling grid and MaxRecursion limits refinement of crossings. RegionPlot\[pred\] and RegionPlot\[pred, x, y\] (with or without options) choose both ranges with RegionPlot\`EstimatePlotRange.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The unit disk

```mathematica
In[1]:= RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20]
Out[1]= -Graphics-
```

Several conditions joined by &&

```mathematica
In[2]:= RegionPlot[x^2 < y && y < 1 - x^2, {x, -1, 1}, {y, 0, 1}, PlotPoints -> 20]
Out[2]= -Graphics-
```

A list gives one colour for each region

```mathematica
In[3]:= RegionPlot[{x^2 + y^2 < 1, (x - 1)^2 + y^2 < 1}, {x, -1, 2}, {y, -1, 1}, PlotPoints -> 20]
Out[3]= -Graphics-
```

A solid fill colour

```mathematica
In[4]:= RegionPlot[Sin[x] Sin[y] > 0.3, {x, 0, 9}, {y, 0, 9}, PlotPoints -> 20, PlotStyle -> Orange]
Out[4]= -Graphics-
```

The outline alone

```mathematica
In[5]:= RegionPlot[y > x^2, {x, -1, 1}, {y, 0, 1}, PlotPoints -> 20, PlotStyle -> None, BoundaryStyle -> Red]
Out[5]= -Graphics-
```

Grid lines over the region

```mathematica
In[6]:= RegionPlot[x + y < 1, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 20, Mesh -> 4, MeshStyle -> Gray]
Out[6]= -Graphics-
```

On logarithmic axes x y = 1 is a straight line

```mathematica
In[7]:= RegionPlot[x y > 1, {x, 0.1, 10}, {y, 0.1, 10}, PlotPoints -> 20, ScalingFunctions -> {"Log", "Log"}]
Out[7]= -Graphics-
```

A further restriction

```mathematica
In[8]:= RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 20, RegionFunction -> Function[{x, y}, x + y < 1]]
Out[8]= -Graphics-
```

The total area of the polygons is close to Pi

```mathematica
In[9]:= Total[Cases[RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20], Polygon[p_] :> Abs[Total[MapThread[Det[{#1, #2}] &, {p, RotateLeft[p]}]]]/2, Infinity]]
Out[9]= 3.1315
```

The legend entries stored in the plot

```mathematica
In[10]:= Cases[RegionPlot[{x < 1, y < 1}, {x, 0, 2}, {y, 0, 2}, PlotPoints -> 5, PlotLegends -> "Expressions"], _$PlotLegendData, Infinity]
Out[10]= {$PlotLegendData[{RGBColor[0.368417, 0.506779, 0.709798], "x < 1"}, {RGBColor[0.880722, 0.611041, 0.142051], "y < 1"}]}
```

## Algorithm

contourplot.c — ContourPlot[f, {x, xmin, xmax}, {y, ymin, ymax}, opts...]

Generates iso-contour lines of a 2D function f(x, y) using the marching squares algorithm and returns a Graphics[...] object auto-displayed by the

```text
REPL.  ContourPlot is HoldAll: f and the iterator specs are held unevaluated
```

until x and y are bound to numeric values.

Algorithm:

```text
  1. Evaluate f on a (PlotPoints+1) × (PlotPoints+1) grid.
  2. Choose contour levels: explicit list, or N evenly spaced levels.
  3. Optionally shade each grid cell by its z value (ContourShading).
  4. For each level: run marching squares over the grid, emitting Line[]
     segments.  Saddle cells (states 5 and 10) use the bilinear centre
     value to pick the correct one of the two possible pairings.
  5. Optionally label each level at the midpoint of its first segment.
  6. Wrap everything in Graphics[...] with Plot's default options. 
```

## Implementation notes

**Algorithm.** `builtin_regionplot` in `src/graphics/contourplot.c` rewrites each predicate as
`If[pred, 1., 0.]` and samples it on a grid with `contour_grid`, the sampler shared with `ContourPlot`.
`region_primitives` then works cell by cell. A cell with all four corners inside is joined with its
neighbours in the row into one wide rectangle. A cell with mixed corners goes to `region_cell`, which
finds the crossing on each edge by repeated halving (`region_cut`), `MaxRecursion` times, and emits the
inside part as a polygon and the cut as a piece of the outline. The fill is drawn with opacity 0.3 unless a
colour is given, and the outline with `AbsoluteThickness[2]`.

**Data structures.** An array of `(nx + 1)(ny + 1)` machine numbers for each predicate, compiled sampling
functions where the predicate allows it, and an options record with the style, outline, mesh and legend
settings. `region_style` picks the style for each region. The result is a `Graphics` object made of
`Polygon` and `Line`.

**Complexity / limits.** Each predicate is evaluated about `nx ny` times, 5776 at the default 75 cells, plus a few
times per boundary cell. Detail within one cell is lost. When the region holds only two opposite corners of
a cell, they are drawn as two separate triangles.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [Graphics](../../graphics/Graphics/), [BoundaryStyle](../../graphics/BoundaryStyle/), [Dashed](../../graphics/Dashed/), [None](../../expression-information/None/), [ScalingFunctions](../../graphics/ScalingFunctions/), [Contours](../../graphics/Contours/), [ContourStyle](../../graphics/ContourStyle/)

- Source: [`src/graphics/contourplot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/contourplot.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_plot_range.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot_range.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `AspectRatio` | `1` | height divided by width: `Automatic` keeps equal units on both axes, `Full` fills the picture, or a positive number |
| `Axes` | `False` | `True` or `False` |
| `BoundaryStyle` | `Automatic` | style of the outline: `Automatic` uses the colour of the region, `None` removes it, or a colour or `Directive` |
| `Frame` | `True` | `True`, `False`, or `{{left, right}, {bottom, top}}` with `True` or `False` for each side |
| `MaxRecursion` | `4` | halvings used to locate the boundary in a cell: an integer from 0 to 15, or `Automatic` |
| `Mesh` | `None` | grid lines drawn over the region: `None`, a number `n`, `{nx, ny}`, lists of positions, `Automatic` or `All` |
| `MeshStyle` | `Automatic` | style of the grid lines: a colour, `Thickness`, `Opacity` or `Directive`; `Automatic` is dark grey |
| `PlotLegends` | `None` | `Automatic` or `"Expressions"` for the plotted expressions, or a list of labels |
| `PlotPoints` | `75` | cells along each axis, a number or `{nx, ny}` |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number `s`, `{ymin, ymax}` or `{{xmin, xmax}, {ymin, ymax}}`; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | style of the fill, or a list with one entry for each region; `None` leaves only the outline |
| `RegionFunction` | `None` | a test `f[x, y]`; only points where it gives `True` are drawn |
| `ScalingFunctions` | `None` | `"Log"`, `"Log2"`, `"Log10"`, `"Reverse"` or `None` for both axes, or `{sx, sy}` for each |

Options of [`Graphics`](Graphics.md), such as `FrameLabel`, `PlotLabel` and `ImageSize`, are accepted too. An
unknown option gives the message `RegionPlot::optx` and the call stays unevaluated.

### Notes

`RegionPlot[pred, {x, xmin, xmax}, {y, ymin, ymax}]` shades the points where `pred` is `True`. The predicate may
combine inequalities with `&&`, `||` and `!`. An equation has no area, so it gives no useful picture: use
`ContourPlot` for curves.

The plane is divided into `PlotPoints` cells along each axis and the boundary inside a cell is found by
halving. Parts smaller than a cell can be missed; raise `PlotPoints` to see them.
`RegionPlot3D` is the version for three variables.
