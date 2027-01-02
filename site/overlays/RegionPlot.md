### Worked examples

```mathematica
In[1]:= RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20]  (* the unit disk *)
In[1]:= RegionPlot[x^2 < y && y < 1 - x^2, {x, -1, 1}, {y, 0, 1}, PlotPoints -> 20]  (* several conditions joined by && *)
In[1]:= RegionPlot[{x^2 + y^2 < 1, (x - 1)^2 + y^2 < 1}, {x, -1, 2}, {y, -1, 1}, PlotPoints -> 20]  (* a list gives one colour for each region *)
```

```mathematica
In[1]:= RegionPlot[Sin[x] Sin[y] > 0.3, {x, 0, 9}, {y, 0, 9}, PlotPoints -> 20, PlotStyle -> Orange]  (* a solid fill colour *)
In[1]:= RegionPlot[y > x^2, {x, -1, 1}, {y, 0, 1}, PlotPoints -> 20, PlotStyle -> None, BoundaryStyle -> Red]  (* the outline alone *)
In[1]:= RegionPlot[x + y < 1, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 20, Mesh -> 4, MeshStyle -> Gray]  (* grid lines over the region *)
In[1]:= RegionPlot[x y > 1, {x, 0.1, 10}, {y, 0.1, 10}, PlotPoints -> 20, ScalingFunctions -> {"Log", "Log"}]  (* on logarithmic axes x y = 1 is a straight line *)
In[1]:= RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 20, RegionFunction -> Function[{x, y}, x + y < 1]]  (* a further restriction *)
```

```mathematica
In[1]:= Total[Cases[RegionPlot[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20], Polygon[p_] :> Abs[Total[MapThread[Det[{#1, #2}] &, {p, RotateLeft[p]}]]]/2, Infinity]]  (* the total area of the polygons is close to Pi *)
In[1]:= Cases[RegionPlot[{x < 1, y < 1}, {x, 0, 2}, {y, 0, 2}, PlotPoints -> 5, PlotLegends -> "Expressions"], _$PlotLegendData, Infinity]  (* the legend entries stored in the plot *)
```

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
