### Worked examples

```mathematica
In[1]:= ContourPlot[Sin[x] + Cos[y], {x, -3, 3}, {y, -3, 3}, PlotPoints -> 30]  (* ten levels between the lowest and the highest value *)
In[1]:= ContourPlot[x^2 - y^2, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 30, Contours -> {-2, -1, 0, 1, 2}]  (* chosen levels *)
In[1]:= ContourPlot[x^2 + y^2 == 1, {x, -1.5, 1.5}, {y, -1.5, 1.5}, PlotPoints -> 30]  (* an equation: the curve where both sides agree *)
In[1]:= ContourPlot[{x^2 + y^2 == 1, y == x^2}, {x, -1.5, 1.5}, {y, -1.5, 1.5}, PlotPoints -> 30]  (* two curves and their intersections *)
```

```mathematica
In[1]:= ContourPlot[x^2 + y^2, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 15, Contours -> 6, ColorFunction -> "Plasma"]  (* a colour function also shades the cells *)
In[1]:= ContourPlot[x y, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 20, Contours -> 5, ContourStyle -> {Red, Blue}]  (* styles used in turn for the levels *)
In[1]:= ContourPlot[x y, {x, 1, 100}, {y, 1, 100}, PlotPoints -> 20, Contours -> {10, 100, 1000}, ScalingFunctions -> {"Log", "Log"}]  (* on logarithmic axes the lines x y = c are straight *)
In[1]:= ContourPlot[x^2 + y^2, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 20, Contours -> 5, RegionFunction -> Function[{x, y}, x > 0]]  (* the right half only *)
```

```mathematica
In[1]:= Cases[ContourPlot[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 10, PlotLegends -> Automatic], _$StreamColorBar, Infinity]  (* PlotLegends stores a colour bar from the lowest to the highest value *)
In[1]:= Cases[ContourPlot[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 10, Contours -> {0.5}, ContourLabels -> True], _Text, Infinity]  (* ContourLabels writes the level at the line *)
In[1]:= Count[ContourPlot[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 10, ContourStyle -> None], _Line, Infinity]  (* no lines at all *)
```

### Options

| option | default | meaning |
|---|---|---|
| `AspectRatio` | `1` | height divided by width: `Automatic` keeps equal units on both axes, `Full` fills the picture, or a positive number |
| `Axes` | `False` | `True` or `False` |
| `ColorFunction` | `Automatic` | a function of the height (or of x, y and the height) that returns a colour, or a ramp name: `"Viridis"`, `"Magma"`, `"Plasma"`, `"Inferno"`, `"Cividis"`, `"Haze"`, `"Jet"`, `"Cyclic"`, `"Rainbow"`, `"Temperature"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"BlueGreenYellow"` |
| `ColorFunctionScaling` | `True` | `True` passes values scaled to 0 to 1 to the colour function, `False` passes the actual values |
| `ContourLabels` | `None` | `True` writes the height next to each contour line, `None` or `False` does not |
| `ContourShading` | `Automatic` | `Automatic` shades the cells only when `ColorFunction` is given, `True` always, `False` or `None` never |
| `ContourStyle` | `Automatic` | a style, or a list of styles used in turn for the levels; `None` or `False` removes the lines |
| `Contours` | `10` | a number of evenly spaced levels, or a list of heights |
| `Frame` | `True` | `True`, `False`, or `{{left, right}, {bottom, top}}` with `True` or `False` for each side |
| `PlotLegends` | `None` | `Automatic` stores a colour bar, or for a list of equations one numbered entry for each; `None` or `False` stores nothing |
| `PlotPoints` | `75` | cells along each axis, a number or `{nx, ny}` |
| `PlotRange` | `Automatic` | `{zmin, zmax}` limits the heights that are contoured; `{{xmin, xmax}, {ymin, ymax}}` sets the picture |
| `RegionFunction` | `None` | a test `f[x, y]`; only points where it gives `True` are drawn |
| `ScalingFunctions` | `None` | `"Log"`, `"Log2"`, `"Log10"`, `"Reverse"` or `None` for both axes, or `{sx, sy}` for each |

Any other option is passed to the resulting [`Graphics`](Graphics.md), for example `FrameLabel`, `PlotLabel` or
`ImageSize`.

### Notes

`ContourPlot[f, {x, xmin, xmax}, {y, ymin, ymax}]` draws lines on which `f` is constant.
`ContourPlot[f == g, ...]` draws the curve where the equation holds, and a list of equations draws each in its own
colour.

The function is sampled on a regular grid of `PlotPoints` cells in each direction and the lines are straight
inside a cell, so more points give smoother lines. There is no refinement. A curve that touches its level without
crossing it, such as `(x - y)^2 == 0`, is not found. The examples use few points to keep the figures small.

Legends and colour bars are drawn in the plot window. `DensityPlot` shows the same data by colour alone,
`RegionPlot` shades inequalities, and `ContourPlot3D` handles three variables.
