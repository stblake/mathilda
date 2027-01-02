### Worked examples

```mathematica
In[1]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}]  (* a curve given by two coordinates: the unit circle *)
In[1]:= ParametricPlot[{Sin[2 t], Sin[3 t]}, {t, 0, 2 Pi}]  (* a Lissajous figure *)
In[1]:= ParametricPlot[2 {Cos[t], Sin[t]}, {t, 0, 2 Pi}]  (* any expression that gives a pair *)
In[1]:= ParametricPlot[{{Cos[t], Sin[t]}, {2 Cos[t], Sin[t]}}, {t, 0, 2 Pi}, PlotStyle -> {Red, Blue}]  (* two curves *)
```

```mathematica
In[1]:= ParametricPlot[{r Cos[t], r Sin[t]}, {t, 0, 2 Pi}, {r, 1, 2}, PlotPoints -> {30, 4}]  (* two parameters fill a region: a ring *)
In[1]:= ParametricPlot[{x + y/2, y}, {x, 0, 2}, {y, 0, 1}, PlotPoints -> 12, Mesh -> {5, 3}, MeshStyle -> Red]  (* the image of a rectangle with its grid lines *)
In[1]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}, Mesh -> 7, MeshStyle -> Red]  (* seven points, equally spaced in t *)
In[1]:= ParametricPlot[{t Cos[t], t Sin[t]}, {t, 0, 6 Pi}, ColorFunction -> "Viridis"]  (* coloured along the parameter *)
```

```mathematica
In[1]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}, RegionFunction -> Function[{x, y, t}, t < 4]]  (* keep only part of the curve *)
In[1]:= ParametricPlot[{t - Sin[t], 1 - Cos[t]}, {t, 0, 6 Pi}, AspectRatio -> 1/2]  (* a cycloid with a chosen shape *)
In[1]:= ParametricPlot[{t, t^2}, {t, 0, 2}, Mesh -> {{0.5, 1}}][[1, -1]]  (* mesh points at given parameter values *)
```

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
