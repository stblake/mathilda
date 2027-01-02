### Worked examples

```mathematica
In[1]:= ParametricPlot3D[{Cos[t], Sin[t], t/5}, {t, 0, 4 Pi}]  (* one parameter gives a curve: a helix *)
In[1]:= ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}, {u, 0, 2 Pi}, {v, 0, Pi}, PlotPoints -> 17]  (* two parameters give a surface: the unit sphere *)
In[1]:= ParametricPlot3D[{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u], Sin[v]}, {u, 0, 2 Pi}, {v, 0, 2 Pi}, PlotPoints -> {25, 13}]  (* a torus, with more points the long way round *)
In[1]:= ParametricPlot3D[{{Cos[t], Sin[t], t}, {Cos[t], Sin[t], -t}}, {t, 0, 2 Pi}, PlotStyle -> {Red, Blue}]  (* two curves *)
```

```mathematica
In[1]:= ParametricPlot3D[{(2 + Sin[3 t]) Cos[2 t], (2 + Sin[3 t]) Sin[2 t], Cos[3 t]}, {t, 0, 2 Pi}, ColorFunction -> "Viridis"]  (* a trefoil knot coloured by height *)
In[1]:= ParametricPlot3D[{(1 + v/2 Cos[u/2]) Cos[u], (1 + v/2 Cos[u/2]) Sin[u], v/2 Sin[u/2]}, {u, 0, 2 Pi}, {v, -1, 1}, PlotPoints -> {31, 5}, Mesh -> None]  (* a Moebius strip *)
In[1]:= ParametricPlot3D[{u, v, u v}, {u, -1, 1}, {v, -1, 1}, PlotPoints -> 11, Mesh -> {3, 3}, MeshStyle -> Red, PlotStyle -> Opacity[0.5]]  (* chosen grid lines on a see-through surface *)
In[1]:= ParametricPlot3D[{u, v, u^2 + v^2}, {u, -1, 1}, {v, -1, 1}, PlotPoints -> 15, RegionFunction -> Function[{x, y, z}, z < 1]]  (* only the part below z = 1 *)
In[1]:= ParametricPlot3D[{t, t^2, t^3}, {t, 0, 2}, Mesh -> {{0.5, 1}}][[1, -1]]  (* mesh points at given parameter values *)
```

### Options

| option | default | meaning |
|---|---|---|
| `Axes` | `True` | `True` or `False`: axes with ticks (plot window) |
| `BoundaryStyle` | `None` | style of the edge of a surface; not listed by `Options` |
| `ColorFunction` | `Automatic` | a function of x, y and z that returns a colour, or a ramp name: `"Viridis"`, `"Magma"`, `"Plasma"`, `"Inferno"`, `"Cividis"`, `"Haze"`, `"Jet"`, `"Cyclic"`, `"Rainbow"`, `"Temperature"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"BlueGreenYellow"`. A ramp follows the height |
| `ColorFunctionScaling` | `True` | `True` passes values scaled to 0 to 1 to the colour function, `False` passes the actual values |
| `Lighting` | `Automatic` | `None` or `False` shows plain colours, anything else shades the surface with a light (plot window) |
| `MaxPlotPoints` | `Infinity` | largest number of samples, a positive integer or `Infinity` |
| `MaxRecursion` | `6` | for curves, how often an interval may be halved: an integer from 0 to 15, or `Automatic`; surfaces use the `PlotPoints` grid |
| `Mesh` | `Automatic` | for a curve, points: `None`, `Automatic` (none), `All`, `Full`, a number or `{{t1, t2, ...}}`; for a surface, grid lines on the surface: `None`; `Automatic` (15 in each direction); a number `n`; `{m1, m2}` with one value per direction, each a number or a list of positions; `All` or `Full` for every sample line |
| `MeshStyle` | `Automatic` | style of the mesh points or lines: a colour, `Thickness`, `Opacity` or `Directive` |
| `PlotLegends` | `None` | `Automatic` or `"Expressions"` for the plotted expressions, or a list of labels |
| `PlotPoints` | `25` | samples along each parameter: an integer of at least 2, `Automatic` or `{n1, n2}` |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number, `{zmin, zmax}` or a list of three ranges; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour, `Opacity` or `Directive`, or a list with one entry for each surface |
| `RegionFunction` | `None` | a test `f[x, y, z]`; only the part where it gives `True` is drawn |

Options of [`Graphics3D`](Graphics3D.md), such as `BoxRatios`, `PlotLabel` and `Ticks`, are accepted too.

### Notes

`ParametricPlot3D[{fx, fy, fz}, {t, tmin, tmax}]` draws a curve in space, and with a second range
`{u, umin, umax}` a surface. Curves are refined where they bend. Surfaces use the regular `PlotPoints`
grid, and a cell with a corner that is not real is left out.

`ColorFunction` receives the position `x, y, z`, not the parameters. The axes keep their true proportions
unless `BoxRatios` is given. In the plot window, drag to turn the picture and scroll to zoom.

`RevolutionPlot3D` and `SphericalPlot3D` are shorter forms for surfaces of revolution and for a distance given by
two angles.
