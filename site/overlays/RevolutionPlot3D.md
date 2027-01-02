### Worked examples

```mathematica
In[1]:= RevolutionPlot3D[x^2, {x, 0, 1}, PlotPoints -> 15]  (* a parabola turned about the z axis *)
In[1]:= RevolutionPlot3D[{2 + Cos[t], Sin[t]}, {t, 0, 2 Pi}, PlotPoints -> 20, Mesh -> None]  (* a profile {x, z}: the circle gives a torus *)
In[1]:= RevolutionPlot3D[x^2, {x, 0, 1}, {p, 0, Pi}, PlotPoints -> 15]  (* a second range limits the angle: half a turn *)
In[1]:= RevolutionPlot3D[x^2, {x, 0, 1}, RevolutionAxis -> "X", PlotPoints -> 15]  (* the same curve turned about the x axis *)
```

```mathematica
In[1]:= RevolutionPlot3D[{{Sqrt[x]}, {x^2}}, {x, 0, 1}, PlotPoints -> 11]  (* two curves in one picture *)
In[1]:= RevolutionPlot3D[{1 + Sin[t]/3, t}, {t, 0, 9}, PlotPoints -> 20, Mesh -> None, ColorFunction -> "Viridis"]  (* a vase, coloured by height *)
In[1]:= RevolutionPlot3D[Sqrt[1 - x^2], {x, 0, 1}, PlotPoints -> 11, PlotStyle -> Directive[Green, Opacity[0.5]], Mesh -> {4, 8}]  (* a half sphere with 4 circles and 8 meridians *)
In[1]:= AbsoluteOptions[RevolutionPlot3D[3 - x, {x, 0, 2}, PlotPoints -> 21], PlotRange]  (* a cone of radius 2 between the heights 1 and 3 *)
```

### Options

| option | default | meaning |
|---|---|---|
| `Axes` | `True` | `True` or `False`: axes with ticks (plot window) |
| `BoundaryStyle` | `None` | style of the edge of the surface; not listed by `Options` |
| `ColorFunction` | `Automatic` | a function of x, y and z that returns a colour, or a ramp name: `"Viridis"`, `"Magma"`, `"Plasma"`, `"Inferno"`, `"Cividis"`, `"Haze"`, `"Jet"`, `"Cyclic"`, `"Rainbow"`, `"Temperature"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"BlueGreenYellow"`. A ramp follows the height |
| `ColorFunctionScaling` | `True` | `True` passes values scaled to 0 to 1 to the colour function, `False` passes the actual values |
| `Lighting` | `Automatic` | `None` or `False` shows plain colours, anything else shades the surface with a light (plot window) |
| `MaxPlotPoints` | `Infinity` | largest number of samples, a positive integer or `Infinity` |
| `MaxRecursion` | `6` | accepted, an integer from 0 or `Automatic`; the surface uses the `PlotPoints` grid |
| `Mesh` | `Automatic` | grid lines on the surface: `None`; `Automatic` (15 in each direction); a number `n`; `{m1, m2}` with one value per direction, each a number or a list of positions; `All` or `Full` for every sample line |
| `MeshStyle` | `Automatic` | style of the grid lines: a colour, `Thickness`, `Opacity` or `Directive`; `Automatic` is dark grey |
| `PlotLegends` | `None` | `Automatic` or `"Expressions"` for the plotted expressions, or a list of labels |
| `PlotPoints` | `25` | samples along each parameter: an integer of at least 2, `Automatic` or `{n1, n2}` |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number, `{zmin, zmax}` or a list of three ranges; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour, `Opacity` or `Directive`, or a list with one entry for each surface |
| `RegionFunction` | `None` | a test `f[x, y, z]`; only the part where it gives `True` is drawn |
| `RevolutionAxis` | `{0, 0, 1}` | the axis of rotation: `"X"`, `"Y"`, `"Z"` or a vector `{a, b, c}` |

### Notes

`RevolutionPlot3D[f, {x, xmin, xmax}]` turns the curve `z = f(x)` about the z axis.
`RevolutionPlot3D[{fx, fz}, {t, ...}]` turns a parametric curve in the x-z plane, and `{fx, fy, fz}` a curve in
space. A last range `{p, pmin, pmax}` limits the angle, in radians; the default is a full turn.

To plot several heights, wrap each in a list, `{{f1}, {f2}}`, because `{f1, f2}` means one parametric profile.
`SphericalPlot3D` gives the distance from the origin as a function of two angles instead.
