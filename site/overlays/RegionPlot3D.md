### Worked examples

```mathematica
In[1]:= RegionPlot3D[x + y + z < 1, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 7]  (* a corner of the cube *)
In[1]:= RegionPlot3D[x^2 + y^2 + z^2 < 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> None]  (* a ball, coarse to keep the figure small *)
In[1]:= RegionPlot3D[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, {z, 0, 1}, PlotPoints -> {9, 9, 3}, Mesh -> None]  (* a cylinder, closed where it meets the box *)
In[1]:= RegionPlot3D[x y z > 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> None]  (* four of the eight octants *)
```

```mathematica
In[1]:= RegionPlot3D[z < x y || z < -0.5, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> None]  (* conditions joined by || *)
In[1]:= RegionPlot3D[x + y + z < 1.5, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 7, Mesh -> None, PlotStyle -> Directive[Orange, Opacity[0.5]], BoundaryStyle -> Directive[Blue, Thick]]  (* a see-through solid with blue edges *)
In[1]:= RegionPlot3D[z < 1 - x^2 - y^2, {x, -1, 1}, {y, -1, 1}, {z, 0, 1}, PlotPoints -> 7, Mesh -> None, ColorFunction -> "Plasma"]  (* coloured by height *)
In[1]:= Head[RegionPlot3D[x < y, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 3]]  (* the result is a Graphics3D object *)
```

### Options

| option | default | meaning |
|---|---|---|
| `Axes` | `True` | `True` or `False`: axes with ticks (plot window) |
| `Background` | `Automatic` | a colour behind the scene (plot window) |
| `BoundaryStyle` | `Automatic` | style of the edges where the surface or solid meets the plot box: `Automatic` is black, `None` removes them, or a colour or `Directive` |
| `BoxRatios` | `{1., 1., 1.}` | `{rx, ry, rz}`, the relative side lengths of the box, or `Automatic` for equal units |
| `ColorFunction` | `Automatic` | a function of x, y and z that returns a colour, or a ramp name: `"Viridis"`, `"Magma"`, `"Plasma"`, `"Inferno"`, `"Cividis"`, `"Haze"`, `"Jet"`, `"Cyclic"`, `"Rainbow"`, `"Temperature"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"BlueGreenYellow"`. A ramp follows the height |
| `ColorFunctionScaling` | `True` | `True` passes values scaled to 0 to 1 to the colour function, `False` passes the actual values |
| `ExclusionStyle` | `None` | accepted and stored; it does not change the surface |
| `ImageSize` | `Automatic` | a width in pixels or `{width, height}` |
| `Lighting` | `Automatic` | `None` or `False` shows plain colours, anything else shades the surface with a light (plot window) |
| `MaxRecursion` | `2` | accepted, an integer from 0 or `Automatic`; the grid is set by `PlotPoints` |
| `Mesh` | `Automatic` | grid lines on the surface: `None`; `Automatic` (15 in each direction); a number `n`; `{m1, m2, m3}` with one value per direction, each a number or a list of positions; `All` or `Full` for every sample line |
| `MeshStyle` | `Automatic` | style of the grid lines: a colour, `Thickness`, `Opacity` or `Directive`; `Automatic` is dark grey |
| `PlotLabel` | `None` | a title |
| `PlotLegends` | `None` | `Automatic`, `"Expressions"` or a list of labels; stored in the plot |
| `PlotPoints` | `25` | samples along each axis, an integer of at least 2, `Automatic` or `{nx, ny, nz}` |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number, `{zmin, zmax}` or a list of three ranges; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour, `Opacity` or `Directive` for the solid |
| `RegionFunction` | `None` | a test `f[x, y, z]`; only the part where it gives `True` is drawn |
| `Ticks` | `Automatic` | `Automatic`, `None`, or `{xt, yt, zt}`, where each is `Automatic`, `None`, a list of positions or of `{position, label}` pairs (plot window) |

### Notes

`RegionPlot3D[pred, {x, ...}, {y, ...}, {z, ...}]` shows the solid where `pred` is `True`. Inequalities can be
combined with `&&`, `||` and `!`. Where the solid reaches the plot box it is closed with a flat face, and
`BoundaryStyle` sets the style of the edges there.

Only the surface is stored. Use `Opacity` in `PlotStyle`, or `RegionFunction` to cut a part away, to
look inside. Raise `PlotPoints` for a smoother surface; the work grows with its cube. An equation has no
volume: use `ContourPlot3D` for surfaces.
