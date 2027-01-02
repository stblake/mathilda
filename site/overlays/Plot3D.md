### Worked examples

```mathematica
In[1]:= Plot3D[Sin[x] Cos[y], {x, -3, 3}, {y, -3, 3}, PlotPoints -> 21, MaxRecursion -> 0]  (* a surface, coloured by height *)
In[1]:= Plot3D[x^2 - y^2, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 15, MaxRecursion -> 0, ColorFunction -> "Rainbow", Mesh -> None]  (* a saddle without grid lines *)
In[1]:= Plot3D[{x + y, 1 - x y}, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 11, MaxRecursion -> 0, PlotStyle -> {Red, Blue}]  (* two surfaces *)
In[1]:= Plot3D[x + y, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 15, MaxRecursion -> 0, RegionFunction -> Function[{x, y, z}, x^2 + y^2 < 4]]  (* only above a disk *)
```

```mathematica
In[1]:= Plot3D[Sqrt[1 - x^2 - y^2], {x, -1, 1}, {y, -1, 1}, PlotPoints -> 15, MaxRecursion -> 0, BoxRatios -> {2, 2, 1}]  (* equal units on all axes give a true half sphere *)
In[1]:= Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 11, MaxRecursion -> 0, Mesh -> {3, 7}, MeshStyle -> Red]  (* 3 grid lines in one direction and 7 in the other *)
In[1]:= Plot3D[Exp[-x^2 - y^2], {x, -2, 2}, {y, -2, 2}, PlotPoints -> 15, MaxRecursion -> 0, PlotRange -> {0, 0.5}]  (* a limited height *)
In[1]:= Plot3D[x y, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 11, MaxRecursion -> 0, PlotStyle -> Directive[Green, Opacity[0.5]], Mesh -> None]  (* a see-through surface *)
```

```mathematica
In[1]:= Options[Plot3D[x y, {x, 0, 1}, {y, 0, 1}, Ticks -> {{0, 1}, None, {{0, "low"}, {1, "high"}}}], Ticks]  (* ticks at 0 and 1 on x, none on y, words on z *)
In[1]:= Count[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5], _Polygon, Infinity]  (* a flat surface is not refined: 4 by 4 faces *)
```

### Options

| option | default | meaning |
|---|---|---|
| `Axes` | `True` | `True` or `False`: axes with ticks (plot window) |
| `Background` | `Automatic` | a colour behind the scene (plot window) |
| `BoundaryStyle` | `Automatic` | style of the edge where the surface ends, a colour or `Directive`; `None` hides it. Not listed by `Options` |
| `BoxRatios` | `{1., 1., 0.4}` | `{rx, ry, rz}`, the relative side lengths of the box, or `Automatic` for equal units |
| `ColorFunction` | `Automatic` | a function of x, y and z that returns a colour, or a ramp name: `"Viridis"`, `"Magma"`, `"Plasma"`, `"Inferno"`, `"Cividis"`, `"Haze"`, `"Jet"`, `"Cyclic"`, `"Rainbow"`, `"Temperature"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"BlueGreenYellow"`. A ramp follows the height |
| `ColorFunctionScaling` | `True` | `True` passes values scaled to 0 to 1 to the colour function, `False` passes the actual values |
| `ExclusionStyle` | `None` | style of the edge left by a `RegionFunction`, a colour or `Directive` |
| `ImageSize` | `Automatic` | a width in pixels or `{width, height}` |
| `Lighting` | `Automatic` | `None` or `False` shows plain colours, anything else shades the surface with a light (plot window) |
| `MaxRecursion` | `2` | how often the grid may be doubled while the surface is not flat: an integer from 0, or `Automatic`; the grid stops at 200 points per axis |
| `Mesh` | `Automatic` | grid lines on the surface: `None`; `Automatic` (15 in each direction); a number `n`; `{m1, m2}` with one value per direction, each a number or a list of positions; `All` or `Full` for every sample line |
| `MeshStyle` | `Automatic` | style of the grid lines: a colour, `Thickness`, `Opacity` or `Directive`; `Automatic` is dark grey |
| `PlotLabel` | `None` | a title |
| `PlotPoints` | `25` | samples along each axis, an integer of at least 2, `Automatic` or `{nx, ny}`; the finer of the two is used for both |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number, `{zmin, zmax}` or a list of three ranges; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | a colour, `Opacity` or `Directive`, or a list with one entry for each surface |
| `RegionFunction` | `None` | a test `f[x, y, z]`; only the part where it gives `True` is drawn |
| `Ticks` | `Automatic` | `Automatic`, `None`, or `{xt, yt, zt}`, where each is `Automatic`, `None`, a list of positions or of `{position, label}` pairs (plot window) |

### Notes

`Plot3D[f, {x, xmin, xmax}, {y, ymin, ymax}]` draws the surface with height `f`. The function is sampled on a
regular grid, and the whole grid is made finer while the surface is not flat enough between the samples.
Details that lie entirely between samples can be missed.

Where `f` is not real, or fails `RegionFunction`, the surface ends; the edge is located between the
samples, so it looks smooth. `Opacity` in `PlotStyle` acts on the surface only: set it for the grid lines with
`MeshStyle`.

The box has the shape `{1, 1, 0.4}` unless `BoxRatios` is given, so heights are not drawn to scale. A single
surface without a style is coloured by height with the ramp `"Viridis"`. The examples use few points to keep
the figures small. In the plot window, drag to turn the surface and scroll to zoom.
