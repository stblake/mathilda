### Worked examples

```mathematica
In[1]:= SphericalPlot3D[1, {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> 15]  (* constant distance from the origin: a sphere *)
In[1]:= SphericalPlot3D[1 + Cos[t], {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> 20, Mesh -> None]  (* a cardioid of revolution *)
In[1]:= SphericalPlot3D[1 + Sin[5 p] Sin[t]^5/3, {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> {12, 31}, Mesh -> None, ColorFunction -> "Plasma"]  (* five bumps around the equator *)
In[1]:= SphericalPlot3D[1, {t, 0, Pi/2}, {p, 0, 3 Pi/2}, PlotPoints -> 13]  (* smaller ranges give a part of the sphere *)
```

```mathematica
In[1]:= SphericalPlot3D[{1, 2}, {t, 0, Pi}, {p, 0, Pi}, PlotPoints -> 11, PlotStyle -> {Red, Blue}]  (* two surfaces, cut open *)
In[1]:= SphericalPlot3D[Abs[SphericalHarmonicY[2, 0, t, p]], {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> 21, Mesh -> None]  (* the size of a spherical harmonic *)
In[1]:= SphericalPlot3D[1, t, p, PlotPoints -> 11]  (* without ranges the whole sphere is used *)
In[1]:= AbsoluteOptions[SphericalPlot3D[2, {t, 0, Pi}, {p, 0, 2 Pi}], PlotRange]  (* a sphere of radius 2 *)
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

### Notes

`SphericalPlot3D[r, {t, tmin, tmax}, {p, pmin, pmax}]` draws the surface at distance `r` from the origin in the
direction given by two angles. The first, `t`, is measured from the positive z axis (0 to Pi), and the
second, `p`, runs around the axis from the positive x direction (0 to 2 Pi). A point of the surface is
`r {Sin[t] Cos[p], Sin[t] Sin[p], Cos[t]}`. A negative `r` puts the point on the opposite side.

Near the poles the grid lines meet, so a surface with fine detail there needs more `PlotPoints`.
`PolarPlot` is the two-dimensional counterpart.
