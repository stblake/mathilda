# RegionPlot3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RegionPlot3D[pred, {x, xmin, xmax}, {y, ymin, ymax}, {z, zmin, zmax}, opts...]`**

Plots the boundary of the part of a box where pred is True. A list overlays regions in one Graphics3D. Options include PlotPoints, MaxRecursion, PlotStyle, Mesh, ColorFunction, BoxRatios and Lighting. RegionPlot3D\[pred\] and RegionPlot3D\[pred, x, y, z\] (with or without options) choose the box with RegionPlot3D\`EstimatePlotRange.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A corner of the cube

```mathematica
In[1]:= RegionPlot3D[x + y + z < 1, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 7]
Out[1]= -Graphics-
```

A ball, coarse to keep the figure small

```mathematica
In[2]:= RegionPlot3D[x^2 + y^2 + z^2 < 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> None]
Out[2]= -Graphics-
```

A cylinder, closed where it meets the box

```mathematica
In[3]:= RegionPlot3D[x^2 + y^2 < 1, {x, -1, 1}, {y, -1, 1}, {z, 0, 1}, PlotPoints -> {9, 9, 3}, Mesh -> None]
Out[3]= -Graphics-
```

Four of the eight octants

```mathematica
In[4]:= RegionPlot3D[x y z > 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> None]
Out[4]= -Graphics-
```

Conditions joined by ||

```mathematica
In[5]:= RegionPlot3D[z < x y || z < -0.5, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> None]
Out[5]= -Graphics-
```

A see-through solid with blue edges

```mathematica
In[6]:= RegionPlot3D[x + y + z < 1.5, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 7, Mesh -> None, PlotStyle -> Directive[Orange, Opacity[0.5]], BoundaryStyle -> Directive[Blue, Thick]]
Out[6]= -Graphics-
```

Coloured by height

```mathematica
In[7]:= RegionPlot3D[z < 1 - x^2 - y^2, {x, -1, 1}, {y, -1, 1}, {z, 0, 1}, PlotPoints -> 7, Mesh -> None, ColorFunction -> "Plasma"]
Out[7]= -Graphics-
```

The result is a Graphics3D object

```mathematica
In[8]:= Head[RegionPlot3D[x < y, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 3]]
Out[8]= Graphics3D
```

## Implementation notes

**Algorithm.** `builtin_regionplot3d` in `src/graphics/implicit3d.c` first turns the predicate into a signed
function with `iso_signed`: an inequality becomes the difference of its sides, `And` the maximum and `Or` the
minimum of the parts, and `Not` changes the sign. The solid is where the function is negative, so its surface is
the level 0. Any other predicate becomes plus or minus 1. The routines of `ContourPlot3D` then do the work:
`iso_sample` fills the grid, `iso_extract` cuts each cube into six tetrahedra, `iso_tetra` emits the faces and
`iso_cut` refines each crossing by bisection. `iso_cap` closes the solid on the walls of the box, and
`iso_rim_lines` draws the edges there.

**Data structures.** An array of `nx ny nz` machine numbers and the `IsoGrid` record with growing lists of
faces and lines. The output is a `Graphics3D` object.

**Complexity / limits.** About `nx ny nz` evaluations plus the bisections; the number of faces grows with the square of
`PlotPoints`. Sharp edges where two conditions meet are cut off at the size of a cell, since the surface is flat
inside each tetrahedron. Parts thinner than a cell can be missed.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Graphics3D](../../graphics/Graphics3D/), [PlotRange](../../graphics/PlotRange/), [Max](../../data-structures/Max/), [Min](../../data-structures/Min/)

- Source: [`src/graphics/implicit3d.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/implicit3d.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_implicit3d.c`](https://github.com/stblake/mathilda/blob/main/tests/test_implicit3d.c)
- Tests: [`tests/test_plot_range_3d.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot_range_3d.c)

## Notes & additional examples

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
