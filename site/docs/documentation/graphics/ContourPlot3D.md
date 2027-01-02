# ContourPlot3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ContourPlot3D[f == g, {x, xmin, xmax}, {y, ymin, ymax}, {z, zmin, zmax}, opts...]`**

Draws an implicit surface in a box. A scalar field uses Contours to select levels. A list overlays surfaces. Returns one Graphics3D. Options include PlotPoints, MaxRecursion, Mesh, ContourStyle, ColorFunction and BoxRatios. ContourPlot3D\[f\] and ContourPlot3D\[f, x, y, z\] (with or without options) choose the box with ContourPlot3D\`EstimatePlotRange.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The unit sphere as an equation

```mathematica
In[1]:= ContourPlot3D[x^2 + y^2 + z^2 == 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> None]
Out[1]= -Graphics-
```

One level of a function: a hyperboloid

```mathematica
In[2]:= ContourPlot3D[x^2 + y^2 - z^2, {x, -2, 2}, {y, -2, 2}, {z, -2, 2}, PlotPoints -> 7, Mesh -> None, Contours -> {1}]
Out[2]= -Graphics-
```

Without Contours, three levels

```mathematica
In[3]:= ContourPlot3D[x + y + z, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 5]
Out[3]= -Graphics-
```

A style for each level

```mathematica
In[4]:= ContourPlot3D[x + y + z, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}, PlotPoints -> 5, Contours -> {1, 2}, ContourStyle -> {Red, Directive[Blue, Opacity[0.5]]}]
Out[4]= -Graphics-
```

Lines where x, y and z are constant

```mathematica
In[5]:= ContourPlot3D[z == x y, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> 3, MeshStyle -> Gray]
Out[5]= -Graphics-
```

Coloured by height, without the black edge

```mathematica
In[6]:= ContourPlot3D[z == x^2 - y^2, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> None, ColorFunction -> "Viridis", BoundaryStyle -> None]
Out[6]= -Graphics-
```

A bowl: only the part with z < 0.3

```mathematica
In[7]:= ContourPlot3D[x^2 + y^2 + z^2 == 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, PlotPoints -> 7, Mesh -> None, RegionFunction -> Function[{x, y, z}, z < 0.3]]
Out[7]= -Graphics-
```

The picture covers the given box

```mathematica
In[8]:= AbsoluteOptions[ContourPlot3D[x + y + z == 0, {x, -1, 1}, {y, -2, 2}, {z, -3, 3}, PlotPoints -> 5], PlotRange]
Out[8]= {PlotRange -> {{-1.0, 1.0}, {-2.0, 2.0}, {-3.0, 3.0}}}
```

## Implementation notes

**Algorithm.** `builtin_contourplot3d` in `src/graphics/implicit3d.c` turns an equation into the difference of its
sides with level 0, or picks levels for a plain function, and calls `implicit_plot`. `iso_sample`
evaluates the compiled function on the full grid. `iso_extract` divides each cube into six tetrahedra; in
a tetrahedron the surface can only cut off one corner or separate two from two, so `iso_tetra` emits a triangle
or a quadrilateral without ambiguous cases. `iso_cut` locates each crossing on an edge by bisection with the
function itself. `iso_emit` orients the face, applies `RegionFunction` and `ColorFunction` at its centre and passes it
to `iso_mesh`, which cuts it with the mesh planes. `iso_rim_lines` draws the edges on the box.

**Data structures.** One array of `nx ny nz` machine numbers, the `IsoGrid` record with the box, the
options and the growing lists of faces and lines, and `IsoPoint` vertices. The result is a `Graphics3D`
object of `Polygon` and `Line` primitives.

**Complexity / limits.** About `nx ny nz` evaluations, 15625 at the default 25 points, plus a bisection for
each crossing. The number of faces grows with the square of `PlotPoints`. There is no adaptive refinement. A value of
`Contours` that cannot be read gives the message `ContourPlot3D::ctrs`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Graphics3D](../../graphics/Graphics3D/), [Show](../../graphics/Show/), [Contours](../../graphics/Contours/), [ContourStyle](../../graphics/ContourStyle/), [PlotRange](../../graphics/PlotRange/)

- Source: [`src/graphics/implicit3d.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/implicit3d.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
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
| `ContourStyle` | `Automatic` | style of the surfaces, or a list with one style for each level |
| `Contours` | `Automatic` | `Automatic` takes 3 levels; a number of levels, or a list of values. An equation always uses the one surface where both sides agree |
| `ExclusionStyle` | `None` | accepted and stored; it does not change the surface |
| `ImageSize` | `Automatic` | a width in pixels or `{width, height}` |
| `Lighting` | `Automatic` | `None` or `False` shows plain colours, anything else shades the surface with a light (plot window) |
| `MaxRecursion` | `2` | accepted, an integer from 0 or `Automatic`; the grid is set by `PlotPoints` |
| `Mesh` | `Automatic` | grid lines on the surface: `None`; `Automatic` (15 in each direction); a number `n`; `{m1, m2, m3}` with one value per direction, each a number or a list of positions; `All` or `Full` for every sample line |
| `MeshStyle` | `Automatic` | style of the grid lines: a colour, `Thickness`, `Opacity` or `Directive`; `Automatic` is dark grey |
| `PlotLabel` | `None` | a title |
| `PlotLegends` | `None` | `Automatic` or `"Expressions"` for the plotted expression, or a list of labels; stored in the plot |
| `PlotPoints` | `25` | samples along each axis, an integer of at least 2, `Automatic` or `{nx, ny, nz}` |
| `PlotRange` | `Automatic` | `Automatic`, `All`, a number, `{zmin, zmax}` or a list of three ranges; see [`PlotRange`](PlotRange.md) |
| `PlotStyle` | `Automatic` | the same as `ContourStyle` |
| `RegionFunction` | `None` | a test `f[x, y, z]`; only the part where it gives `True` is drawn |
| `Ticks` | `Automatic` | `Automatic`, `None`, or `{xt, yt, zt}`, where each is `Automatic`, `None`, a list of positions or of `{position, label}` pairs (plot window) |

### Notes

`ContourPlot3D[f == g, {x, ...}, {y, ...}, {z, ...}]` draws the surface where the two sides are equal.
`ContourPlot3D[f, ...]` draws surfaces on which `f` is constant. All three ranges must be given as numbers.

The function is sampled on a grid and the surface between the samples is flat, so `PlotPoints` decides how
smooth it looks; the work grows with its cube. The examples use few points to keep the figures small. A
surface that touches a level without crossing it, such as `x^2 == 0`, is not found.

For a surface given by formulas for its points, `ParametricPlot3D` is faster and smoother.
`RegionPlot3D` shows solids.
