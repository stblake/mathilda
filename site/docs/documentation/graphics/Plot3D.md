# Plot3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Plot3D[f, {x, xmin, xmax}, {y, ymin, ymax}, opts...]`**

Samples f over a uniform grid on \[xmin,xmax\] x \[ymin,ymax\], displays the resulting surface in an interactive orbit-camera window, and returns it as a Graphics3D\[...\] object. A list of functions Plot3D\[{f1, f2, ...}, {x,...}, {y,...}\] draws each surface in a distinct palette colour. Shares Plot's option semantics where they apply: PlotPoints (per-axis grid resolution, default 25), MaxRecursion (doubles the whole grid's resolution while a flatness check fails, default 2 -- a global, crack-free analogue of Plot's adaptive bisection), Mesh (overlay the grid wireframe; default True, unlike Plot's None), PlotStyle, ColorFunction (a function of scaled-x and z, or "Rainbow"), ColorFunctionScaling (default True), RegionFunction (f\[x,y,z\], or Plot's f\[x,y\]/f\[x\] forms), PlotRange (an explicit {zmin,zmax} z-band), Axes, PlotLabel, Background, ImageSize, Lighting (Automatic (default, Lambertian shading) or None to disable). Plot3D\[f\], Plot3D\[f, x, y\] (and with options) choose the ranges automatically with Plot3D\`EstimatePlotRange.

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Plot3D[{Sin[x + y], Cos[x - y]}, {x, -2, 2}, {y, -2, 2}]
Out[1]= -Graphics-
```

### Options (5)

```mathematica
In[2]:= Plot3D[x^2 - y^2, {x, -2, 2}, {y, -2, 2}, ColorFunction -> "Rainbow", Mesh -> None]
Out[2]= -Graphics-

In[3]:= Plot3D[x + y, {x, -2, 2}, {y, -2, 2}, RegionFunction -> Function[{x, y, z}, x^2 + y^2 < 4]]
Out[3]= -Graphics-

In[4]:= Plot3D[x + y, {x,-2,2}, {y,-2,2},RegionFunction -> Function[{x,y,z}, x^2+y^2 <4],ExclusionStyle -> RGBColor[1, 0.3, 0]]
Out[4]= -Graphics-

In[5]:= Plot3D[{x^2, x^2 + 1}, {x,-2,2}, {y,-2,2},PlotStyle -> {Blue, Red}]
Out[5]= -Graphics-

In[6]:= Plot3D[Sin[x] Cos[2 y], {x, -5, 5}, {y, -5, 5}, BoxRatios -> {1, 1, 1}]
Out[6]= -Graphics-
```

### Applications (10)

A surface, coloured by height

```mathematica
In[7]:= Plot3D[Sin[x] Cos[y], {x, -3, 3}, {y, -3, 3}, PlotPoints -> 21, MaxRecursion -> 0]
Out[7]= -Graphics-
```

A saddle without grid lines

```mathematica
In[8]:= Plot3D[x^2 - y^2, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 15, MaxRecursion -> 0, ColorFunction -> "Rainbow", Mesh -> None]
Out[8]= -Graphics-
```

Two surfaces

```mathematica
In[9]:= Plot3D[{x + y, 1 - x y}, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 11, MaxRecursion -> 0, PlotStyle -> {Red, Blue}]
Out[9]= -Graphics-
```

Only above a disk

```mathematica
In[10]:= Plot3D[x + y, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 15, MaxRecursion -> 0, RegionFunction -> Function[{x, y, z}, x^2 + y^2 < 4]]
Out[10]= -Graphics-
```

Equal units on all axes give a true half sphere

```mathematica
In[11]:= Plot3D[Sqrt[1 - x^2 - y^2], {x, -1, 1}, {y, -1, 1}, PlotPoints -> 15, MaxRecursion -> 0, BoxRatios -> {2, 2, 1}]
Out[11]= -Graphics-
```

3 grid lines in one direction and 7 in the other

```mathematica
In[12]:= Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 11, MaxRecursion -> 0, Mesh -> {3, 7}, MeshStyle -> Red]
Out[12]= -Graphics-
```

A limited height

```mathematica
In[13]:= Plot3D[Exp[-x^2 - y^2], {x, -2, 2}, {y, -2, 2}, PlotPoints -> 15, MaxRecursion -> 0, PlotRange -> {0, 0.5}]
Out[13]= -Graphics-
```

A see-through surface

```mathematica
In[14]:= Plot3D[x y, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 11, MaxRecursion -> 0, PlotStyle -> Directive[Green, Opacity[0.5]], Mesh -> None]
Out[14]= -Graphics-
```

Ticks at 0 and 1 on x, none on y, words on z

```mathematica
In[15]:= Options[Plot3D[x y, {x, 0, 1}, {y, 0, 1}, Ticks -> {{0, 1}, None, {{0, "low"}, {1, "high"}}}], Ticks]
Out[15]= {Ticks -> {{0, 1}, None, {{0, "low"}, {1, "high"}}}}
```

A flat surface is not refined: 4 by 4 faces

```mathematica
In[16]:= Count[Plot3D[x + y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5], _Polygon, Infinity]
Out[16]= 16
```

## Algorithm

plot3d.c — Plot3D[f, {x,xmin,xmax}, {y,ymin,ymax}, opts...].

Mirrors plot.c's shape as closely as the dimensionality allows: HoldAll (the iterator vars have no value yet), a single split_options3() pass that separates the sampler's own options from a passthrough list copied onto the resulting Graphics3D[...] result -- exactly split_options's role in plot.c, just with the smaller set of options that have a 3D meaning. Anything not recognised here falls into the generic passthrough branch and is inertly ignored by the renderer.

The one place 3D genuinely cannot reuse 2D's sampler (sampling.c) is the adaptive refinement itself: that sampler bisects an *ordered* 1D interval, which has no 2D analogue without inventing a per-cell quadtree -- and a quadtree creates T-junction cracks where differently-refined cells meet. Instead MaxRecursion here doubles the *whole* grid's resolution when a cheap flatness spot-check fails, capped at a few levels and a hard point-count ceiling. This stays crack-free (every level is a uniform grid) and gives MaxRecursion real meaning, at the cost of refining more than strictly necessary -- an acceptable trade for "simple and clear" over a true adaptive mesh.

## Implementation notes

**Algorithm.** `builtin_plot3d` is `HoldAll`. It parses two iterator specs
`{x, xmin, xmax}`, `{y, ymin, ymax}` (both must be `ITER_KIND_RANGE` with ordered
numeric bounds, else `NULL`), splits options with `split_options3` into a
`Plot3DSampleOpts` bundle and an evaluated pass-through array, and accepts a
single surface or a `List` of surfaces. `build_surface_primitives` samples each
surface on a **uniform `n x n` grid** (`n = PlotPoints`) with the body
auto-compiled once by `autocompile_new(body, {x, y}, 2)` (interpreter fallback
per point). Refinement is *not* a quadtree: an ordered 1-D bisection has no
crack-free 2-D analogue, so while `surface_is_flat` fails — the mid-cell value
against the bilinear interpolant of the four corners, to `FLAT_TOL3D = 0.0025` of
the robust z-span — the **whole grid doubles** (`n *= 2`), up to `MaxRecursion`
levels and a hard cap of 200 points/axis, staying uniform (hence crack-free) at
the cost of global over-refinement. Each fully valid cell becomes one 4-vertex
`Polygon[{p00, p10, p11, p01}]`. The clipper bisects a change in sample
validity along a cell side using the same function evaluator and region
predicate as the sampler. It retains the interior endpoint and checks for
continuing height growth before emitting the partial polygon. The same
vertices supply the outline and the ends of interpolated mesh runs. When an
edge lands on a grid line, its retained neighbor supplies the outline. A
one-step rounding error at a corner is snapped to the grid sample. If three
retained corners would form a triangle with both cuts at those corners, an
interior sample checks that the triangle contains real surface. Extra samples
can run user code. A callback that throws or aborts stops sampling, releases
the unfinished geometry and restores both iterator bindings. An
isolated non-real sample or a divergent height leaves the cell open. A single
surface with no `ColorFunction`/`PlotStyle` gets an implicit `"Viridis"` height
gradient; multi-surface uses `palette_color`; an explicit `PlotStyle` colour
renders solid. Within a body, the faces, mesh and outline have separate
list scopes when a directive could carry over to the next group. Plain
opaque colours replace one another and keep the flat form. The result is an inert `Graphics3D[prims, opts...]`.

**Data structures.** `Plot3DSampleOpts`; `Plot3DEvalCtx` (`varx`, `vary`,
`body`, `RegionFunction`, `AutoCompiled*`); `GridPt` recording the sample, function validity,
region acceptance and adjacent cell state, `ClipPt {x, y, z;
is_crossing}` for the boundary-clipped polygons. There is no `$PlotResample`
analogue — the 3-D window orbits a fixed mesh rather than re-sampling.

**Complexity / limits.** `O(n^2)` evaluations per refinement level, `n` doubling
to at most 200/axis, plus one centre evaluation per cell for the flatness test;
default grid `PlotPoints = 25`, `MaxRecursion = 2`, `Mesh -> Automatic` (15 lines in each direction),
`BoxRatios -> {1, 1, 0.4}`, `Axes -> True`. The global refinement means one
locally wiggly patch forces the entire grid finer.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Automatic](../../expression-information/Automatic/), [Line](../../graphics/Line/), [All](../../expression-information/All/), [None](../../expression-information/None/), [Show](../../graphics/Show/), [PlotRange](../../graphics/PlotRange/), [Plot](../../graphics/Plot/), [HoldAll](../../expression-information/HoldAll/)

- Source: [`src/graphics/plot3d.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot3d.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_implicit3d.c`](https://github.com/stblake/mathilda/blob/main/tests/test_implicit3d.c)

## Notes & additional examples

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
