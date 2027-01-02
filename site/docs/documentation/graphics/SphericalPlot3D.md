# SphericalPlot3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SphericalPlot3D[r, {t, tmin, tmax}, {p, pmin, pmax}]`**

Plot radius r at polar angle t from +z and azimuth p from +x toward +y. A list of radii gives several surfaces in one Graphics3D. Options and sampling as for ParametricPlot3D.

**`SphericalPlot3D[r], SphericalPlot3D[r, t, p] (with or without options)`**

Use the canonical ranges {t, 0, Pi}, {p, 0, 2 Pi} (SphericalPlot3D\`EstimatePlotRange).

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Constant distance from the origin: a sphere

```mathematica
In[1]:= SphericalPlot3D[1, {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> 15]
Out[1]= -Graphics-
```

A cardioid of revolution

```mathematica
In[2]:= SphericalPlot3D[1 + Cos[t], {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> 20, Mesh -> None]
Out[2]= -Graphics-
```

Five bumps around the equator

```mathematica
In[3]:= SphericalPlot3D[1 + Sin[5 p] Sin[t]^5/3, {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> {12, 31}, Mesh -> None, ColorFunction -> "Plasma"]
Out[3]= -Graphics-
```

Smaller ranges give a part of the sphere

```mathematica
In[4]:= SphericalPlot3D[1, {t, 0, Pi/2}, {p, 0, 3 Pi/2}, PlotPoints -> 13]
Out[4]= -Graphics-
```

Two surfaces, cut open

```mathematica
In[5]:= SphericalPlot3D[{1, 2}, {t, 0, Pi}, {p, 0, Pi}, PlotPoints -> 11, PlotStyle -> {Red, Blue}]
Out[5]= -Graphics-
```

The size of a spherical harmonic

```mathematica
In[6]:= SphericalPlot3D[Abs[SphericalHarmonicY[2, 0, t, p]], {t, 0, Pi}, {p, 0, 2 Pi}, PlotPoints -> 21, Mesh -> None]
Out[6]= -Graphics-
```

Without ranges the whole sphere is used

```mathematica
In[7]:= SphericalPlot3D[1, t, p, PlotPoints -> 11]
Out[7]= -Graphics-
```

A sphere of radius 2

```mathematica
In[8]:= AbsoluteOptions[SphericalPlot3D[2, {t, 0, Pi}, {p, 0, 2 Pi}], PlotRange]
Out[8]= {PlotRange -> {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}}}
```

## Algorithm

parametricplot3d.c — ParametricPlot3D[body, {t, tmin, tmax}, opts...]

```text
                    — ParametricPlot3D[body, {t, tmin, tmax}, {u, umin, umax}, opts...]
```

HoldAll: the body and all iterator specs are unevaluated when received.

One-iterator form:

```text
  body must evaluate to {x, y, z} for each t. Single body or
  {body1, body2,...} (list of bodies) for multi-curve.
  Adaptive 3D sampling with a Euclidean chord-deviation test in (x,y,z) space.
  Three interior probes per interval prevent aliasing against periodic curves.
  Output: Graphics3D[{Line[...], ...}, opts].
```

Two-iterator form:

```text
  body evaluates to {x, y, z} for each (t, u) pair.
  Samples a PlotPoints x PlotPoints grid and builds Polygon[] quads,
  like Plot3D but driven by a parametric mapping instead of f(x,y).
  Output: Graphics3D[{Polygon[...], ...}, opts].
```

In both forms the body can be any expression that evaluates to a 3-element numeric list: a literal {fx, fy, fz}, or a computed form, as long as the result has head List and exactly three finite-real elements. ColorFunction receives scaled (x,y,z) coordinates (spatial, not parameter), identical to Plot3D's convention. "Rainbow" sweeps hue over the z-extent.

## Implementation notes

**Algorithm.** `builtin_sphericalplot3d` in `src/graphics/parametricplot3d.c` rewrites the radius as Cartesian
coordinates with `spherical_profile`, `r {Sin[t] Cos[p], Sin[t] Sin[p], Cos[t]}`, for each radius in a list. When
the angles are given as plain symbols it uses 0 to Pi and 0 to 2 Pi. `coordinate_surface` then calls the
surface sampler of `ParametricPlot3D`, which evaluates the coordinates on a uniform grid, compiled when
possible, and turns every cell with four real corners into a `Polygon`.

**Data structures.** The rewritten body is an ordinary expression. Samples are an `n1` by `n2` array of machine
points. The result is a `Graphics3D` object; with several radii each surface has its own sublist and
palette colour.

**Complexity / limits.** `n1 n2` evaluations of the three coordinates for each surface, 625 at the default 25
points per angle, without refinement. The equal steps in angle make small cells near the poles and large
ones at the equator. All options are those of `ParametricPlot3D`; `MaxRecursion` has no effect on surfaces.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Graphics3D](../../graphics/Graphics3D/)

- Source: [`src/graphics/parametricplot3d.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/parametricplot3d.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_plot3d_styles.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot3d_styles.c)
- Tests: [`tests/test_plot_range_discrete.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot_range_discrete.c)

## Notes & additional examples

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
