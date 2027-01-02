# RevolutionPlot3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RevolutionPlot3D[f, {t, tmin, tmax}]`**

Revolve {t, 0, f} about the z axis through a full turn. A pair gives {x, z}, a triple gives {x, y, z}. A list of profiles draws several surfaces.

**`RevolutionPlot3D[f, {t, tmin, tmax}, {p, pmin, pmax}]`**

Use the given angle range in radians. RevolutionAxis accepts "X", "Y", "Z" or a nonzero direction vector. Other options as for ParametricPlot3D.

**`RevolutionPlot3D[f], RevolutionPlot3D[f, t] (with or without options)`**

Choose the profile range with RevolutionPlot3D\`EstimatePlotRange.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A parabola turned about the z axis

```mathematica
In[1]:= RevolutionPlot3D[x^2, {x, 0, 1}, PlotPoints -> 15]
Out[1]= -Graphics-
```

A profile {x, z}: the circle gives a torus

```mathematica
In[2]:= RevolutionPlot3D[{2 + Cos[t], Sin[t]}, {t, 0, 2 Pi}, PlotPoints -> 20, Mesh -> None]
Out[2]= -Graphics-
```

A second range limits the angle: half a turn

```mathematica
In[3]:= RevolutionPlot3D[x^2, {x, 0, 1}, {p, 0, Pi}, PlotPoints -> 15]
Out[3]= -Graphics-
```

The same curve turned about the x axis

```mathematica
In[4]:= RevolutionPlot3D[x^2, {x, 0, 1}, RevolutionAxis -> "X", PlotPoints -> 15]
Out[4]= -Graphics-
```

Two curves in one picture

```mathematica
In[5]:= RevolutionPlot3D[{{Sqrt[x]}, {x^2}}, {x, 0, 1}, PlotPoints -> 11]
Out[5]= -Graphics-
```

A vase, coloured by height

```mathematica
In[6]:= RevolutionPlot3D[{1 + Sin[t]/3, t}, {t, 0, 9}, PlotPoints -> 20, Mesh -> None, ColorFunction -> "Viridis"]
Out[6]= -Graphics-
```

A half sphere with 4 circles and 8 meridians

```mathematica
In[7]:= RevolutionPlot3D[Sqrt[1 - x^2], {x, 0, 1}, PlotPoints -> 11, PlotStyle -> Directive[Green, Opacity[0.5]], Mesh -> {4, 8}]
Out[7]= -Graphics-
```

A cone of radius 2 between the heights 1 and 3

```mathematica
In[8]:= AbsoluteOptions[RevolutionPlot3D[3 - x, {x, 0, 2}, PlotPoints -> 21], PlotRange]
Out[8]= {PlotRange -> {{-2.0, 2.0}, {-2.0, 2.0}, {1.0, 3.0}}}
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

**Algorithm.** `builtin_revolutionplot3d` in `src/graphics/parametricplot3d.c` first brings the profile to the
form `{x, y, z}`: a single function `f` becomes `{x, 0, f}` and a pair becomes `{fx, 0, fz}`. `rotate_profile`
multiplies it by the symbolic matrix `RotationMatrix[p, axis]`, which gives a surface with the two parameters
t and p. `coordinate_surface` passes this to the sampler of `ParametricPlot3D`, which evaluates the
three coordinates on a uniform grid, with compiled functions when possible, and makes one four-sided `Polygon`
for each cell whose corners are all real. `revolution_axis` reads the axis.

**Data structures.** The rotated profile is an ordinary expression. The samples are an array of machine
points, `n1` by `n2`. The result is a `Graphics3D` object with the faces and the mesh lines.

**Complexity / limits.** `n1 n2` evaluations of the three coordinates, 625 at the default 25 points per
direction, without refinement. Cells with a corner that is not real are left out, so the edge of a
domain can look ragged. An axis that cannot be read gives `RevolutionPlot3D::axis` and the z axis is used.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Graphics3D](../../graphics/Graphics3D/), [RevolutionAxis](../../graphics/RevolutionAxis/)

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
| `RevolutionAxis` | `{0, 0, 1}` | the axis of rotation: `"X"`, `"Y"`, `"Z"` or a vector `{a, b, c}` |

### Notes

`RevolutionPlot3D[f, {x, xmin, xmax}]` turns the curve `z = f(x)` about the z axis.
`RevolutionPlot3D[{fx, fz}, {t, ...}]` turns a parametric curve in the x-z plane, and `{fx, fy, fz}` a curve in
space. A last range `{p, pmin, pmax}` limits the angle, in radians; the default is a full turn.

To plot several heights, wrap each in a list, `{{f1}, {f2}}`, because `{f1, f2}` means one parametric profile.
`SphericalPlot3D` gives the distance from the origin as a function of two angles instead.
