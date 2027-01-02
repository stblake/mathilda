# ParametricPlot3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ParametricPlot3D[{fx, fy, fz}, {t, tmin, tmax}, opts...]`**

Adaptively samples the parametric 3D space curve (fx(t), fy(t), fz(t)) over \[tmin, tmax\] and returns a Graphics3D\[...\] object (auto-displayed in an orbit-camera window). The body may be any expression that evaluates to a 3-element {x,y,z} list. Multiple curves: ParametricPlot3D\[{{fx1,fy1,fz1}, ...}, {t,...}\]. ParametricPlot3D\[{fx, fy, fz}\], \[{fx, fy, fz}, t\] and \[{fx, fy, fz}, u, v\] (with or without options) choose the parameter ranges with ParametricPlot3D\`EstimatePlotRange.

**`ParametricPlot3D[{fx, fy, fz}, {t, tmin, tmax}, {u, umin, umax}, opts...]`**

Two-iterator form: samples a PlotPoints x PlotPoints grid of (t,u) pairs, maps each to {x,y,z}, and emits Polygon\[\] quads — a parametric 3D surface patch. Options: PlotPoints (initial sample count/grid size, default 25), MaxRecursion (adaptive refinement depth for curves, default 6), MaxPlotPoints (overall point cap, default Infinity), Mesh (All/True: overlays sample dots for curves or grid lines for surfaces; default None), PlotLegends (Automatic/"Expressions"/{labels...}), ColorFunction ("Rainbow" or f\[x,y,z\] receiving scaled spatial coords, or f\[x,z\] / f\[z\] for height-based coloring), ColorFunctionScaling (default True), RegionFunction (f\[x,y,z\] mask; falls back to f\[x,y\] forms), PlotStyle, Axes, PlotRange, AxesLabel, PlotLabel, Background, ImageSize (all passed through to Graphics3D). Lighting -\> None disables shading (flat colors); default is Automatic (Lambertian shading, same as Plot3D).

## Examples (19)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= ParametricPlot3D[{Cos[t], Sin[t], t/5}, {t, 0, 4 Pi}]
Out[1]= -Graphics-

In[2]:= ParametricPlot3D[{Sin[2 t] Cos[t], Sin[2 t] Sin[t], Cos[t]}, {t, 0, 2 Pi}]
Out[2]= -Graphics-

In[3]:= ParametricPlot3D[{{Cos[t], Sin[t], 0}, {Cos[t], 0, Sin[t]}}, {t, 0, 2 Pi}]
Out[3]= -Graphics-

In[4]:= ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}, {u, 0, 2 Pi}, {v, 0, Pi}]
Out[4]= -Graphics-

In[5]:= ParametricPlot3D[{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u], Sin[v]}, {u, 0, 2 Pi}, {v, 0, 2 Pi}]
Out[5]= -Graphics-

In[6]:= ParametricPlot3D[{{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}, {2 Cos[u] Sin[v], 2 Sin[u] Sin[v], 2 Cos[v]}}, {u, 0, 2 Pi}, {v, 0, Pi}]
Out[6]= -Graphics-
```

### Options (4)

```mathematica
In[7]:= ParametricPlot3D[{Cos[t], Sin[t], t/5}, {t, 0, 4 Pi}, ColorFunction -> "Rainbow"]
Out[7]= -Graphics-

In[8]:= ParametricPlot3D[{Cos[t], Sin[t], t/5}, {t, 0, 4 Pi}, Mesh -> All]
Out[8]= -Graphics-

In[9]:= ParametricPlot3D[{u Cos[v], u Sin[v], u}, {u, 0, 2}, {v, 0, 2 Pi}, ColorFunction -> "Rainbow", Mesh -> All]
Out[9]= -Graphics-

In[10]:= ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}, {u, 0, 2 Pi}, {v, 0, Pi}, Lighting -> None]
Out[10]= -Graphics-
```

### Applications (9)

One parameter gives a curve: a helix

```mathematica
In[11]:= ParametricPlot3D[{Cos[t], Sin[t], t/5}, {t, 0, 4 Pi}]
Out[11]= -Graphics-
```

Two parameters give a surface: the unit sphere

```mathematica
In[12]:= ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}, {u, 0, 2 Pi}, {v, 0, Pi}, PlotPoints -> 17]
Out[12]= -Graphics-
```

A torus, with more points the long way round

```mathematica
In[13]:= ParametricPlot3D[{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u], Sin[v]}, {u, 0, 2 Pi}, {v, 0, 2 Pi}, PlotPoints -> {25, 13}]
Out[13]= -Graphics-
```

Two curves

```mathematica
In[14]:= ParametricPlot3D[{{Cos[t], Sin[t], t}, {Cos[t], Sin[t], -t}}, {t, 0, 2 Pi}, PlotStyle -> {Red, Blue}]
Out[14]= -Graphics-
```

A trefoil knot coloured by height

```mathematica
In[15]:= ParametricPlot3D[{(2 + Sin[3 t]) Cos[2 t], (2 + Sin[3 t]) Sin[2 t], Cos[3 t]}, {t, 0, 2 Pi}, ColorFunction -> "Viridis"]
Out[15]= -Graphics-
```

A Moebius strip

```mathematica
In[16]:= ParametricPlot3D[{(1 + v/2 Cos[u/2]) Cos[u], (1 + v/2 Cos[u/2]) Sin[u], v/2 Sin[u/2]}, {u, 0, 2 Pi}, {v, -1, 1}, PlotPoints -> {31, 5}, Mesh -> None]
Out[16]= -Graphics-
```

Chosen grid lines on a see-through surface

```mathematica
In[17]:= ParametricPlot3D[{u, v, u v}, {u, -1, 1}, {v, -1, 1}, PlotPoints -> 11, Mesh -> {3, 3}, MeshStyle -> Red, PlotStyle -> Opacity[0.5]]
Out[17]= -Graphics-
```

Only the part below z = 1

```mathematica
In[18]:= ParametricPlot3D[{u, v, u^2 + v^2}, {u, -1, 1}, {v, -1, 1}, PlotPoints -> 15, RegionFunction -> Function[{x, y, z}, z < 1]]
Out[18]= -Graphics-
```

Mesh points at given parameter values

```mathematica
In[19]:= ParametricPlot3D[{t, t^2, t^3}, {t, 0, 2}, Mesh -> {{0.5, 1}}][[1, -1]]
Out[19]= Point[{{0.5, 0.25, 0.125}, {1.0, 1.0, 1.0}}]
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

**Algorithm.** `builtin_parametricplot3d` is `HoldAll` and mirrors
`ParametricPlot` one dimension up: one iterator is a **space curve**, two is a
**surface patch**. The body must evaluate to a 3-element list of finite reals;
`Param3DEvalCtx` holds an `ac[3]` compiled triple (`param3d_ctx_compile`,
all-or-nothing on a literal 3-element `List`) with the interpreter fallback
`eval_body_xyz`. `RegionFunction` is evaluated by `eval_region3d`, which tries
`f[x, y, z]` first and falls back to `f[x, y]` when that is non-Boolean. The
curve form (`build_param3d_curve` → `param3d_sample`) uses the same three-probe
adaptive bisection with a Euclidean deviation test in `(x, y, z)` normalised by
the 3-D bounding-box diagonal, at the looser tolerance `PARAM3D_FLAT_TOL =
0.0025`; it emits `Line[...]` runs broken at invalid samples. The surface form
(`build_param3d_surface`) samples a uniform `n x n` `(t, u)` grid and emits one
`Polygon[{p00, p10, p11, p01}]` per all-valid cell, with no adaptivity.
`ColorFunction` receives **scaled spatial** coordinates `{xs, ys, zs}` (not the
parameters), scaled over the sampled xyz bounding box — the same convention as
`Plot3D`, so `"Rainbow"` sweeps hue over the z-extent. A `List`-of-`List`s body
is the multi-object form, each in a plain `palette_color`. The result is an inert
`Graphics3D[prims, opts...]`.

**Data structures.** `Param3DEvalCtx` (iterator vars, body, `ac[3]`,
`RegionFunction`); growing sample buffers for the curve; the option bundle from
`split_options_param3d`.

**Complexity / limits.** `PlotPoints` default **25** for both forms,
`MaxRecursion = 6` for the curve; the surface grid is uniform (a cell with any
invalid corner is dropped). `AspectRatio` is silently discarded (meaningless for
the orbit camera); default `Axes -> True`, `PlotStyle` colour
`RGBColor[0.4, 0.7, 1.0]`. Unlike the 2-D head, multi-object 3-D plots use plain
palette colours with no per-object style scoping.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Automatic](../../expression-information/Automatic/), [All](../../expression-information/All/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [Plot3D](../../graphics/Plot3D/), [None](../../expression-information/None/)

- Source: [`src/graphics/parametricplot3d.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/parametricplot3d.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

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
