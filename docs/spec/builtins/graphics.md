# Graphics

A 2D graphics engine modeled on the reference's: symbolic primitives compose
into a `Graphics[...]` object, which is rendered in an interactive window
via a Raylib backend. Rendering is owned by the REPL "front end": **any
top-level result whose head is `Graphics` is auto-displayed**, just as
the reference's notebook front end does. `Show[]` and `Plot[]` therefore
simply build and return a `Graphics[...]` object -- the window is opened by
the REPL when that object is the output, so `g // Graphics`, `Show[g]` and
`Plot[...]` all render through one path. A trailing `;` (whose result is
`Null`) suppresses the window. The textual `Out[n]=` line still shows the
`-Graphics-` placeholder, matching the reference's behavior outside a
notebook.

Requires Raylib (a system library, autodetected via `pkg-config` at build
time -- `brew install raylib` on macOS, `apt install libraylib-dev` on
Debian/Ubuntu). When Raylib isn't available, the build still succeeds;
`Show`/`Plot` print a one-line message instead of opening a window.

A small 3D extension lives alongside this: `Plot3D[]` builds a
`Graphics3D[...]` object (rendered with an orbit camera) the same way `Plot[]`
builds a `Graphics[...]`, reusing the same primitive heads (`Polygon`, `Line`,
color directives) with 3-coordinate `{x,y,z}` points instead of 2-coordinate
`{x,y}` ones -- see `Graphics3D` and `Plot3D` below.

---

## Feature summary

### Animation

| Function | Purpose | Key options |
|----------|---------|-------------|
| [`Animate`](#animate) | Animate any expression over a parameter range in an interactive window | `AnimationDirection`, `AnimationRate`, `AnimationRepetitions`, `AnimationRunning`, `AppearanceElements`, `DefaultDuration`, `ControlPlacement`, `RefreshRate` |
| [`Manipulate`](#manipulate) | Interactively vary one or more parameters (sliders and discrete button sets) driving any expression | — |

Function plots also accept exact real samples returned by user functions.
For example, `f[x_] := Pi; Plot[f[t], {t, 0, 1}]` draws a horizontal line
at `N[Pi]`. An unresolved function call still leaves a gap.
Real-valued sampling accepts an imaginary remainder of at most
`10^-14` times the magnitude of the real part. For example,
`Plot[x + 1.*^-17 I, {x, 0, 1}]` draws a curve. A purely imaginary
nonzero sample is still excluded.

### 2D plotters

| Function | Purpose | Key options |
|----------|---------|-------------|
| [`Plot`](#plot) | Adaptive function curve(s) of one variable | `PlotPoints`, `MaxRecursion`, `Filling`, `ColorFunction`, `RegionFunction`, `Exclusions`, `ScalingFunctions` |
| [`DiscretePlot`](#discreteplot) | Sample a function on an iterator | `Joined`, `Filling`, `FillingStyle`, `PlotStyle`, `PlotLegends` |
| [`ListPlot`](#listplot) | Scatter / line plot of discrete data | `Joined`, `Filling`, `DataRange`, `PlotStyle`, `ScalingFunctions` |
| [`ParametricPlot`](#parametricplot) | Parametric curves `{fx(t), fy(t)}` (1-iter) or surfaces `{fx(t,u), fy(t,u)}` (2-iter) | `ColorFunction`, `RegionFunction`, `Mesh` |
| [`PolarPlot`](#polarplot) | Polar curve `r(θ)` | `ColorFunction`, `PlotStyle`, `RegionFunction` |
| [`RegionPlot`](#regionplot) | Fill the part of a rectangle satisfying a predicate | `PlotPoints`, `PlotStyle`, `BoundaryStyle`, `MaxRecursion`, `Mesh` |
| [`ContourPlot`](#contourplot) | Iso-contour lines / filled contours of `f(x,y)` | `Contours`, `ContourStyle`, `ContourShading`, `ColorFunction`, `ContourLabels`, `ScalingFunctions` |
| [`DensityPlot`](#densityplot) | Heatmap of `f(x,y)` | `ColorFunction`, `ColorFunctionScaling`, `RegionFunction`, `PlotLegends`, `ScalingFunctions` |
| [`ArrayPlot`](#arrayplot) | Grid heatmap of a literal 2D array (no interpolation) — also a raw pixel-grid renderer for a matrix of colours | `ColorFunction`, `ColorFunctionScaling`, `Mesh`, `PlotLegends` |
| [`ComplexPlot`](#complexplot) | Domain-colouring of a complex function `f(z)` | `PlotPoints`, `ColorFunction`, `ColorFunctionScaling`, `RegionFunction`, `PlotLegends` |
| [`VectorPlot`](#vectorplot) | Arrow grid for a 2D vector field | `VectorPoints`, `VectorScale`, `VectorStyle`, `ColorFunction`, `RegionFunction`, `ScalingFunctions` |
| [`StreamPlot`](#streamplot) | Evenly-spaced RK4 streamlines of a 2D vector field | `StreamPoints`, `StreamScale`, `StreamStyle`, `ColorFunction`, `RegionFunction`, `ScalingFunctions`, `StreamAnimate` |
| [`BarChart`](#barchart) | Vertical bar chart for categorical / grouped data | `ChartStyle`, `ChartLabels`, `BarSpacing` |
| [`Histogram`](#histogram) | Frequency histogram with flexible bin specs | `ChartStyle`, `BarSpacing`; bin: `k`, `{step}`, `{min,max,step}` |

### 3D plotters

| Function | Purpose | Key options |
|----------|---------|-------------|
| [`ContourPlot3D`](#contourplot3d) | Implicit surfaces in a box | `Contours`, `ContourStyle`, `PlotPoints`, `MaxRecursion`, `Mesh` |
| [`RegionPlot3D`](#regionplot3d) | Boundary of a region in a box | `PlotStyle`, `PlotPoints`, `MaxRecursion`, `Mesh` |
| [`Plot3D`](#plot3d) | Surface plot of `f(x,y)` with orbit camera | `PlotPoints`, `Mesh`, `ColorFunction`, `RegionFunction`, `Lighting`, `BoxRatios` |
| [`ParametricPlot3D`](#parametricplot3d) | Parametric space curves or surfaces in 3D | `ColorFunction`, `RegionFunction`, `Mesh`, `BoundaryStyle` |
| [`RevolutionPlot3D`](#revolutionplot3d) | Rotate one or more profiles about an axis | `RevolutionAxis`, `ParametricPlot3D` options |
| [`SphericalPlot3D`](#sphericalplot3d) | Plot radii over polar and azimuthal angles | `ParametricPlot3D` options |
| [`ComplexPlot3D`](#complexplot3d) | 3D surface `height=|f(z)|`, `color=Arg(f(z))` | `PlotPoints`, `ColorFunction`, `ColorFunctionScaling`, `RegionFunction`, `PlotLegends`, `Lighting` |

### Shared option cross-reference

| Option | Supported by |
|--------|-------------|
| `PlotRange` | all plotters (auto-embedded; user can override) |
| `PlotPoints` | all function plotters |
| `PlotStyle` | `Plot`, `ListPlot`, `ParametricPlot`, `PolarPlot`, `Plot3D`, `ParametricPlot3D` |
| `PlotLegends` | `Plot`, `ListPlot`, `DensityPlot`, `ArrayPlot`, `ContourPlot`, `StreamPlot` |
| `PlotLabel` | all (pass-through to `Graphics`/`Graphics3D`) |
| `ColorFunction` | `Plot`, `ParametricPlot`, `PolarPlot`, `Plot3D`, `ParametricPlot3D`, `DensityPlot`, `ArrayPlot`, `ContourPlot`, `VectorPlot`, `StreamPlot` |
| `ColorFunctionScaling` | same set as `ColorFunction` |
| `RegionFunction` | `Plot`, `ParametricPlot`, `Plot3D`, `ParametricPlot3D`, `DensityPlot`, `ContourPlot`, `VectorPlot`, `StreamPlot` |
| `Filling` / `FillingStyle` | `Plot`, `ListPlot` |
| `ScalingFunctions` | `Plot`, `ListPlot`, `DensityPlot`, `ContourPlot`, `VectorPlot`, `StreamPlot` |
| `AspectRatio` | all 2D plotters (default `1/GoldenRatio` for Plot/ListPlot, `Automatic` -- equal x/y unit length -- for ParametricPlot/PolarPlot, `1` for field plots) |
| `Axes` / `AxesLabel` / `AxesStyle` | all plotters (pass-through) |
| `Frame` / `FrameLabel` / `FrameStyle` | all plotters (pass-through) |
| `GridLines` / `GridLinesStyle` | all plotters (pass-through) |
| `Background` / `ImageSize` | all plotters (pass-through) |

### One option grammar (`src/graphics/graphics_options.c`)

Every plotter reads the shared options through one parser, so the same
spellings work everywhere (design: `docs/design/graphics_options.md`):

| Option | Accepted values |
|---|---|
| `PlotRange` | `Automatic`, `All`, `Full`, `s` (`{-s, s}` on the dependent axes of `Plot`/`ListPlot`/`Plot3D`, on every axis of a `Graphics`, `ParametricPlot`, `ParametricPlot3D`), `{min, max}` (the last axis; either end may be `Automatic`), `{spec_x, spec_y[, spec_z]}` with each axis `Automatic`/`All`/`Full`/`{min, max}`/`s`. A plot stores a numeric value resolved, `{{xmin, xmax}, {ymin, ymax}[, {zmin, zmax}]}`; a symbolic one as given. An invalid value is `General::prng` and dropped. |
| `PlotPoints` | `n >= 2`, `Automatic`, `{n1, n2, ...}`; a list shorter than the sampling variables takes the default for the rest; an invalid value is `head::ppts` and the call stays unevaluated |
| `MaxRecursion` | `n >= 0` (at most 15) or `Automatic` (the default) |
| `Mesh` | `None`/`False`, `True`/`All` (every sample row / point), `Full` (the initial grid), `Automatic`, `n` (n equally spaced), `{n1, n2}`, `{{p...}, {q...}}`, mixed `{n, {q...}}`; a surface draws lines of constant parameter, a curve points; an invalid value is `Mesh::ilevels` and the default |
| `MeshStyle` | the style of the mesh lines or points |
| `Filling` | `Axis`, `Bottom`, `Top`, `y`, `{i -> target}`, `{i -> {target, style}}` (only the curves listed) |
| `FillingStyle` | a style, or a list cycled over the curves; the style inside `{target, style}` wins |

**Checking `PlotStyle`.** `Plot`, `ListPlot`, `ParametricPlot`, `ParametricPlot3D` and `PolarPlot` check the evaluated value once (PR #296). Every entry of a list, at any depth, must be a colour, a graphics directive (`Thickness[...]`, `Dashing[...]`, `Opacity[...]`, `EdgeForm[...]` and so on), `Thick`/`Thin`/`Dashed`/`Dotted`/`DotDashed`, `Automatic` or `None`. Otherwise the option gives `General::plsty` and is ignored, so every curve and its legend use the default styles. Inside `Directive`, unsupported entries are dropped silently and the rest kept: `Directive[Red, .015]` is red.

**What a plot stores.** Styles go on the primitives: a 3D plot's `PlotStyle`
heads its surface's or curve's own primitives and is not an option of the
`Graphics3D` (2D `Plot`/`ListPlot` keep `PlotStyle` as a renderer hint for
the zoom re-sampler, which `Show` bakes into the plot's scope). Options the
user gave are stored resolved where their meaning depends on the plot
(`PlotRange`); defaults stay implicit and `PlotRange[g]` /
`AbsoluteOptions[g]` resolve them on demand.

When a numeric range is resolved, the plot also records `PlotRangePadding`
unless supplied explicitly. For example, `PlotRange -> {0, 1}` on a
`Plot` leaves a `Scaled[0.02]` margin at each horizontal end and zero
vertical margin. Giving both axes explicitly leaves zero on all sides.

### Primitives

| Primitive | Description |
|-----------|-------------|
| `Point[{x,y}]` / `Point[{{x1,y1},…}]` | Point(s) |
| `Line[{{x1,y1},…}]` | Polyline |
| `Arrow[{{x1,y1},{x2,y2}}]` | Directed line segment with arrowhead |
| `Circle[{x,y}, r]` | Circle outline |
| `Disk[{x,y}, r]` | Filled disk |
| `Rectangle[{x1,y1},{x2,y2}]` | Axis-aligned filled rectangle |
| `Polygon[{{x1,y1},…}]` | Filled polygon (any winding order) |
| `Text[expr, {x,y}]` | String / expression label (system sans-serif font) |

### Style directives

| Directive | Effect |
|-----------|--------|
| `RGBColor[r,g,b]` / `RGBColor[r,g,b,a]` | Set fill/stroke color |
| `GrayLevel[g]` / `GrayLevel[g,a]` | Grayscale color |
| `Hue[h]` / `Hue[h,s,b]` / `Hue[h,s,b,a]` | HSB color |
| `CMYKColor[c,m,y,k]` | CMYK color |
| `Opacity[a]` | Fill opacity `[0,1]` |
| `Thickness[r]` / `AbsoluteThickness[d]` / `Thick` / `Thin` | Line width: fraction of the plot width / points |
| `PointSize[d]` / `AbsolutePointSize[d]` | Point diameter: fraction of the plot width / points |
| `Dashing[{r1, r2, ...}]` / `AbsoluteDashing[...]` / `Dashed` / `Dotted` / `DotDashed` | Dashed lines |
| `Directive[g1, g2, ...]` | Several directives as one (e.g. a `PlotStyle`) |
| `Lighter[c]` / `Lighter[c, f]` / `Darker[c]` / `Darker[c, f]` | `c` blended a fraction `f` (default `1/3`) towards White / Black |
| 24 named constants | `Red`, `Blue`, `Green`, `Black`, `White`, `Gray`, `Orange`, `Purple`, … |

### ColorFunction ramps (built-in named strings)

| Name | Aliases | Description |
|------|---------|-------------|
| `"BlueGreenYellow"` | — | dark blue → green → yellow (seven equally spaced RGB stops) |
| `"Viridis"` | — | Perceptually-uniform dark-purple → teal → green → yellow (**default**) |
| `"Magma"` | — | Black → purple → red → cream |
| `"Plasma"` | — | Indigo → magenta → orange → yellow |
| `"Inferno"` | — | Black → purple → red → yellow |
| `"Cividis"` | — | Colour-vision-deficiency-safe blue → grey → yellow |
| `"Haze"` | — | White → pink → blue → green → yellow → orange → red (Sam Blake's palette) |
| `"Jet"` | — | Classic MATLAB/matplotlib jet: dark blue → cyan → green → yellow → red |
| `"Cyclic"` | — | Soft cyclic phase colormap (cyan→green→yellow→red→magenta→blue→cyan); the **ComplexPlot default** |
| `"Rainbow"` | — | Full HSV sweep (hue 0→1) |
| `"Temperature"` | `"Thermal"` | Dark blue-purple → orange → bright yellow |
| `"CoolTones"` | `"Cool"` | Ice blue → cornflower → deep navy |
| `"WarmTones"` | `"Warm"` | Pale cream → amber → deep crimson |
| `"Greyscale"` | `"Grayscale"`, `"Grey"`, `"Gray"` | White → black |

### ScalingFunctions (axis transforms)

Available for `Plot`, `ListPlot`, `DensityPlot`, `ContourPlot`, `VectorPlot`, `StreamPlot`:

| Value | Transform | Tick labels |
|-------|-----------|-------------|
| `"Log"` | natural log (world = ln data) | decade + 2×, 5× sub-ticks |
| `"Log10"` | log base 10 | decade + 2×, 5× sub-ticks |
| `"Log2"` | log base 2 | decade + 2×, 5× sub-ticks |
| `"Reverse"` | negate (world = –data) | linear, reversed |
| `None` / `Automatic` | identity | standard linear |
| `{"sfx", "sfy"}` | per-axis | mixed |

---

## Graphics
`Options[Graphics]` gives the reference's defaults: `PlotRange -> All`,
`Background -> None`, and `{}` for `AxesStyle`, `FrameStyle`, `TicksStyle` and
`GridLinesStyle`.

A symbolic 2D graphics object.
- `Graphics[primitives]`: wraps a (possibly nested) list of primitives and
  style directives.
- `Graphics[primitives, opt1 -> val1, ...]`: as above, with rendering
  options (see `Show` below for the option list).
- Like `Point`/`Line`/etc., `Graphics` is an inert structural head -- it
  does not evaluate or validate its contents; rendering happens only when
  `Show[]`/`Plot[]` is called on it.

**Features**:
- `Protected`.
- Prints as `-Graphics-` (use `FullForm[]` to inspect the underlying
  expression).
- `Options[Graphics]` reports the rendering options the engine honours (the
  set read by the renderer's `gfx_options_parse`): `AspectRatio`, `Axes`,
  `AxesLabel`, `AxesOrigin`, `AxesStyle`, `Background`, `Epilog`, `Frame`,
  `FrameLabel`, `FrameStyle`, `FrameTicks`, `GridLines`, `GridLinesStyle`,
  `ImageSize`, `LabelStyle`, `PlotLabel`, `PlotRange`, `PlotRangePadding`,
  `PlotStyle`, `Prolog`, `RotateLabel`, `TicksStyle`. See `Show` below for
  each option's effect.

```mathematica
In[1]:= Graphics[{Point[{0, 0}]}]
Out[1]= -Graphics-

In[2]:= Options[Graphics, {Axes, PlotRange}]
Out[2]= {Axes -> False, PlotRange -> Automatic}

In[2]:= FullForm[Graphics[{Point[{0, 0}]}]]
Out[2]= Graphics[List[Point[List[0, 0]]]]
```

## Point
A graphics primitive.
- `Point[{x, y}]`: a single point.
- `Point[{{x1,y1}, {x2,y2}, ...}]`: a list of points.

## Line
A graphics primitive.
- `Line[{{x1,y1}, {x2,y2}, ...}]`: a polyline through the given points.
- `Line[{{{...}}, {{...}}}]`: several disjoint polylines.

## Rectangle
A graphics primitive: `Rectangle[{xmin,ymin}, {xmax,ymax}]` is an
axis-aligned filled rectangle.

## Circle
A graphics primitive: `Circle[{x,y}, r]` is a circle outline of radius `r`
centered at `{x,y}`. The radius and centre carry the reference's defaults:
`Circle[{x,y}]` is radius 1, and `Circle[]` is the unit circle at the
origin.

## Disk
A graphics primitive: `Disk[{x,y}, r]` is a filled disk of radius `r`
centered at `{x,y}`. As with `Circle`, `Disk[{x,y}]` is radius 1 and
`Disk[]` is the unit disk at the origin.

## Polygon
A graphics primitive: `Polygon[{{x1,y1}, {x2,y2}, ...}]` is a filled,
closed polygon through the given vertices, in either winding order --
clockwise and counter-clockwise vertex lists both fill correctly (the
renderer detects the winding via the shoelace formula and corrects it
before drawing, since the underlying triangle-fan fill is
winding-sensitive but `Polygon[]` itself, like the reference's, is not).

## Text
The PDF export draws any expression as its label (`Text[1/2, ...]`,
`Text[10^30, ...]`, a symbol), not only strings and machine numbers.

A graphics primitive: `Text[expr, {x,y}]` renders `expr` (a string,
number, or any expression -- non-strings are stringified the same way
`ToString[]` would) as text centered at `{x,y}`, drawn with a filled
sans-serif TrueType font (`src/graphics/label_font.c`) discovered from the
host system at window-open time -- Arial on macOS, Liberation Sans or
DejaVu Sans on Linux, Arial on Windows -- falling back to Raylib's embedded
default bitmap font when none of those are installed (guaranteed on a
minimal CI/Docker Linux image with no fonts at all). No font is vendored in
the repository, matching how Raylib/GMP-ECM/LAPACK/FLINT/PCRE2/FFTW are all
autodetected system dependencies rather than bundled. Every piece of text
in every Mathilda graphics window -- axis/tick labels, `Text[]`, legends,
toolbar chrome, and `Animate`/`Manipulate`'s own slider/button UI -- uses
this same font.

## RGBColor / GrayLevel / Opacity / Thickness / PointSize
`RGBColor["#RRGGBB"]` (also `#RRGGBBAA`, `#RGB`, `#RGBA`) reads a hex colour:
`RGBColor["#FF0000"]` is `RGBColor[1., 0., 0.]`. `GrayLevel[g, a]` is a gray
level with opacity `a`.

`RGBColor[{r, g, b}]` and `RGBColor[{r, g, b, a}]` evaluate to the flat
`RGBColor[r, g, b(, a)]`. `Opacity[a, color]` sets the colour as well as the
opacity, in the PDF export, the notebook JSON and the window renderer.
`Arrow[{line1, line2, ...}]` draws one arrow per point list; `Arrow[pts, s]` /
`Arrow[pts, {s1, s2}]` sets the arrow back `s` plot units from each end, and
`Arrow[BezierCurve[pts]]` follows the curve (composite Bezier segments of degree
up to 3), in the PDF export.

Style directives. Placed alongside primitives in a `Graphics[]` primitive
list, each affects every primitive that follows it (left to right) up to the
end of the enclosing `{...}` list, exactly like the reference's directive
semantics: a list is a directive scope, so `{{Red, Line[a]}, Line[b]}` draws
only the first line red. See also `Hue` and `CMYKColor` below, the
**Named color constants** section above for the 24 pre-defined color
symbols, and `Dashing` / `AbsoluteThickness` / `Directive` below.

- `RGBColor[r, g, b]` / `RGBColor[r, g, b, a]`: color, components in `[0,1]`.
- `GrayLevel[g]` / `GrayLevel[g, a]`: a shade of gray (0 = black, 1 = white).
- `Opacity[a]`: fill opacity in `[0,1]` (does not affect line alpha; use the
  4-argument `RGBColor`/`GrayLevel`/`Hue` forms for full RGBA control).
- `Thickness[r]`: lines (and `Circle` outlines) `r` times the plot width
  thick. `Thickness[Tiny|Small|Medium|Large]` are fixed widths.
- `PointSize[d]`: points whose **diameter** is `d` times the plot width, so a
  point keeps its on-page size whatever the coordinate range (a
  `PointSize[0.05]` dot over `0..2000` is as big as over `0..1`).
  `PointSize[Tiny|Small|Medium|Large]` are fixed sizes.
- The screen, PNG/JPEG and PDF back ends resolve these identically.

```mathematica
In[1]:= Graphics[{RGBColor[1, 0, 0], Point[{0, 0}], Line[{{0,0},{1,1}}]}]
Out[1]= -Graphics-

In[2]:= Graphics[{GrayLevel[0.3], Disk[{0, 0}], GrayLevel[0.8], Disk[{2, 0}]}]
Out[2]= -Graphics-

In[3]:= Graphics[{Blue, Opacity[0.5], Polygon[{{0,0},{1,0},{0.5,1}}],
                  Red,  Opacity[0.5], Polygon[{{0.5,0},{1.5,0},{1,1}}]}]
Out[3]= -Graphics-  (* two overlapping semi-transparent triangles *)
```

## Dashing / AbsoluteDashing / Dashed / Dotted / DotDashed
A pattern keeps up to 64 lengths (it used to be cut at 8).

Line-dash directives, honoured for `Line` (and the curves of `Plot`,
`ListLinePlot`, `ParametricPlot`, ...) on screen, in PNG/JPEG and in PDF.
- `Dashing[{r1, r2, ...}]`: alternate drawn and blank segments of lengths
  `r1, r2, ...` (fractions of the plot width), repeating along the whole
  polyline. `Dashing[r]` is `Dashing[{r, r}]`; `Dashing[{}]` is solid.
- `AbsoluteDashing[{d1, d2, ...}]`: the same with lengths in printer's points.
- The lengths may also be `Tiny`, `Small`, `Medium` or `Large`; a zero length
  draws a dot.
- `Dashed`, `Dotted` and `DotDashed` evaluate to `Dashing[{Small, Small}]`,
  `Dashing[{0, Small}]` and `Dashing[{0, Small, Small, Small}]`.

**Features**:
- Inert, `Protected` heads; `Dashed`/`Dotted`/`DotDashed` are `Protected`
  OwnValues, as in the reference.

```mathematica
In[1]:= Dashed
Out[1]= Dashing[{Small, Small}]

In[2]:= Dotted
Out[2]= Dashing[{0, Small}]

In[3]:= Graphics[{Dashed, Line[{{0, 0}, {1, 1}}]}]
Out[3]= -Graphics-
```

## AbsoluteThickness / AbsolutePointSize / Thick / Thin
Absolute-size style directives.
- `AbsoluteThickness[d]`: lines `d` printer's points thick (one point is one
  pixel in a raster export).
- `AbsolutePointSize[d]`: points of diameter `d` printer's points.
- `Thick` and `Thin` evaluate to `Thickness[Large]` and `Thickness[Tiny]`.

**Features**:
- Inert, `Protected` heads; `Thick`/`Thin` are `Protected` OwnValues.

```mathematica
In[1]:= Thick
Out[1]= Thickness[Large]

In[2]:= Thin
Out[2]= Thickness[Tiny]
```

## Directive
On a single curve or dataset, `Plot`, `ParametricPlot` and `ListPlot` combine
a flat list such as `PlotStyle -> {Red, Thick}` in order. A list of lists
or several curves selects one style per curve, cycling when needed.
A `PlotStyle` list of several styles is baked into each curve's primitives, and
the renderer and the PDF writer apply none of them as a base style -- so
`PlotStyle -> {Directive[Red, Thickness[0.02]], Directive[Blue]}` no longer
draws the blue curve at the red one's thickness.

- `Directive[g1, g2, ...]`: a single graphics directive combining the
  directives `gi` -- the usual way to give one curve several styles, e.g.
  `PlotStyle -> Directive[Red, Dashed, Thick]`.

**Features**:
- Inert, `Protected` head; its arguments evaluate (so `Red` becomes
  `RGBColor[1, 0, 0]`).

```mathematica
In[1]:= Directive[Red, Dashed]
Out[1]= Directive[RGBColor[1, 0, 0], Dashing[{Small, Small}]]
```

## Lighter / Darker
`Lighter[c, f]` is the colour `c` blended a fraction `f` (`0 <= f <= 1`) of the
way towards White; `Darker[c, f]` towards Black. `Lighter[c]` and `Darker[c]`
take `f = 1/3`. Attributes: `Protected`.

The blend is done in the colour's own space, with White/Black written in that
space, so the result keeps the input's head; every component `x` becomes
`x + f (t - x)`:

| Colour | White target | Black target |
|---|---|---|
| `RGBColor[r, g, b]` | `(1, 1, 1)` | `(0, 0, 0)` |
| `GrayLevel[g]` | `1` | `0` |
| `CMYKColor[c, m, y, k]` | `(0, 0, 0, 0)` | `(0, 0, 0, 1)` |
| `Hue[h, s, b]` (`Hue[h]` is `Hue[h, 1, 1]`) | `(h, 0, 1)`: hue kept | `(h, s, 0)`: hue and saturation kept |

A trailing opacity channel (`RGBColor[r, g, b, a]`, `GrayLevel[g, a]`,
`CMYKColor[c, m, y, k, a]`, `Hue[h, s, b, a]`) is carried through unchanged.
Exact input gives an exact result; if `f` or any component is an inexact real,
every component is numericalised (so an untouched `0` reads `0.`). A list of
colours is mapped over. A symbolic colour or fraction, or `f` outside `[0, 1]`,
leaves the call unevaluated. Since `Graphics[...]` evaluates its arguments,
`{Darker[Red], Line[...]}` holds an `RGBColor`.

```
In[1]:= Darker[Blue]
Out[1]= RGBColor[0, 0, 2/3]

In[2]:= Darker[RGBColor[0, 0, 1], 0.5]
Out[2]= RGBColor[0., 0., 0.5]

In[3]:= Lighter[Red]
Out[3]= RGBColor[1, 1/3, 1/3]

In[4]:= Lighter[{GrayLevel[1/2], Hue[0, 1, 1/2, 1/4]}, 1/2]
Out[4]= {GrayLevel[3/4], Hue[0, 1/2, 3/4, 1/4]}
```

## Tiny / Small / Medium / Large
Named sizes for the size directives: `Thickness[Large]`, `PointSize[Small]`,
`Dashing[{Small, Small}]`, ... Each back end maps them to fixed point sizes
(thickness 0.5/1/2/3 pt, point diameter 2/3/5/8 pt, dash length 2/4/7/12 pt).

```mathematica
In[1]:= Thickness[Large]
Out[1]= Thickness[Large]
```

## Named color constants

All 24 named color constants are protected `OwnValue`s that evaluate to an
`RGBColor[r,g,b]` or `GrayLevel[g]` literal. They are usable anywhere a
color literal is accepted: as a style directive inside a primitive list,
as the value of `PlotStyle`, `Background`, `FrameStyle`, `AxesStyle`,
`TicksStyle`, `GridLinesStyle`, `ColorFunction` return values, and so on.

Because `Graphics[...]` is not held, its arguments evaluate at construction
time — a bare `Red` inside a primitive list is immediately replaced by
`RGBColor[1, 0, 0]`. `Plot`/`ParametricPlot`/etc. are `HoldAll` but
evaluate each option value once before storing it on the result, so a
named color in any option (e.g. `PlotStyle -> Orange` or
`Epilog -> {Blue, Disk[{0,0}]}`) resolves identically.

All four color forms — `RGBColor`, `GrayLevel`, `Hue`, `CMYKColor` — are
recognised as style directives in both the Raylib CLI renderer and the
Plotly notebook frontend.

**Color table** (24 constants):

| Name | Evaluates to | Approx. swatch |
|---|---|---|
| `Black` | `GrayLevel[0]` | black |
| `White` | `GrayLevel[1]` | white |
| `Gray` | `GrayLevel[0.5]` | mid-gray |
| `LightGray` | `GrayLevel[0.85]` | pale gray |
| `Red` | `RGBColor[1, 0, 0]` | pure red |
| `Green` | `RGBColor[0, 1, 0]` | lime green |
| `Blue` | `RGBColor[0, 0, 1]` | pure blue |
| `Cyan` | `RGBColor[0, 1, 1]` | cyan |
| `Magenta` | `RGBColor[1, 0, 1]` | magenta |
| `Yellow` | `RGBColor[1, 1, 0]` | yellow |
| `Brown` | `RGBColor[0.6, 0.4, 0.2]` | brown |
| `Orange` | `RGBColor[1, 0.5, 0]` | orange |
| `Pink` | `RGBColor[1, 0.5, 0.5]` | pink |
| `Purple` | `RGBColor[0.5, 0, 0.5]` | purple |
| `LightRed` | `RGBColor[1, 0.85, 0.85]` | pale red |
| `LightGreen` | `RGBColor[0.88, 1, 0.88]` | pale green |
| `LightBlue` | `RGBColor[0.87, 0.94, 1]` | pale blue |
| `LightCyan` | `RGBColor[0.9, 1, 1]` | pale cyan |
| `LightMagenta` | `RGBColor[1, 0.9, 1]` | pale magenta |
| `LightYellow` | `RGBColor[1, 1, 0.85]` | pale yellow |
| `LightBrown` | `RGBColor[0.94, 0.91, 0.88]` | pale brown |
| `LightOrange` | `RGBColor[1, 0.9, 0.8]` | pale orange |
| `LightPink` | `RGBColor[1, 0.925, 0.925]` | pale pink |
| `LightPurple` | `RGBColor[0.94, 0.88, 0.94]` | pale purple |

```mathematica
(* Named colors evaluate to their literal form *)
In[1]:= Red
Out[1]= RGBColor[1, 0, 0]

In[2]:= Black
Out[2]= GrayLevel[0]

In[3]:= {Red, Green, Blue, Black, White, Gray}
Out[3]= {RGBColor[1, 0, 0], RGBColor[0, 1, 0], RGBColor[0, 0, 1],
         GrayLevel[0], GrayLevel[1], GrayLevel[0.5]}

(* Style directive inside a primitive list *)
In[4]:= Graphics[{Red, Disk[{0, 0}], Blue, Disk[{2, 0}], Green, Disk[{4, 0}]}]
Out[4]= -Graphics-

(* As PlotStyle / Background options *)
In[5]:= Plot[Sin[x], {x, 0, 2 Pi}, PlotStyle -> Orange, Background -> LightGray]
Out[5]= -Graphics-

(* Per-color Disk grid — all 24 named colors *)
In[6]:= With[{cols = {Red, Green, Blue, Black, White, Gray,
                       Cyan, Magenta, Yellow, Brown, Orange, Pink,
                       Purple, LightRed, LightGreen, LightBlue, LightGray,
                       LightCyan, LightMagenta, LightYellow, LightBrown,
                       LightOrange, LightPink, LightPurple}},
         Table[{cols[[n]], Disk[{Mod[n - 1, 6] * 2, -Floor[(n - 1) / 6] * 2}]},
               {n, Length[cols]}]] // Graphics
Out[6]= -Graphics-

(* Named colors in multi-curve PlotStyle *)
In[7]:= Plot[{Sin[x], Cos[x], Sin[2 x]}, {x, 0, 2 Pi},PlotStyle -> {Red, Blue, Green}]
Out[7]= -Graphics-

(* Named colors in Epilog *)
In[8]:= Plot[Sin[x], {x, 0, 2 Pi},
          Epilog -> {Orange, PointSize[0.02], Point[{Pi/2, 1}],
                     Purple, PointSize[0.02], Point[{3 Pi/2, -1}]}]
Out[8]= -Graphics-

(* AxesStyle / GridLinesStyle *)
In[9]:= Plot[x^2, {x, -2, 2}, GridLines -> Automatic,
          GridLinesStyle -> LightBlue, AxesStyle -> Gray]
Out[9]= -Graphics-

(* Combining named colors with Opacity *)
In[10]:= Graphics[{Red, Opacity[0.4], Disk[{0, 0}],
                   Blue, Opacity[0.4], Disk[{1, 0}],
                   Green, Opacity[0.4], Disk[{0.5, 0.866}]}]
Out[10]= -Graphics-  (* three overlapping translucent disks *)

(* ParametricPlot with named color *)
In[11]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}, PlotStyle -> Purple]
Out[11]= -Graphics-

(* Plot3D with named color surface *)
In[12]:= Plot3D[Sin[x] Cos[y], {x, -3, 3}, {y, -3, 3}, PlotStyle -> Cyan, Mesh -> None]
Out[12]= -Graphics3D-
```

## Named ColorFunction ramps

All gradient-based plotters — `DensityPlot`, `ArrayPlot`, `ContourPlot`,
`VectorPlot`, `StreamPlot`, `Plot`, `Plot3D`, `ParametricPlot`,
`ParametricPlot3D` — accept `ColorFunction -> "name"` where `name` is one of
the following built-in string ramps, parameterised by `t ∈ [0,1]` (normalised to
the data range when `ColorFunctionScaling -> True`, the default). The default
magnitude colormap is **`"Viridis"`** — used by `DensityPlot`, `ContourPlot`,
`StreamPlot` (speed), `VectorPlot` (speed), and `Plot3D` (single-surface height)
when no `ColorFunction` is given. `ArrayPlot` instead defaults to `"Greyscale"`
(matching the reference), `ComplexPlot`'s phase coloring keeps its cyclic
`"Cyclic"` default (hue = phase, HSL lightness from `|f|`), and multi-surface
`Plot3D` keeps its per-surface palette.

The perceptually-uniform maps (`Viridis`, `Magma`, `Plasma`, `Inferno`,
`Cividis`) are 32-stop resamplings of matplotlib's authoritative 256-entry
tables (linear-interpolation error is sub-perceptual); `"Haze"` is Sam Blake's
7-anchor palette, reproduced exactly; `"Jet"` is the classic MATLAB/matplotlib
`jet`, evaluated exactly from its piecewise-linear per-channel segment
definition (its three channels break at independent positions — which is
precisely why it is *not* perceptually uniform). The legacy ramps
(`Temperature`, `CoolTones`, `WarmTones`) remain 5-stop gradients.

| Name | Aliases | Appearance |
|------|---------|------------|
| `"BlueGreenYellow"` | — | dark blue → green → yellow (seven equally spaced RGB stops) |
| `"Viridis"` | — | dark purple → blue → teal → green → yellow (perceptually uniform; **the default**) |
| `"Magma"` | — | near-black → purple → magenta-red → orange → pale cream |
| `"Plasma"` | — | indigo → violet → magenta → orange → yellow |
| `"Inferno"` | — | black → deep purple → red → orange → pale yellow |
| `"Cividis"` | — | dark blue → slate grey → gold (optimised for colour-vision deficiency) |
| `"Haze"` | — | white → pink → blue → green → yellow → orange → red (Sam Blake's palette) |
| `"Jet"` | — | dark blue → blue → cyan → green → yellow → red → dark red (classic MATLAB/matplotlib `jet`) |
| `"Cyclic"` | — | soft/pastel cyclic phase map, cyan→green→yellow→red→magenta→blue→cyan (a desaturated HSV rainbow); cyclic endpoints, so a phase (`arg`) that wraps at ±π has no colour seam. The **default for `ComplexPlot`/`ComplexPlot3D`** |
| `"Rainbow"` | — | `Hue` sweep red → violet (stops at 0.8 to avoid wrapping back to red) |
| `"Temperature"` | `"Thermal"` | dark blue-purple → purple → red → orange → bright yellow (the former default) |
| `"CoolTones"` | `"Cool"` | near-white ice blue → sky blue → cornflower → deep navy/indigo |
| `"WarmTones"` | `"Warm"` | pale cream → amber → orange → deep crimson |
| `"Greyscale"` | `"Grayscale"`, `"Grey"`, `"Gray"` | white (t=0) → black (t=1) |

**Calling convention by plotter:**

| Plotter | `t` is derived from… |
|---------|----------------------|
| `Plot`, `ParametricPlot`, `PolarPlot` | position along curve: `(x − xmin)/(xmax − xmin)` |
| `Plot3D`, `ParametricPlot3D` | z-height: `(z − zmin)/(zmax − zmin)` |
| `DensityPlot`, `ContourPlot` | cell's normalised function value |
| `ArrayPlot` | cell's normalised array entry value |
| `VectorPlot`, `StreamPlot` | field magnitude (speed) |

For custom function forms see the individual plotter's `ColorFunction` option
table.

**`ColorFunctionScaling -> False` passes the raw value**, unclamped. The colour
function then owns its own domain — it is called with whatever the data actually
is, including values outside `[0,1]`, and is responsible for handling them.
(The built-in named ramps clamp internally, so they stay well defined either
way.) This is what makes a **shared** scale across several plots possible: with
the default `True` every plot is normalised to its own min and max, so a series
of frames showing a decaying amplitude would all come out looking identical.

```mathematica
(* one blue -> white -> red ramp over u in [-1, 1], the same in every frame *)
In[1]:= cf = Function[z, RGBColor[Min[1., 1. + z], 1. - Abs[z], Min[1., 1. - z]]];
In[2]:= DensityPlot[0.5 Sin[Pi x] Sin[Pi y], {x, 0, 1}, {y, 0, 1},
          ColorFunctionScaling -> False, ColorFunction -> cf]
Out[2]= -Graphics-
```

```mathematica
(* DensityPlot with each named ramp *)
In[1]:= DensityPlot[Sin[x] Sin[y], {x, -4, 4}, {y, -3, 3},
          ColorFunction -> "CoolTones"]
Out[1]= -Graphics-

In[2]:= DensityPlot[Sin[x] Sin[y], {x, -4, 4}, {y, -3, 3},
          ColorFunction -> "WarmTones"]
Out[2]= -Graphics-

In[3]:= DensityPlot[Sin[x] Sin[y], {x, -4, 4}, {y, -3, 3},
          ColorFunction -> "Greyscale"]
Out[3]= -Graphics-

In[4]:= DensityPlot[Sin[x] Sin[y], {x, -4, 4}, {y, -3, 3},
          ColorFunction -> "Temperature"]
Out[4]= -Graphics-

(* ContourPlot with a warm ramp *)
In[5]:= ContourPlot[x^2 + y^2, {x, -2, 2}, {y, -2, 2},
          ContourShading -> True, ColorFunction -> "WarmTones"]
Out[5]= -Graphics-

(* VectorPlot with cool tones *)
In[6]:= VectorPlot[{-y, x}, {x, -2, 2}, {y, -2, 2},
          ColorFunction -> "CoolTones"]
Out[6]= -Graphics-

(* StreamPlot with greyscale speed coloring *)
In[7]:= StreamPlot[{-y, x}, {x, -2, 2}, {y, -2, 2},
          StreamColorFunction -> "Greyscale", PlotLegends -> Automatic]
Out[7]= -Graphics-
```

## Hue
A style directive: `Hue[h]` (fully saturated, `h` in `[0,1]`, wrapping),
`Hue[h, s, b]` (saturation, brightness), `Hue[h, s, b, a]` (with opacity) --
standard HSB-to-RGB, recognized everywhere `RGBColor`/`GrayLevel` are
(style directives, `PlotStyle`, `Background`, `FrameStyle`, `AxesStyle`,
`TicksStyle`, `GridLinesStyle`, `ColorFunction`'s return value).

## CMYKColor
A style directive for the subtractive (print) color model used by inks.

- `CMYKColor[c, m, y, k]`: cyan, magenta, yellow, black components in `[0,1]`.
- `CMYKColor[c, m, y]`: equivalent to `k = 0`.
- `CMYKColor[c, m, y, k, a]`: with opacity `a`.
- `CMYKColor[{c, m, y, k}]` / `CMYKColor[{c, m, y, k, a}]`: list forms.

Components and opacity outside `[0,1]` are clipped. At render time the color
is converted to RGB by `r = (1-c)(1-k)`, `g = (1-m)(1-k)`, `b = (1-y)(1-k)`,
so `CMYKColor` is recognized everywhere `RGBColor`/`GrayLevel`/`Hue` are.

```mathematica
In[1]:= Graphics[{CMYKColor[1, 0, 0, 0], Disk[]}]   (* a cyan disk *)
```

## Show
An elliptical `Disk[c, {rx, ry}]` / `Circle[c, {rx, ry}]` contributes its
`rx` × `ry` extent and `Rectangle[{x, y}]` the unit square up to `{x + 1, y + 1}`.
A non-graphics argument is `Show::gtype` (`1 is not a type of graphics.`), the call
left unevaluated.

The union of the inputs' ranges reads `PlotRange -> r` as `{{-r, r}, {-r, r}}` and a
partial `{{0, 1}, All}` as the fixed axis plus the primitives' extent on the other;
`GraphicsComplex`, `BezierCurve`, `BSplineCurve`, `Cuboid`, `Sphere`, `Ball`,
`Cylinder` and `Cone` contribute their extents.

Normalizes a `Graphics[...]` object for display; the REPL front end opens
the window when the result is a top-level `Graphics` (see the auto-display
note at the top). The window blocks the REPL until closed.

**`$RaylibVerbose`** (default `False`): the Raylib backend's trace log (window
and OpenGL initialisation lines) is suppressed by default so opening a window or
exporting an image stays quiet. Set `$RaylibVerbose = True` to let Raylib's full
log through. Only `True`/`False` accepted; no effect in a `USE_GRAPHICS=0` build.

- `Show[graphics]`: returns `graphics` (a copy).
- `Show[graphics, opt -> val, ...]`: merges the given options into
  `graphics`'s option list (a later/explicit option overrides one already
  present) and returns the merged `Graphics[...]`.
- Options can also be given in lists, as in
  `Show[g, {PlotRange -> All}, Axes -> True]`. Nested lists of rules
  preserve their order. Lists of graphics still specify the inputs.
- `Show[g1, g2, ..., opts]`: combines several graphics -- `Plot`, `ListPlot`,
  `ParametricPlot`, plain `Graphics`, ... outputs -- into one, overlaying
  their primitives. Each input becomes its own `{...}` directive scope, so a
  colour or `Dashing` in one never restyles another, and an input's own
  `PlotStyle` (the style a single-curve plot is drawn in) is baked into its
  scope. Options are taken from `g1` unless `opts` override them. `PlotRange`
  is the union of the inputs' ranges -- an input without an explicit range
  contributes the extent of its primitives -- and stays automatic when no
  input fixes one. Legends (`PlotLegends`) are concatenated.
- `Show[{g1, g2, ...}, opts]`: the same, for a (possibly nested) list.
- The same rule in 2D and 3D: a 3D input's `PlotStyle` option (a
  hand-written `Graphics3D`) is baked into its own scope, never the whole
  scene; a range `{zmin, zmax}` of a `Graphics3D` is kept in the union.
- `GraphicsRow`, `GraphicsColumn`, `GraphicsGrid` and `GraphicsArray` are
  `Graphics`, so `Show` combines and restyles them like any input.
- 2D and 3D graphics cannot be mixed: `Show::gcomb`, and `Show` stays
  unevaluated.

```mathematica
In[1]:= Show[Graphics[{Red, Line[{{0, 0}, {1, 1}}]}], Graphics[Point[{2, 2}]]][[1]]
Out[1]= {{RGBColor[1, 0, 0], Line[{{0, 0}, {1, 1}}]}, {Point[{2, 2}]}}

In[2]:= Head[Show[Plot[Sin[x], {x, 0, 1}], Plot[Cos[x], {x, 0, 1}]]]
Out[2]= Graphics

In[3]:= Cases[Show[Graphics[Line[{{0, 0}, {1, 1}}], PlotRange -> {{0, 1}, {0, 1}}], Graphics[Point[{2, 3}]]], (PlotRange -> v_) :> v]
Out[3]= {{{0.0, 2.0}, {0.0, 3.0}}}
```

### Interactive window controls

These are toolbar/mouse-driven window behaviors, not `Graphics[...]` options
— there is nothing to pass at the reference-syntax level, they're just
there once the window is open. Available in the standalone `Show`/`Plot`/
`Plot3D` windows; a `Show`/`Plot`/`Plot3D` result embedded in `Animate`/
`Manipulate` gets the always-on items (hover trace, animated streamlines)
but not the toolbar-toggled ones (no toolbar exists in the embedded content
region — `Animate`/`Manipulate`'s own controls occupy that space instead).

**2D** (`Show`/`Plot`/`ListPlot`/... windows):
- **Hover trace** (always on) — mousing over a curve shows a small marker
  exactly on the curve (linearly interpolated between the bracketing
  samples, not snapped to the nearest one) plus an `(x, y)` readout.
  Suppressed while panning/box-zooming or hovering the toolbar.
- **Toolbar**: save-as-PNG, box-zoom, pan, zoom in/out, autoscale-to-fit,
  **annotate** (toggle — see below), reset, close.
- **Annotate** (toolbar toggle, off by default) — marks every detected root
  (`y = 0` crossing), local extremum, and inflection point on every plotted
  curve with a small dot and a short tag (`root`/`max`/`min`/`infl`).
  Detected purely numerically from the rendered sample points (there is no
  symbolic function available at render time), so it works on any `Line[...]`
  content, not just `Plot[]` output.
- Keyboard: `Q`/`E` rotate, `R` reset axes, `Esc` close.

**3D** (`Show`/`Plot3D`/`ParametricPlot3D`/... windows):
- **Hover trace** (always on) — mousing over the surface shows a small
  marker at the exact picked point (ray-cast against the rendered mesh) plus
  an `(x, y, z)` readout. Suppressed while orbiting/panning or hovering the
  toolbar.
- **Toolbar**: save-as-PNG, **slice** (toggle — see below), reset view, close.
- **Cross-section slicing** (toolbar toggle) — an axis-aligned plane (choose
  X/Y/Z) cuts through the surface; a slider moves it along that axis. Shows
  the cutting plane and the intersection curve directly on the surface in
  3D, *and* a small flattened "CT-scan" inset panel in the corner showing
  just the 2D cross-section. A genuinely new capability — the reference has no
  equivalent.
- Mouse: drag to orbit, scroll to zoom, right/middle-drag to pan. Keyboard:
  `R` reset view, `S` save PNG, `Esc` close.

Rendering options (read by `Show`/`Plot`'s renderer, stored as trailing
`Rule[...]` arguments on the `Graphics[...]` object):

| Option | Default (bare `Graphics`) | Default (via `Plot`) | Meaning |
|---|---|---|---|
| `Axes` | `False` | `True` (unless `Frame` on) | draw coordinate axes with tick labels |
| `Frame` | `False` | `False` | draw a tick-and-label frame around the plot: `True`/`None`/`False`, or per-edge `{{left,right},{bottom,top}}` of `True`/`False` |
| `FrameTicks` | `Automatic` | `Automatic` | `Automatic`/`None`, or per-edge `{{left,right},{bottom,top}}` of `Automatic`/`None`; ticks appear only on drawn frame edges |
| `FrameStyle` | gray | gray | `RGBColor`/`GrayLevel` for the frame box, ticks and labels |
| `AspectRatio` | `Automatic` (true geometry) | `1/GoldenRatio` | window height-to-width ratio: `Automatic` shapes it from the data extent, `Full` keeps the `ImageSize` box and stretches the data to fill it, or an explicit ratio `a` (incl. symbolic like `1/GoldenRatio`) |
| `PlotRange` | `Automatic` (data bbox, y spike-clipped) | same | `Automatic` (default), `All` (no clipping), `{{xmin,xmax},{ymin,ymax}}` (fix both axes), or `{ymin,ymax}` (fix y only, x stays automatic) |
| `PlotStyle` | a default blue | same | style directive(s) used as the initial draw color |
| `Background` | white | white | window background color |
| `ImageSize` | width `800` | same | `w` sets the width (height follows from `AspectRatio`), or `{w, h}` fixes both in pixels (then `AspectRatio` shapes the data inside the fixed box) |
| `AxesLabel` | none | none | `{xlabel, ylabel}` |
| `PlotLabel` | none | none | title drawn above the plot |
| `AxesOrigin` | `Automatic` (0 if in range, else clamp to the near edge) | same | `{x, y}` pins exactly where the axes cross |
| `AxesStyle` | gray | gray | `RGBColor`/`GrayLevel` for the axis lines and tick marks |
| `TicksStyle` | gray | gray | `RGBColor`/`GrayLevel` for the axis tick *labels* (independent of `AxesStyle`) |
| `FrameLabel` | none | none | `{xlabel, ylabel}`, the `Frame`-mode equivalent of `AxesLabel`: xlabel below the frame, ylabel beside it |
| `RotateLabel` | `True` | `True` | whether `FrameLabel`'s y-label is rotated 90° (`True`) or horizontal (`False`) |
| `PlotRangePadding` | `0.08` (8%) | same | extra fraction of the data extent added on each side during auto-fit: a number (both axes), `{xfrac, yfrac}`, or `None` for no padding |
| `GridLines` | `None` | `None` | `None` (no grid), `Automatic` (light lines at the same major ticks as `Axes`/`Frame`), or `{xspec, yspec}` with each independently `None`/`Automatic`/an explicit `List[...]` of positions |
| `GridLinesStyle` | light gray | light gray | `RGBColor`/`GrayLevel` for the grid lines |
| `Prolog` | none | none | extra primitive(s), drawn first in data coordinates (under the grid/axes/curve) |
| `Epilog` | none | none | extra primitive(s), drawn last in data coordinates (on top of the curve; still pans/zooms with it) |
| `LabelStyle` | none | none | `RGBColor`/`GrayLevel`/`Hue` fallback seeded into `AxesStyle`/`TicksStyle`/`FrameStyle` before any of those are individually resolved -- a specific one still overrides it, regardless of argument order |

When a sampled curve runs away into a singularity -- on either side of an
automatic break, or at an end of the range the curve stops short of because
the function is undefined or excluded there -- `Plot` stores the display range
on the returned graphic. A side runs away when its last sample lies far
outside the robust band and jumps by more than the band's span from its
neighbour, so a pole (`1/x`, `Tan`) and a one-sided essential singularity
(`Exp[1/x]` at `0+`, which tends to `0` from the left) are trimmed alike:
`Plot[Exp[1/x], {x, -2, 2}]` has the range `{0, 6.64}`, not `{0, 3.3*10^226}`.
Genuine growth up to a sampled end (`Exp[x]` on `{0, 10}`) and a slow
divergence (`Log[x]` at `0`) keep their full extent. The estimate uses
the existing samples nearest uniformly spaced x positions so that extra
refinement near a pole does not dominate it. Each curve contributes its
own extent. The lines retain the full data for `Show[p, PlotRange -> All]`.
This applies to ordinary unscaled line plots without filling or a region mask.

A break is opened at every pole the sampler passes, not only where a sample
lands exactly on it: a leaf cell whose two values differ by more than the
displayed height is bisected down to floating-point resolution (following the
larger difference, or bracketing the extreme when the midpoint is more extreme
than both ends, as at an even-order pole), and a difference that survives to a
cell one ulp wide is a discontinuity -- provided the slope and the error of
evaluating f cannot explain it. Two neighbouring doubles on a steep continuous
curve differ by the slope times the spacing (and by the error of each value),
which has nothing to do with the displayed height; that height is tiny when most
of the range is a tail, so against it alone every steep cell near the peak of
`E^(-x^2)` on `{-20, 20}` read as a jump and the peak was cut away (issue #357).
The one-ulp difference must exceed `10^-9 |f| + 16 L h`, with `|f|` the values'
magnitude, `h` the cell width and `L` the slope of the last cell of the descent
still 4096 spacings wide -- the local derivative of a continuous curve, but only
`1/4096` of a jump per spacing. The relative term covers the evaluation's own
error, eps times a condition number the sampler cannot see (at an extremum of
`E^(-x^2) Sin[50 x]` near `x = -8` the slope is zero, yet the rounding of `x^2`
and `50 x` scatters neighbouring values by ~45 ulps). So a pole (a factor of
order 1 between neighbours) always breaks, and a step taller than the displayed
band breaks when it is more than `10^-9` of the values beside it: `10^-12` on a
background of `0` or `10^-6` on a background of `1` does, `10^-12` on a
background of `1` is within evaluation error and does not. A jump smaller than
the displayed height breaks too, down to the flatness tolerance (`0.0006` of
that height, less than a pixel), so a damped sawtooth inside a definition `f[t]`
is open at every step, as when it is written out and the symbolic `Exclusions`
find them (issue #360). Such a small difference must also exceed four times the
scatter of the samples beside it, since a body with much cancellation scatters
visibly at every `x`, and half the difference 4096 spacings wide, since
`(x - 1)^(1/9)` moves by 2% of its height between two doubles. So a sample within an ulp of a pole
(`Gamma` at `-0.9999999999999999` is `-9.0*10^15`; `Tan` at a range end of
`-Pi/2` is `-1.6*10^16`) and a pole no sample hits (`PolyGamma[0, x]`,
`Beta[x, 2]`, `Gamma[x]^2`) are trimmed like any other: `Plot[Gamma[x], {x, -4,
4}]` has the range `{-7.3, 16.4}`, not `{-9.0*10^15, 392}`. A finite peak
(`1/(x^2 + 10^-8)`) and a steep continuous curve settle under bisection and get
no break. A sample isolated between two breaks is not drawn and does not count
toward the range, and every interior turning point of either kind is kept, so
the left branches of `PolyGamma[1, x]` on `{-3, 3}` (minima near 9, above the
band of the right half) are shown. A point the compiled body cannot answer (a
machine kernel outside its covered domain, as `PolyGamma[1, x]` for `x < 0`) is
evaluated by the interpreter, silently, rather than dropped. So is a point where
an intermediate overflows a machine number: `E^(0.4 x)/(E^(0.4 x) + 1)` is 1 at
`x = 4000`, where `E^(0.4 x)` is past `10^308` (issue #349). And so is a point where
an intermediate is complex and the value real: `Re[Sqrt[r]]` is 0 for `r < 0`,
and the real part of an eigenvalue over a parameter is drawn whole (issue
#354); only a final non-real value is a gap. An `InterpolatingFunction` outside its
domain is drawn extrapolated, except where the value is more than `10^6` times
the largest sample inside the domain: past the blow-up of an `NDSolve` solution
the extrapolation reaches `10^163`, so the curve ends at the blow-up and the
range is the solution's (issue #358). `Exclusions ->
None` (or an explicit list without `Automatic`) opens no such break.

**Automatic vertical range** — with `PlotRange -> Automatic` (the default),
the y-extent is chosen to frame the visible body of the curve rather than its
raw min/max. A function with an asymptote (e.g. `Tan`, `Sec`, `1/x`, `Gamma`)
climbs to enormous finite values near each pole; taking those at face value
would crush the interesting part of the curve to a flat line (`Plot[Tan[x],
{x, -2 Pi, 2 Pi}]` would span ±10^16). The renderer detects such a curve by a
near-vertical *runaway* segment — one whose slope is ~1000× the curve's median
slope, the signature of a pole — and, only then, clips the y-range to a robust
median/MAD band so the spikes run off-screen. Smooth curves (including steep
ones like `x^5` or `Exp`, and curves with a vertical tangent like `Sqrt` or a
removable singularity like `Sinc`) have no such runaway and keep their full,
legitimate extent. `PlotRange -> All` disables the clipping and shows every
sampled point; an explicit `{ymin, ymax}` overrides it outright.

**Window shape (`AspectRatio`)** — `AspectRatio` is the plot's height-to-width
ratio and so sizes the *window itself*, not merely the y-scale inside a fixed
box. A default `Plot` (`AspectRatio -> 1/GoldenRatio`) opens a short, wide
window (e.g. `800 × 494`) with the curve filling it edge to edge. The window
height is `round(width * ratio)`, clamped to a screen-friendly `[100, 2000]`
band. `Automatic` takes the ratio from the data extent (so `Graphics[Circle[]]`
is square); `Full` instead keeps the `ImageSize` box and stretches the data to
fill it; and `ImageSize -> {w, h}` pins both dimensions, with `AspectRatio` then
shaping the data within the fixed frame. The value may be any real, including a
symbolic constant such as `1/GoldenRatio` or `GoldenRatio`.

**Frame (`Frame`)** — `Frame -> True` rules the plot with a rectangle along its
edges, replacing the through-the-origin `Axes` cross (in `Plot`, supplying
`Frame -> True` withholds the default `Axes -> True`; pass `Axes -> True`
explicitly to keep both). Each edge can be toggled independently with
`Frame -> {{left, right}, {bottom, top}}`. The frame reserves a margin (~5% of
each window dimension; the bottom and left a little more to hold the numeric
labels and the help line) and the curve is **fitted to and clipped against** the
interior, so it never spills past the box. Frame ticks come in two tiers: major
ticks land on the same "nice" values as the axes, and minor sub-ticks subdivide
each major interval — the number of subdivisions is read off the major step's
leading digit so the minors always fall on round values (a step of `1` splits
into 5, `2` into 4, `5` into 5). Minor ticks are half-length and unlabeled. Ticks
point inward; the major-tick numeric labels sit just *outside* the frame in the
reserved margin, on the bottom and left edges (or the top/right when those are
the only ones drawn). The frame box, its ticks and its labels render at 1.5 px;
the `Axes` lines, ticks and labels render at the same 1.5 px, so the plot looks
identical in weight whether it is framed or axed. `FrameTicks -> None` keeps the
box but drops all ticks and labels; `FrameStyle` colors the box, ticks and labels.

**Interactive controls** (within the window): mouse wheel to zoom *about
the cursor* (the point under the mouse stays fixed, so you magnify whatever
you point at rather than always diving toward the plot centre), right-drag
(or middle-drag) to pan, `Q`/`E` to rotate the view, `R` to reset, `Esc` or
the window's close button to return to the REPL.

**Toolbar** — a Plotly-style modebar of gray icon buttons sits in the
top-right corner (hover for a tooltip):

| Icon | Action |
|---|---|
| Camera | Download the plot as `mathilda_plot.png` (UI chrome excluded) in the current directory |
| Magnifier | Zoom tool: left-drag a box to zoom to that region |
| Move arrows | Pan tool: left-drag to move (the default active tool) |
| Magnifier `+` | Zoom in about the center |
| Magnifier `−` | Zoom out about the center |
| Expand arrows | Autoscale to fit the data |
| House | Reset axes to the initial view |
| ✕ | Close the window (red hover tint; same as `Esc`) |

The active drag tool (Pan or Zoom) is highlighted. Left-drag follows the
selected tool; right/middle-drag always pans regardless of tool. All icons
are anti-aliased hand-drawn vector glyphs (4× MSAA).

**Live re-sampling** — for a window created by `Plot`, zooming or panning
re-runs the adaptive sampler over the newly visible x-range, so a magnified
curve keeps full resolution (e.g. `Plot[Sin[1/x^2], {x, 1, 3}]` stays
smooth when zoomed in) rather than exposing the home view's coarse grid.
Re-sampling lands on drag release to keep gestures smooth. Because the
mouse wheel zooms about the cursor, you can drive the view into an
off-centre region of interest and watch the sampler refine it — handy when
the plot's centre is its worst point (the `x=0` essential singularity of
`Sin[1/x^2]`, say, which no sampling can resolve).

**Features**:
- `Protected`.
- Declines to evaluate (stays unevaluated) if its first argument isn't a
  `Graphics[...]` expression, or any trailing argument isn't a `Rule`.
- When Raylib isn't compiled in, prints a one-line message instead of
  opening a window; the option merge still happens and the merged
  `Graphics[...]` is still returned.

```mathematica
In[1]:= Show[Graphics[{Point[{0,0}]}], Axes -> True]
Out[1]= -Graphics-
```

## PlotRange (as a function)

`PlotRange[g]` gives the range the `Graphics` or `Graphics3D` `g` is drawn
over, every axis explicit: its `PlotRange` option read with `Graphics`
semantics (`s` is `{-s, s}` on every axis, `{min, max}` the last axis), the
automatic axes from the extent of the primitives. Anything else stays
unevaluated. `Protected`.

```wl
In[1]:= PlotRange[Graphics[Line[{{0, 0}, {1, 2}}]]]
Out[1]= {{0.0, 1.0}, {0.0, 2.0}}

In[2]:= PlotRange[Plot[Sin[x], {x, 0, 3}, PlotRange -> 0.5]]
Out[2]= {{0.0, 3.0}, {-0.5, 0.5}}
```

## AbsoluteOptions

`AbsoluteOptions[g]`, `AbsoluteOptions[g, name]`, `AbsoluteOptions[g, {names}]`:
`Options[g, ...]` with the actual values; for a `Graphics`/`Graphics3D`,
`PlotRange` is the resolved range (`PlotRange[g]`), added if absent. For any
other expression it is `Options`. `Protected`.

```wl
In[1]:= AbsoluteOptions[Graphics[Line[{{0, 0}, {1, 2}}], Axes -> True]]
Out[1]= {Axes -> True, PlotRange -> {{0.0, 1.0}, {0.0, 2.0}}}
```

## GraphicsRow / GraphicsColumn / GraphicsGrid / GraphicsArray

`GraphicsRow[{g1, g2, ...}, opts]`, `GraphicsColumn[{g1, ...}, opts]`,
`GraphicsGrid[{{g11, g12, ...}, ...}, opts]` give one `Graphics` laying the 2D
graphics out side by side, stacked, or in a grid. Each cell's primitives are
mapped into its own box (the cell graphic's resolved range shaped by its
`AspectRatio`; a row is as tall as its tallest cell; cells 0.1 cell widths
apart), as a `List` scope carrying the cell's own `PlotStyle`; a cell's `Axes`
or `Frame` is drawn as lines. `Null`, `None` or `""` leave a cell empty. `opts`
are the options of the result (`Frame -> True` frames the whole layout). The
result is a `Graphics`, so `Show` accepts it. `GraphicsArray` (obsolete) emits
`GraphicsArray::obs` and acts as `GraphicsRow` for a list, `GraphicsGrid` for a
matrix. A `Graphics3D` cell leaves the call unevaluated. All `Protected`.

```wl
In[1]:= PlotRange[GraphicsRow[{Graphics[Circle[]], Graphics[Disk[]]}]]
Out[1]= {{0.0, 2.1}, {0.0, 1.0}}

In[2]:= Head[Show[GraphicsGrid[{{Graphics[Circle[]], Graphics[Disk[]]}}], Frame -> True]]
Out[2]= Graphics
```

## Notebook plot JSON (Plotly)

`Graphics[...]` and `Graphics3D[...]` results are sent to the notebook as
`{"data": [...], "layout": {...}, "meta": {...}}` (Plotly). The schema is
additive: existing keys are unchanged. Option mapping (2D):

| Option | JSON |
|---|---|
| `PlotLabel` | `layout.title.text` (also 3D) |
| `AxesLabel -> {x, y}` | `layout.xaxis.title.text`, `layout.yaxis.title.text`; a single label titles y. With `Frame -> True`, `FrameLabel` takes precedence |
| `PlotRange` | the axes the value fixes (`s`, `{ymin, ymax}`, per-axis `{min, max}` or `s`; the shared `gfx_plot_range_fixed_axes`, as the window and PDF read it) give `layout.xaxis.range` / `layout.yaxis.range`; `All`/`Automatic` axes stay auto-ranged. 3D: `scene.xaxis/yaxis/zaxis.range` |
| `BoxRatios -> {rx, ry, rz}` (3D) | `scene.aspectmode = "manual"`, `scene.aspectratio` |
| `Frame -> True` (or any `True` edge) | axes get `showline`, `mirror`, `ticks: "outside"`, the zero line is dropped, and `meta.frame = true` |
| `ImageSize -> w` / `{w, h}` / `Small` etc. | `layout.width`, `layout.height` (height `w * AspectRatio` for a numeric ratio, else 350) |
| `AspectRatio` | `Automatic`: `layout.yaxis.scaleanchor = "x"`, `scaleratio = 1`. A number, `Full`, `None` or absent: no scale lock. `meta.aspect` is `"automatic" \| "none" \| "full" \| "ratio" \| "default"`, plus `meta.aspectratio` for a number |
| `PlotStyle` | trace `line.color` per curve (named colors, `RGBColor`, `GrayLevel`, `Hue`, `CMYKColor`, `Directive[...]`); a single style also colors uncolored primitives (`ListPlot`) |
| `Thickness` / `AbsoluteThickness` / `Thick` / `Thin` | trace `line.width` (px; relative sizes use a nominal 500 px plot) |
| `Dashing` / `Dashed` / `Dotted` / `DotDashed` | trace `line.dash` as a `"a,b,..."` px pattern |

Styles set inside a `List` do not leak out of it (2D and 3D). A single
primitive (`Graphics[Line[...]]`) is drawn as a list of one. In 3D a
`Directive[...]` applies its directives, one `Polygon`/`Line` may hold several
coordinate lists, `Point` is drawn as markers, and any numeric coordinate
(`1/2`, `Sqrt[3]/2`, an MPFR real) is converted, each triangle indexing its own
polygon's vertices. `AspectRatio -> None` is
passed through by `Plot`, `ParametricPlot` and `ListPlot` (it used to be
rewritten to `Automatic`).

## Plot

**Automatic range.** `Plot[f]`, `Plot[f, x]`, `Plot[f, opts...]` and
`Plot[f, x, opts...]` choose the range with `Plot`EstimatePlotRange` (below)
and plot over it; the variable of `Plot[f]` is the single free variable of `f`
(symbols that are not `Protected`), and with none or several the call is
`Plot::novar` and stays unevaluated.

A range spec is checked as the reference does: `{x, 0, 1, 0.5}` is `Plot::pllim`
(not of the form `{x, xmin, xmax}`), a non-numeric bound `Plot::plln`, equal
bounds `Plot::plld`, and a stray argument after the iterator `General::nonopt`
-- each with the call left unevaluated; reversed bounds `{x, 1, 0}` plot over
`[0, 1]`. A body with no real value on the range (`I x`, `Indeterminate`, an
undefined `f`) or `Plot[{}, ...]` is an empty `Graphics[{}, ...]`. The default
`Exclusions -> Automatic` breaks the curve at the jumps of `Floor`, `Ceiling`,
`Round`, `IntegerPart`, `FractionalPart`, `UnitStep`, `HeavisideTheta` and `Sign`
subexpressions (located by bisection), so `Plot[Floor[x], {x, 0, 3}]` is three
`Line`s; `Exclusions -> None` joins them, and an explicit list replaces the
automatic points unless it contains `Automatic`. The same search splits at
poles of `Tan`, `Cot`, `Sec` and `Csc` and at zero crossings of bases raised
to a negative integer power, for compilable arguments. This is a sampled
search, so closely spaced poles and tangential zeros can be missed. Pole
candidates have their own budget of 16 subexpressions, so many reciprocals do
not crowd out the step heads. With many exclusions (`Tan[1000 x]` has thousands
of poles) a piece narrower than a quarter of the range gets its share of four
`PlotPoints` grids, at least 4 points, instead of a full grid each; a piece
wider than that samples as before. A removable singularity whose factor has a
pole (`Tan[x] Cos[x]`, `(x^2 - 1)/(x - 1)`) is split too, with a gap of
`1e-6` of the range.
`Options[Plot]` lists the
defaults the code uses (`AspectRatio -> 1/GoldenRatio`, `MaxPlotPoints ->
Infinity`, `Mesh -> None`, `Exclusions -> Automatic`, `PlotStyle`, `Filling`,
`FillingStyle`, `MeshStyle`, `ColorFunction`, `RegionFunction`,
`ScalingFunctions`).

The shared option grammar applies (see **One option grammar** above):
`PlotPoints -> {n}` and `MaxRecursion -> Automatic` are accepted; `Mesh -> n`,
`{x1, ...}` and `Full` mark points on the curve (`All` every sample), styled by
`MeshStyle`; `Filling -> {i -> {target, style}}` fills curve `i` only, in that
style; a numeric `PlotRange` is stored resolved over the plotted domain
(`PlotRange -> 0.5` is `{{xmin, xmax}, {-0.5, 0.5}}`).

A body that only evaluates to a list -- `Plot[Table[x^n, {n, 3}], {x, 0, 1}]`, a
symbol holding `{f1, f2}` -- plots each element, as the literal list does. The
held body is evaluated once under `Block[{x}, Quiet[Hold[Evaluate[...]]]]` (so a
global value of the variable is irrelevant: the value is held before the Block
restores it) and, when that gives a different List, the call is
re-dispatched with it (`plot_redispatch_list_body`, `src/graphics/plot_common.c`).
The same rule serves `PolarPlot`, `ParametricPlot` (including computed parts such
as `{2 {Cos[t], Sin[t]}, ...}`), `ParametricPlot3D`, `StreamPlot` and `VectorPlot`
(a field given as a symbol or a call returning `{vx, vy}`).

Adaptively samples and displays a function of one real variable.
- `Plot[f, {x, xmin, xmax}]`: samples `f` over `[xmin, xmax]`, opens an
  interactive window showing the curve, and returns it as a
  `Graphics[{Line[...], ...}, opts]` object. A gap in `f` (a singularity,
  or a non-real result) breaks the curve into separate `Line[...]`
  segments rather than bridging it.
- `Plot[{f1, f2, ...}, {x, xmin, xmax}]`: plots several curves on the same
  axes. Each is sampled independently (its own gaps/singularities) and
  drawn in a distinct colour drawn from the default plot palette
  (the reference's `ColorData[97]`), chosen so the series read as distinct
  yet harmonious; the palette cycles when there are more curves than
  entries. A single curve keeps the `PlotStyle` colour.
- `Plot[f, {x, xmin, xmax}, opts...]`: as above, with sampling and/or
  rendering options (see below and the `Show` table above).
- `HoldAll`: `f` (or the function list) and the iterator spec are not
  pre-evaluated (`x` has no value until sampling binds it).

Options: see **Feature summary** above. `HoldAll`, `Protected`. Unknown options pass through to `Graphics[...]`.

```mathematica
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}]
Out[1]= -Graphics-

In[2]:= Plot[1/x, {x, -2, 2}]
Out[2]= -Graphics-

In[3]:= Plot[Sin[x], {x, a, b}]
Out[3]= Plot[Sin[x], {x, a, b}]

In[4]:= Plot[{Sin[1/x], Cos[1/x]}, {x, -Pi, Pi}]
Out[4]= -Graphics-

In[5]:= Plot[Sin[x] + Sin[7 x], {x, -2, 2}, Mesh -> All]
Out[5]= -Graphics-

In[6]:= Plot[Sin[x], {x, 0, 2 Pi}, GridLines -> Automatic,
            Epilog -> {Red, Point[{0, 0}]}, AxesOrigin -> {0, 0}]
Out[6]= -Graphics-

In[7]:= Plot[Sin[x], {x, 0, 2 Pi}, ColorFunction -> "Rainbow", Filling -> Axis]
Out[7]= -Graphics-

In[8]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotLegends -> "Expressions"]
Out[8]= -Graphics-
```

## Graphics3D
`Options[Graphics3D]` lists the defaults (`Axes -> False`, `Boxed -> True`,
`BoxRatios -> Automatic`, `PlotRange -> All`, `ViewPoint -> {1.3, -2.4, 2.}`, ...).

A symbolic 3D graphics object, as built by `Plot3D[]`.
- `Graphics3D[primitives]`: wraps a (possibly nested) list of primitives and
  style directives -- the *same* heads `Graphics[]` uses (`Polygon`, `Line`,
  `RGBColor`/`GrayLevel`/`Hue`, `Opacity`), but with 3-coordinate `{x,y,z}`
  points instead of 2-coordinate `{x,y}` ones, exactly mirroring how
  the reference itself reuses primitive heads between `Graphics`/`Graphics3D`.
- `Graphics3D[primitives, opt1 -> val1, ...]`: as above, with options (see
  `Plot3D` below).
- Like `Graphics`, it is an inert structural head -- nothing renders until
  `Show[]`/`Plot3D[]` is called on it.
- Rendered in an orbit-camera window: drag to rotate, scroll to zoom,
  right-drag (or middle-drag) to pan, `R` to reset the view, `S` to save a
  screenshot, `Esc` to close. There is no live re-sampling on
  rotate/zoom -- unlike a 2D pan/zoom, orbiting the camera never changes
  which `(x,y)` domain was sampled, so there is nothing to re-sample.

**Features**:
- `Protected`.
- Prints as `-Graphics3D-` (use `FullForm[]` to inspect the underlying
  expression).

```mathematica
In[1]:= Graphics3D[{Polygon[{{0,0,0}, {1,0,0}, {1,1,1}, {0,1,1}}]}]
Out[1]= -Graphics3D-
```

## ContourPlot3D

**Automatic ranges.** `ContourPlot3D[f]`, `ContourPlot3D[f, x, y, z]` (and with
options) choose the box with `ContourPlot3D`EstimatePlotRange` (below); `[f]` takes
the three free variables in canonical order, else `ContourPlot3D::novar`.

`ContourPlot3D[f == g, {x, xmin, xmax}, {y, ymin, ymax}, {z, zmin, zmax}]`
plots the zero level of `f - g`. A scalar field draws three levels by default. Use
`Contours -> {c1, c2, ...}` to select levels or specify a count for equally
spaced levels within the sampled range. Lists of equations or functions
share one `Graphics3D`. The result can be combined with other 3D graphics
using `Show`.

Each field is compiled where possible and sampled on a rectangular grid.
`PlotPoints` takes one count or a list of three. Each cube is divided into
six tetrahedra. `MaxRecursion` limits bisection of crossing edges before
linear interpolation. Increase `PlotPoints` when a feature lies entirely
between grid nodes. Undefined samples leave holes. The body is evaluated once
with the iterators blocked, so an equation held in a symbol (`eq = x^2 + y^2 +
z^2 == 1; ContourPlot3D[eq, ...]`) is seen as one; a global value of an
iterator does not reach the plot. Infinite or overflowing samples keep their
sign. A bad `Contours` value is `ContourPlot3D::ctrs` (the default levels are
kept, or the valid entries of a list); `Contours -> None` draws no level. Faces
are oriented away from the inside of the field and degenerate faces are
dropped, so a closed surface has matched, oppositely oriented edges.

Use `ContourStyle` or `PlotStyle` to set the surface style. `Mesh` and
`MeshStyle` control lines at coordinate planes. `RegionFunction` is checked
at face centres. The plot shares colour functions, lighting and graphics
options with [Plot3D](#plot3d). The default box ratios are `{1, 1, 1}`.
The three iterator ranges set the plot box unless `PlotRange` is given.
Connected mesh segments form polylines within each coordinate plane.

The default surface is opaque. The coordinate mesh and the black outline
where a surface meets the box are independent. Use `BoundaryStyle -> None`
to remove the outline. Use `Mesh -> None` to remove the mesh.

```wolfram
ContourPlot3D[x^2 + y^2 + z^2 == 1, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, Mesh -> None]
ContourPlot3D[x y + z, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}, Contours -> {-0.5, 0.5}]
```

## RegionPlot3D

**Automatic ranges.** `RegionPlot3D[pred]`, `RegionPlot3D[pred, x, y, z]` (and with
options) choose the box with `RegionPlot3D`EstimatePlotRange`; else
`RegionPlot3D::novar`.

`RegionPlot3D[pred, {x, xmin, xmax}, {y, ymin, ymax}, {z, zmin, zmax}]`
returns one `Graphics3D` containing the boundary of the part of the box
that satisfies `pred`. A list of predicates draws several regions. A region
that reaches the box is closed along the sides it meets. By default
`PlotRange` uses the three iterator ranges.

For inequalities, the sampler uses the signed difference of the two
sides. It combines intersections with `Max`, unions with `Min` and
complements by negation. Chained inequalities use adjacent pairs.
Strict and non-strict bounds use the same zero-level surface. A sample
must be strictly inside to seed a solid. Other predicates use a Boolean
indicator. Where a combined `Max`/`Min` is not real (a guard such as
`x <= 0 || Sqrt[x] < 1/2`, or `x > 0 && Log[x] < 0`), the predicate itself
decides that node, silently; an infinite difference (`x < Infinity`) keeps its
sign. An equation bounds no volume, so `RegionPlot3D[x == 0, ...]` draws
nothing and `x != 0` the whole box.

The sampler uses [ContourPlot3D](#contourplot3d)'s grid and surface
extraction. `PlotPoints` controls the grid and `MaxRecursion` sets the
number of bisections on edges where the predicate changes. A small region
without a true sample can be missed. `PlotStyle` sets the surface style.

The default surface is opaque. The coordinate mesh and the black outline
where a surface meets the box are independent. Use `BoundaryStyle -> None`
to remove the outline. Use `Mesh -> None` to remove the mesh.

```wolfram
RegionPlot3D[x^2 + y^2 + z^2 < 1 && z > 0, {x, -1, 1}, {y, -1, 1}, {z, -1, 1}]
RegionPlot3D[{x < -0.5, x > 0.5}, {x, -1, 1}, {y, 0, 1}, {z, 0, 1}, PlotStyle -> {Red, Blue}]
```

## Plot`EstimatePlotRange / Plot3D`EstimatePlotRange

`Plot`EstimatePlotRange[f, x]` gives a window `{xmin, xmax}` that shows the
interesting features of `f`; `Plot`EstimatePlotRange[f]` uses the single free
variable, and a list `{f1, f2, ...}` gives the hull of the windows and of the
points where the curves meet (the zeros of the pairwise differences, for up to
ten pairs; two waves meeting infinitely often keep their own windows). A
difference is read exact (`Rationalize[_, 0]` of approximate inputs, then
`Together`) and each crossing confirmed at 40 digits, so curves that stay close
(a derivative beside its difference quotient, a function beside its asymptote)
are not given crossings from rounding noise far out (issue #344). The free
variables are the symbols that are not `Protected`, less the iterator
variables of `Sum`, `Product`, `NSum`, `NProduct`, `Integrate`, `NIntegrate`,
`Table`, `Do` and the locals of `Module`, `Block`, `With`, `Function`; they are
read from the evaluated body (`g = Sin[w]; Plot[g]` plots in `w`) and, when
that does not give the number needed, from the held body (`x = 3; Plot[x^2]`
plots in `x`, as `Plot[x^2, {x, -1, 1}]` does).
`Plot3D`EstimatePlotRange[f, x, y]` gives `{{xmin, xmax}, {ymin, ymax}}`, each
axis chosen independently. When `f` applies an `InterpolatingFunction` (an
`NDSolve` solution, an `Interpolation`) to the variable, directly or inside an
expression (`y[x]^2 + 1`, a list of curves), the window is exactly its domain,
read from the object (an affine argument `y[2 x]`, `y[x - 3]` mapped back; several
domains intersected, their hull when disjoint; any other argument ignored): the
solution of `y' == -y` on `{0, 10}` gets `{0, 10}`, `Interpolation[Table[{k, k^2},
{k, 2, 10}]][x]` `{2, 10}`. Likewise the `t`-window of `ParametricPlot` and the
rectangle of a 2-D `InterpolatingFunction` in `Plot3D` and `ContourPlot`
(issue #345). Both are `HoldAll` (the variables are unbound while
`f` is studied, as in `Plot`) and run quietly: no message leaks or reaches a
`Check`. Design: [`docs/design/plot_range_estimation.md`](../../design/plot_range_estimation.md).

Features shown: real zeros, extrema, inflection points, cusps and kinks
(`Abs`, `Max`, `Min` arguments; `Abs'` is read as `Sign`), poles and vertical
asymptotes (`Denominator[Together[f]]`, `Tan`/`Sec`/`Cot`/`Csc`, negative
powers), jumps (`UnitStep`, `Sign`, `HeavisideTheta`, sampled jumps) and
domain endpoints (radicands, `Log`, `ArcSin`/`ArcCos`/`ArcCosh`/`ArcTanh`/
`ArcCoth` arguments, real/non-real transitions), removable singularities
(the denominator as written) and the switching points of `Piecewise`, `If`,
`Which` and `Boole` conditions. A bounded transition (finite limits at both ends) is also framed by
the bends of its picture (`CurvatureRegions` peaks): `Tanh[10 x]` gets
`{-0.6, 0.6}`. An oblique asymptote (`AsymptoticBehavior` `"Linear"` with a line
`a x + b`, `a != 0`) is shown until the curve is within 5% of the window's vertical
extent (pole spikes clipped, as the plotter clips them) of it, as ContourPlot shows
the branches of `x y == 1`: `Sqrt[x^2 - 4]` gets `{-6.5, 6.5}` (was `{-4, 4}`).
A sign change of `f'` or `f''` across a pole is placed at 40 digits (the
derivative sampled in an expanded form loses its digits beside the pole), and
features within `1e-4` relative of each other count once when clusters are
weighed: `x/(x - 3)` gets `{-4.5, 4.5}` (it had collapsed to
`{2.999995, 3.000023}`, issue #343).
A damped or growing oscillation (`DampedOscillation` with an exponential or
Gaussian envelope) follows its envelope: a decaying side until the envelope is at
5% of its value at the origin (or at the envelope's peak), at least half a
pseudo-period; a growing side until the envelope has grown by `e^(1/2)`, at most
two pseudo-periods: `E^(-x/10) Sin[x]` `{-6, 30}`, `E^(-x) Cos[5 x]`
`{-0.6, 3}`, `E^(-x^2) Cos[10 x]` `{-1.8, 1.8}`, `E^(-Abs[x]) Sin[2 x]`
`{-3, 3}`. An algebraic envelope (`Sin[x]/x`) keeps its window.
Each feature kind is a routine of its own (below). A periodic `f` (every
occurrence of `x` inside `Sin`/`Cos`/`Tan`/`Cot`/`Sec`/`Csc`/`Mod`/
`SawtoothWave`/`SquareWave`/`TriangleWave` of a linear argument, periods
combined by LCM) gets two periods `{-P, P}`; a quasi-periodic one
(`Sin[x] + Sin[Sqrt[2] x]`) two periods of its slowest wave, and an oscillation
without a period (`x Sin[x]`) at least that. In 2-D: critical points (maxima,
minima, saddles; `Solve`, then `NSolve` on a box, on the gradient), the
bounding points of zero, singular and domain-boundary curves (`h == 0` with
`D[h, y] == 0`), sections through the origin (sampled too; infinitely many
features there, as `Sin[x^2]` for `Sin[x^2 + y^2]`, make the axis unbounded)
and the critical points, and a multi-scale grid scan; a periodic or
quasi-periodic direction gets two periods, a cluster of grid cells within two
grid steps is a single point (the singular point of `x^2/(x^2 + y^2)`), and an
axis in which `f` is even or odd gets a symmetric window. A section through
the origin free of its variable is replaced by one through 1, and an axis
whose only feature is a single point takes the other axis's width when that
comes from a hull of features (`x^3 - 3 x y^2`: `{-1.2, 1.2}^2`).

Machine artefacts are not features: a sign change of `f'` or `f''`, an exact
zero sample of either, and a real/undefined transition of `f` are checked by
evaluating at 40 digits (150 when that cancels to 0), so rounding noise in a
cancelling derivative (`(x^2 - 1)/(x + 1)`, `(x^3 + 1)/(x^2 + 1)` far out) and
the overflow of an intermediate (`7 (3/7)^x`, `Log[E^x]`, `E^(100 x)`) do not
count; derivatives are taken of `Together[f]` when that is no larger.

Scale beyond the features: toward a finite limit at an infinity (read off
`f` at `10^6 ... 10^12`), an end is moved out until `f` is within 2% of it,
relative to the window's range of `f` (cooling, half-life, logistic growth,
`ArcTan[x/1000]`); on a half-line (`Log[x]`, `x^x`) the free end until `f` has
changed by as much as across the features. A window padded from a hull of
features grows by at most half its width a side; one from a single feature or
none is extended freely. A narrow cluster within three of its widths of the
origin is widened to include it. For infinitely many features, a decaying
envelope is followed while the oscillation stays above 20% of the window's
(`Exp[-x^2] Sin[10 x]`: `{-1.3, 1.3}`).

Method: `Solve[..., Reals]` (then `NSolve` on `|x| < 100`) under
`TimeConstrained` for each feature equation (0.06 s and 0.03 s), a multi-scale
sampling of `f, f', f''` with bisection as the fallback and complement, a
cluster selection, the scale step, and the safeguards. Budgets: 2 s (1-D) and
3 s (2-D) in total, scaled by `MATHILDA_TC_SCALE`; typical inputs take a few
milliseconds (1-D) to a few tens of milliseconds (2-D).

| Input | Window |
|-------|--------|
| `x^2 - 4` | `{-4., 4.}` |
| `1/(x^2 - 1)` | `{-2., 2.}` |
| `Sin[x]` / `Tan[x]` / `Sin[x] + Cos[2x/3]` | `{-2Pi, 2Pi}` / `{-Pi, Pi}` / `{-6Pi, 6Pi}` |
| `Exp[-x^2]` | `{-3., 3.}` |
| `Log[x]` / `Sqrt[x]` / `Sqrt[1 - x^2]` | `{0., 3.6}` / `{0., 10.}` / `{-1., 1.}` |
| `(x^2 - 1)/(x + 1)` | `{-2., 2.}` |
| `20 + 70 E^(-0.05 t)` / `500/(1 + 49 E^(-0.03 t))` | `{-10., 70.}` / `{-20., 280.}` |
| `x^x` | `{0., 1.}` |
| `{x^2, 100 x}` | `{-50., 150.}` |
| `Abs[x - 3]` | `{-7., 13.}` |
| `(x - 10^8)(x^2 - 1)` | `{-2., 2.}` (the cluster at 0 is not squashed) |
| `Exp[x]`, `3`, `Sqrt[-x^2 - 1]` | `{-10., 10.}` |
| `Sqrt[1 - x^2 - y^2]` (3-D) | `{{-1., 1.}, {-1., 1.}}` |
| `Sin[100 x] + y^2` (3-D) | `{{-0.0628, 0.0628}, {-10., 10.}}` |
| `Sin[x^2 + y^2]` / `x^2/(x^2 + y^2)` (3-D) | `{{-5., 5.}, {-5., 5.}}` / `{{-10., 10.}, {-10., 10.}}` |

Safeguards: the window is finite, ordered, within `|x| <= 10^15`, at least
`max(10^-10, 10^-6 |centre|)` wide, trimmed to the domain (`Log[x]` starts at
exactly `0`), and at least 20% of it is real-valued; a single feature `c` gets
`{c - h, c + h}` with `h = max(10, |c|/10)`; a far-out cluster with fewer
features is dropped rather than squash the rest; infinitely many features
(`x Sin[x]`, `Gamma[x]`, `Floor[x]`) give the smallest `{-S, S}` (1-2-5 ladder,
at most `10^4`) holding six (twelve on a 3-D axis), and at least two periods of
the slowest wave. The steps of a Floor-type function nearest the origin (its
argument `g = -1, 0, 1`; `Round`: `g = -1/2, 1/2`) are features, so a wide step
sets the scale: `Floor[x/100]` -> `{-100, 100}`, `Ceiling[x/400]` ->
`{-400, 400}`. The 40-digit checks of a derivative's sign change raise the
body's own machine numbers to 40 digits too, so a decimal in the body
(`E^x/(E^x - 0.5)` -> `{-11, 10}`, as with `1/2`) does not cap them at machine
precision. Any failure falls back to `{-10, 10}`, domain-
trimmed (`{0, 10}` for `Sqrt[x]`), then `{-10, 10}` itself. Setting
`MATHILDA_PLOTRANGE_DEBUG` prints the collected features to stderr.

## Plot`EstimatePlotRange`<Kind> / Plot3D`EstimatePlotRange`<Kind> (feature routines)

Each feature set the estimators read is also available on its own, found by a
routine of its own from the **same** candidates (design §12): one candidate
pool per function — the symbolic equations and the numeric scans run once,
each candidate tagged with its source — and a classifier per kind. The
estimator's window is chosen from the union of the routines' own sources, so a
routine's answer is a classified part of what the estimator saw.

All are `HoldAll`, `Protected`, quiet (no message leaks or reaches `Check`),
and take `[f, x]` or `[f]` (the free variable, found as
`Plot`EstimatePlotRange[f]` finds it); 2-D routines take `[f, {x, y}]` or `[f]`.
A point-set answer is a sorted, de-duplicated list of machine reals (2-D:
`{x, y}` pairs). An infinite set (a `Solve` family with `C[k]`, a Floor-type
step, features crowding the outer decades, an unbounded curve) is an
Association `<|"Points" -> representatives, "Infinite" -> True, ...|>` with
`"Period" -> P` when the points are equally spaced (two interleaved families
count: `x[i + m] - x[i]` constant, `m <= 4`) and `"AccumulatesAt" -> x0` for a
family whose members tend to `x0` (`C[k] -> Infinity` in the family). The
representatives are those within two periods of the origin, else the twelve
farthest from an accumulation point, else the twelve nearest the origin. For
the point-set routines a list `{f1, f2, ...}` gives the union; for the others a
list of answers.

| Routine | Answer | Classifier |
|---|---|---|
| `Zeros[f, x]` | real zeros | `f(x0)` defined and 0, or under 1e-6 of `f` beside it, and so at 40 digits (a machine 0 that cancels, `Cosh[x] - E^(-x)/2` for `x < -18.5`, is not a zero) |
| `Extrema[f, x]` | local extrema, corners included | `f` continuous, `f(x0)` strictly above or below both sides at two distances |
| `InflectionPoints[f, x]` | sign changes of `f''` | `f` continuous; `f''` (at 40 digits) of opposite strict signs; `x^3` at 0 counts, `x^4` does not |
| `Cusps[f, x]` | cusps and corners | `f` continuous, one-sided slopes differing by an amount that does not shrink with the distance; `x^(2/3)` at 0 in the real-root reading; a vertical tangent with one slope sign (`x^(1/3)`) and a domain end (`Sqrt[x]`) are not |
| `Jumps[f, x]` | jump discontinuities (also the switching points of user definitions with conditions, `g[x_ /; x < c] := ...`) | finite one-sided limits that differ (settled at `H/100`, `H/10^4`, not growing) |
| `DomainBoundaries[f, x]` | ends of the real domain | real on one side, not real on the other (also at 40 digits) |
| `VerticalAsymptotes[f, x]` | `abs(f) -> Infinity` on a side | `abs(f)` growing at `H`, `H/100`, `H/10^4` without decelerating (`Log[x]` at 0 counts) |
| `Holes[f, x]` | removable singularities | not real at `x0` (also at 40 digits), one finite limit from both sides |
| `HorizontalAsymptotes[f, x]` | `{L(-Infinity), L(Infinity)}` | each a machine real, `Missing["Unbounded"]`, `Missing["Oscillating"]`, `Missing["Undefined"]` or `Missing["Unknown"]`: the limit of a `"Constant"` side of `AsymptoticBehavior` (the two always agree) |
| `AsymptoticBehavior[f, x]` | `<|"-Infinity" -> desc, "Infinity" -> desc|>`, desc = `<|"Kind" -> k, "Leading" -> term, "Asymptote" -> line, "Oscillates" -> b|>` (plus `"Envelope" -> env` for a damped or growing oscillation) | see below |
| `DampedOscillation[f, x]` | `<|"-Infinity" -> d, "Infinity" -> d|>`, d = `None` or `<|"PseudoPeriod" -> T, "Envelope" -> env, "Kind" -> k, "Rate" -> r, "Direction" -> "Decay" \| "Growth"|>` | see below |
| `Period[f, x]` | the period | a machine real, `Missing["QuasiPeriodic", P]` (incommensurate waves, `P` the longest), or `None` |
| `Intersections[{f1, f2, ...}, x]` | where two curves meet | `Zeros` of each pairwise difference (at most 15 pairs), unioned |
| `CurvatureRegions[f, x]` | `<|"High" -> {{a, b}, ...}, "Low" -> {{c, d}, ...}, "Peaks" -> {x1, ...}|>` | see below |

`H` is the probe distance: `1e-3 max(1, abs(x0))`, within a quarter of the
distance to the nearest other candidate.

The arithmetic of the 40-digit probes is fixed-precision, so a value whose
digits all cancel is not 0 but rounding noise of any sign and size: a 40-digit
value is confirmed at 60 digits (the two must agree to 1e-6), else the point is
evaluated at 150 digits and confirmed at 170; a value unconfirmed there is a
cancelled 0, which is no evidence of a sign. A zero whose value and both
neighbours cancel even at 150 digits is not a zero: the difference of
`{Cosh[x], E^(-x)/2}` is `E^x/2`, and the curves, equal to 150 digits below
`x = -173`, have no intersection (issue #352).

`AsymptoticBehavior` describes each end. `"Kind"` is `"Constant"` (a finite
limit), `"Linear"` (growth like `a x`; an oblique asymptote when `f - a x`
settles), `"Polynomial"` (`|x|^p`, `p > 1` or not an integer), `"Exponential"`
(no finite order), `"Logarithmic"`, `"Oscillatory"` (bounded, no limit),
`"OscillatoryUnbounded"` (`x Sin[x]`), `"Undefined"` (the real domain ends
first: `Log[x]` at `-Infinity`, `Sqrt[1 - x^2]`) or `"Unknown"`. `"Leading"` is
the leading term, exact (`x + 1/x`: `x`; `(2 x^2 + 1)/x^2`: `2`; `x^3 - x`:
`x^3`; `E^x + x`: `E^x`), else `Missing["Unknown"]`; `"Asymptote"` the limit or
the line `a x + b` in machine reals (`(x^2 + 1)/(x - 1)`: `1. + x`), else
`None`; `"Oscillates"` whether a wave whose argument grows without bound makes
`f` turn about its trend (`Sin[x]/x`: a `"Constant"` side with
`"Oscillates" -> True`; `x + Sin[x]`: `"Linear"`, no asymptote, oscillating).
Found with `Limit` (each call under `TimeConstrained`, quiet): the limit, then
`f/x` and `f - a x`, the order `Log|f|/Log|x|`, `f/Log|x|`, and for an
exponential the summand `t` with `t/f -> 1`; when `Limit` declines (or the body
calls a definition with conditions), from `f` at `+-(1.0731 10^k + 0.37)`,
`k = 4 .. 12`, with 40-digit arguments past the machine range.

A side that oscillates and decays to its limit or grows without bound also
carries `"Envelope"` (from `DampedOscillation`), and a growing side's
`"Leading"` is that envelope: `E^(-x/10) Sin[x]` toward `-Infinity` is
`"OscillatoryUnbounded"` with leading term `E^(-x/10)`; `x Sin[x]` has `x`.

`DampedOscillation` tells whether each end is a pseudo-periodic oscillation
under a monotone envelope. Symbolically, `f` (additive constants aside) as a
product of an envelope (the factors that are not periodic and hold no wave) and
periodic factors with a common period (`E^(-x) (Sin[x] + Sin[2 x])`); the
envelope is read at `+-10^k`, `k = 1 .. 4` (40-digit probes past the machine
range), and the rate of each model over consecutive rungs -- `d ln env/dx`
(`"Exponential"`, the e-folding rate), `d ln env/d(x^2)` (`"Gaussian"`, the
coefficient of `x^2`), `d ln env/d ln|x|` (`"Algebraic"`, the power) -- picks the
kind whose last two rates agree within 1%; a monotone envelope that fits none is
`"Other"` (`"Rate" -> Missing["NotApplicable"]`), a constant one is no damping
(`Sin[x]`: `None`). Otherwise numerically: `f` along its tail (24 samples per
period of its fastest wave, at most 4000, stopping where the swings underflow
below `1e-250`), the half-swings between successive extrema as the envelope
(free of an offset), fitted against `|x|`, `x^2` and `ln|x|` on two halves of the
later two thirds; `"Envelope" -> Missing["Unknown"]`, the pseudo-period twice the
mean extremum spacing (`Exp[-x/10] Sin[x] + 0.1 E^(-x) Cos[x]`: exponential,
rate 0.1, toward `Infinity`). `Zeros`, `Extrema` and `InflectionPoints` of a
damped oscillation are an infinite set with half the pseudo-period as
`"Period"` even when no `Solve` family says so (`E^(-x^2) Cos[10 x]`).

```wl
In:  Plot`EstimatePlotRange`DampedOscillation[E^(-x/10) Sin[x], x]
Out: <|"-Infinity" -> <|"PseudoPeriod" -> 6.28319, "Envelope" -> E^(-x/10), "Kind" -> "Exponential", "Rate" -> 0.1, "Direction" -> "Growth"|>,
       "Infinity" -> <|"PseudoPeriod" -> 6.28319, "Envelope" -> E^(-x/10), "Kind" -> "Exponential", "Rate" -> 0.1, "Direction" -> "Decay"|>|>
In:  Plot`EstimatePlotRange`DampedOscillation[E^(-x^2) Cos[10 x], x]["Infinity"]
Out: <|"PseudoPeriod" -> 0.628319, "Envelope" -> E^(-x^2), "Kind" -> "Gaussian", "Rate" -> 1., "Direction" -> "Decay"|>
```

`CurvatureRegions` measures the curvature of the graph **as drawn** in the
estimated window: `x` scaled by the window width `W`, `f` by its range `R`
(2nd to 98th percentile) and the aspect ratio 0.618, so
`kappa = abs(v'') / (1 + v'^2)^(3/2)` with `v' = 0.618 W f'/R`,
`v'' = 0.618 W^2 f''/R` is in units of `1/W` and scale-free. `"High"`: runs of
the 801 samples where `kappa >= max(3 median, 1)` (well above the curve's
typical bending, and tighter than a window width); `"Low"`: runs of at least
5% of the window where `kappa <= 0.05` (a radius of curvature of 20 widths or
more); `"Peaks"`: the local maxima of `kappa` inside the high runs, refined by a
parabola. A periodic `f` adds `"Infinite" -> True, "Period" -> P`.
`Tanh[10 x]` gives peaks at `+-0.15`; a straight line no high region and one
low region covering the window.

**2-D** (`Plot3D`EstimatePlotRange`…[f, {x, y}]`):

| Routine | Answer |
|---|---|
| `CriticalPoints` | `<|"Maxima" -> {{x, y}, ...}, "Minima" -> ..., "Saddles" -> ...|>`: `Solve` on the gradient and the grid's critical cells refined by Newton's method; classified by the Hessian, or by `f` on a ring when it is singular |
| `ZeroCurves`, `SingularCurves`, `Jumps`, `DomainBoundaries` | the bounding points of the curves (the extremes of `x` and of `y` on them, the estimator's representation), each checked on small rings around it (a sign change; growth toward the point; a jump that does not shrink; defined and undefined points) |
| `Period` | `{Px, Py}`, each as `Period` above |
| `Symmetries` | the subset of `"EvenX"`/`"OddX"`, `"EvenY"`/`"OddY"`, `"Swap"` (`f(x, y) = f(y, x)`) |
| `CurvatureRegions` | `<|"High" -> {{{x0, x1}, {y0, y1}}, ...}, "Low" -> ..., "Peaks" -> {{x, y}, ...}|>`: the larger principal curvature of the surface as drawn (box ratios `{1, 1, 0.4}`) on a 61 x 61 grid, the same thresholds; bounding boxes of the connected high / low regions (low ones of at least 5% of the area) |

```wl
In:  Plot`EstimatePlotRange`Holes[(x^2 - 1)/(x + 1), x]
Out: {-1.}
In:  Plot`EstimatePlotRange`VerticalAsymptotes[Tan[x], x]
Out: <|"Points" -> {-4.71239, -1.5708, 1.5708, 4.71239}, "Infinite" -> True, "Period" -> 3.14159|>
In:  Plot`EstimatePlotRange`Zeros[Sin[1/x], x]["AccumulatesAt"]
Out: 0.
In:  Plot`EstimatePlotRange`HorizontalAsymptotes[Exp[x], x]
Out: {0., Missing["Unbounded"]}
In:  Plot`EstimatePlotRange`AsymptoticBehavior[(x^2 + 1)/(x - 1), x]["Infinity"]
Out: <|"Kind" -> "Linear", "Leading" -> x, "Asymptote" -> 1. + x, "Oscillates" -> False|>
In:  Plot3D`EstimatePlotRange`CriticalPoints[x^4 + y^4 - 4 x y, {x, y}]
Out: <|"Maxima" -> {}, "Minima" -> {{-1., -1.}, {1., 1.}}, "Saddles" -> {{0., 0.}}|>
```

## ContourPlot`EstimatePlotRange / RegionPlot`EstimatePlotRange / ParametricPlot`EstimatePlotRange / PolarPlot`EstimatePlotRange

The windows of the curve plots, built on the two estimators above (design §14).
Each is `HoldAll`, runs quietly, and always returns a finite, ordered,
non-degenerate window; the free variables are found as for
`Plot`EstimatePlotRange`.

- `ContourPlot`EstimatePlotRange[f, x, y]` / `[f]` gives `{{xmin, xmax}, {ymin, ymax}}`.
  For a function `f` (its level sets) it is `Plot3D`EstimatePlotRange[f, x, y]`
  outright. For an equation `lhs == rhs`, or a list of them (a non-equation in a
  list read as `f == 0`), the implicit curves `h == 0`, `h = lhs - rhs`: their
  extremes in `x` (`h == h_y == 0`) and `y`, singular points, the points nearest
  the origin (`x h_y == y h_x`, the vertices of `x y == 1`), axis crossings,
  pairwise intersections, and the extreme crossings of the finest of three grids
  that holds the whole curve. A bounded curve gets a 10% margin
  (`x^2 + y^2 == 1` -> `{{-1.2, 1.2}, {-1.2, 1.2}}`, axes chosen independently);
  an unbounded one 25%, a square window, and each branch with an asymptote is
  shown until it has come within 5% of the window of it (`x y == 1` ->
  `{{-4, 4}, {-4, 4}}`). A lone feature takes eight radii of curvature
  (`y == x^2` -> `{{-4, 4}, {-4, 4}}`), or 2 at a singular point; a periodic
  direction gets two periods (`y == Sin[x]` -> `{{-2 Pi, 2 Pi}, {-1.5, 1.5}}`).
  Used by `ContourPlot[f]` and `ContourPlot[f, x, y]` (and with options).
- `RegionPlot`EstimatePlotRange[ineq, x, y]` / `[ineq]`: every comparison `a < b`
  (through `And`, `Or`, `Not`, chains, lists) gives a boundary curve `a - b == 0`;
  the features of the boundaries that lie on the region's boundary, their
  intersections, and the region's extent on the grids (each extreme bisected to
  the boundary). A bounded region gets a 10% margin (`y > x^2 && y < 5` ->
  `{{-2.8, 2.8}, {-0.6, 5.6}}`); an unbounded one a finite square window shaped
  by its boundary (`x y > 1` -> `{{-4, 4}, {-4, 4}}`, `x^2 + y^2 > 1` ->
  `{{-2, 2}, {-2, 2}}`); an empty one `{{-10, 10}, {-10, 10}}`. A bounded
  region is shown whole -- no point of it is dropped as an outlier
  (`0 < y < Sqrt[x] && x < 4` -> `{{-0.4, 4.4}, {-0.2, 2.2}}`) -- and a feature
  is on the boundary when a ring of 128 directions around it holds inside and
  outside points, so a sharp corner is kept (`x^2 < y < 2 x` ->
  `{{-0.2, 2.2}, {-0.4, 4.4}}`, corner `{2, 4}`). Used by `RegionPlot[ineq]`
  and `RegionPlot[ineq, x, y]`; a point where the predicate is not real (a
  complex `Sqrt[x]`) is outside the region, without a `Less::nord` message.

- `ParametricPlot`EstimatePlotRange[{x, y}, t]` / `[{x, y}]` gives `{tmin, tmax}`.
  A closed curve gets exactly one closing period `{0, T}` (`{Cos[3 t], Sin[2 t]}` ->
  `{0, 2 Pi}`, `{Cos[2 t], Sin[2 t]}` -> `{0, Pi}`); incommensurate components two
  periods of the slowest (`{Cos[t], Sin[Sqrt[2] t]}` -> `{0, 4 Pi}`). Otherwise the
  features of each component (zeros: axis crossings; extrema: vertical and
  horizontal tangents; poles, holes, jumps, domain ends, kinks) and the extrema of
  the distance from the origin (the vertices `t = +-1` of `{1/t, t}`), selected as in
  Plot and widened by the distance from the origin (a spiral converging to it is
  followed: `{Cos[t], Sin[t]} Exp[-t/10]` -> `{-8, 40}`); about a lone feature the
  curve's own scale -- it must move four radii of curvature on each side
  (`{Sinh[t], Cosh[t]}` -> `{-2, 2}`), or 2 at a cusp (`{t^2, t^3}` -> `{-1.3, 1.3}`).
  A branch that leaves along an asymptote as `t -> +-Infinity` (each component's
  `AsymptoticBehavior`: `x -> c` with `y` growing is the line `x == c`; both growing,
  `y == m x + c` from the limits of `y/x` and `y - m x`) is followed until the curve
  is within 5% of the picture's extent along the line of it, as ContourPlot shows
  `x y == 1`: `{1/t, t}` -> `{-4, 4}`.
  A domain end stops the interval (`{Sqrt[t], t}` starts at 0). `[{x, y}, u, v]`
  (or `[{x, y}]` with two free variables) gives `{{umin, umax}, {vmin, vmax}}` for a
  region: the Plot3D window of each component, unioned, then each point covered once
  -- a parameter in which every component is periodic gets one closing period
  `{0, T}`, and when the half-turn `u + T/2` with the other parameter negated gives
  the same point, that other (radial) parameter is restricted to `>= 0`
  (`{r Cos[t], r Sin[t]}` -> `{{0, 10}, {0, 2 Pi}}`; a torus-like
  `{(2 + Cos[v]) Cos[u], ...}` -> `{0, 2 Pi}` for both). A list of curves gives the
  hull. Used by `ParametricPlot[{x, y}]`, `ParametricPlot[{x, y}, t]` and
  `ParametricPlot[{x, y}, u, v]`.

- `PolarPlot`EstimatePlotRange[r, theta]` / `[r]` gives `{thetamin, thetamax}`. A closed
  curve gets exactly one closing angle `{0, T}`: the least `T` with
  `r(theta + T) == r(theta)` and `T` a multiple of `2 Pi`, or `r(theta + T) == -r(theta)`
  and `T` an odd multiple of `Pi` (`1 + Cos[theta]` -> `{0, 2 Pi}`, `Cos[3 theta]` ->
  `{0, Pi}`, `Cos[2 theta]` -> `{0, 2 Pi}`, the rose `Cos[5 theta/3]` -> `{0, 3 Pi}`).
  With asymptotic directions the window is moved to put the first at the ends, each
  end cut where `|r|` exceeds five times its median (`1/Cos[theta]` ->
  `{-1.43, 1.43}`, the line `x == 1`); further directions fall inside the window,
  where PolarPlot breaks the curve and trims their tails from the drawn range
  (`Tan[theta]` -> `{-4.51, 1.37}`, drawn `x` in `+-1`). A radius that is periodic but never closes gets
  two turns of its slowest wave (`Cos[Sqrt[2] theta]` -> `{0, 4 Pi}`); a non-periodic one
  the features of `r` (passages through the origin, asymptotic directions, domain
  ends), or three turns from a lone feature (`theta` -> `{0, 6 Pi}`). A list of radii
  gives the hull. Used by `PolarPlot[r]` and `PolarPlot[r, theta]`.

Feature routines (`[body, {x, y}]` or `[body]`; a list gives the union):

| Routine | Answer |
|---|---|
| `ContourPlot`EstimatePlotRange`SingularPoints[eq]` | the points `{x, y}` with `h == h_x == h_y == 0` (crossings, cusps, isolated points) |
| `ContourPlot`EstimatePlotRange`CurveExtremes[eq]` | `<\|"XMin" -> {{x, y}, ...}, "XMax" -> ..., "YMin" -> ..., "YMax" -> ...\|>`: local extremes of `x` / `y` along the curve, each classified by following the curve to both sides |
| `ContourPlot`EstimatePlotRange`Asymptotes[eq]` | the asymptotes of the unbounded branches as `y == m x + c` or `x == c` (machine reals); each branch is followed across squares of half-width `10^2 .. 10^8` (the numerator of `Together[h]`, so a branch beside a pole line is seen) and kept when its chords settle; for the graph of a function (`h` linear in `y` with a coefficient free of `y`, or in `x`) the horizontal and oblique ones are exact, from `Plot`EstimatePlotRange`AsymptoticBehavior` of that function (`y == x + 1/Log[x^2 + 2]` -> `{y == 1. x}`, which the scan misses) |
| `ContourPlot`EstimatePlotRange`Intersections[{eq1, eq2, ...}]` | the points where two curves meet |
| `RegionPlot`EstimatePlotRange`Bounded[ineq]` | `True` when no point of the region lies on rings of radius `10^4 .. 10^6`; an empty region is bounded |

A solution family (a periodic curve) adds `"Infinite" -> True`.

ParametricPlot routines (`[{x, y}, t]` or `[{x, y}]`; a list of curves gives a list):

| Routine | Answer |
|---|---|
| `ParametricPlot`EstimatePlotRange`ClosingPeriod[{x, y}, t]` | the least `T` after which the curve repeats (the components' common period, or its smallest divisor that closes the curve), `Missing["QuasiPeriodic", P]`, or `None` |
| `ParametricPlot`EstimatePlotRange`Cusps[{x, y}, t]` | the parameters where the velocity vanishes (`x' == y' == 0`): `{t^2, t^3}` -> `{0.}`; within `[0, T)` for a closed curve (the astroid: `{0, Pi/2, Pi, 3 Pi/2}`); infinitely many (the cycloid) with the infinite-set convention |
| `ParametricPlot`EstimatePlotRange`SelfIntersections[{x, y}, t]` | the pairs `{t1, t2}`, `t1 < t2`, with the same point, within one closing period or the estimated interval (crossings of 2000 sampled segments refined by Newton's method): `{t^2 - 1, t^3 - t}` -> `{{-1., 1.}}`; the 3:2 Lissajous curve has 7 |

PolarPlot routines (`[r, theta]` or `[r]`; a list gives a list):

| Routine | Answer |
|---|---|
| `PolarPlot`EstimatePlotRange`ClosingAngle[r, theta]` | the closing angle `T` (as above), `Missing["QuasiPeriodic", P]` for a periodic radius that never closes, or `None` |
| `PolarPlot`EstimatePlotRange`OriginPassages[r, theta]` | the angles where the curve passes through the origin (zeros of `r`), within one closing angle `[0, T)` (`1 + Cos[theta]` -> `{Pi}`, `Cos[3 theta]` -> `{Pi/6, Pi/2, 5 Pi/6}`); otherwise the infinite-set convention of `Zeros` |

```
In:  ContourPlot`EstimatePlotRange`Asymptotes[x^3 + y^3 == 3 x y, {x, y}]
Out: {y == -1. - 1. x}
In:  ContourPlot`EstimatePlotRange`SingularPoints[(x^2 + y^2)^2 == 2 (x^2 - y^2)]
Out: {{0., 0.}}
```

## DensityPlot`EstimatePlotRange / VectorPlot`EstimatePlotRange / StreamPlot`EstimatePlotRange

The windows of the field plots (design §18). Each is `HoldAll`, `Protected`,
runs quietly under the 2-D budget, and always returns a finite, ordered,
non-degenerate `{{xmin, xmax}, {ymin, ymax}}`; `[body]` uses the two free
variables in canonical order (else `::novar`, unevaluated).

- `DensityPlot`EstimatePlotRange[f, x, y]` / `[f]`: a density plot shows the
  surface `z = f(x, y)` as colour, so this is `Plot3D`EstimatePlotRange[f, x, y]`
  outright (`Sin[x] Cos[y]` -> `{{-2 Pi, 2 Pi}, {-2 Pi, 2 Pi}}`). Used by
  `DensityPlot[f]` and `DensityPlot[f, x, y]`.
- `VectorPlot`EstimatePlotRange[{vx, vy}, x, y]` / `[{vx, vy}]`: the window of
  the phase portrait. It holds the equilibria (Solve, NSolve, then Newton's
  method from the cells of three grids where both components change sign), the
  isolated singular points (zeros of the components' denominators), the bounding
  points of the singular curves and of the nullclines `vx == 0`, `vy == 0`, the
  limit cycles, and the separatrices that connect a saddle to an equilibrium
  (homoclinic and heteroclinic loops), padded by a quarter of the larger extent;
  each node, focus and centre is shown with its neighbourhood (out to the scale
  of its direction field, at most halfway to the nearest other equilibrium). A
  periodic direction gets two periods (`{y, -Sin[x]}` ->
  `{{-2 Pi, 2 Pi}, {-3, 3}}`); infinitely many equilibria otherwise the least
  `[-S, S]^2` on the 1-2-5 ladder holding five of them. About a lone equilibrium
  or singular point the window's half-width is twice the least radius at which
  the direction field stops being self-similar (directions at `rho` and `rho/2`
  differ by 0.3 rad); a linear field, or one homogeneous about the point, has no
  such scale and gets `+-3` (`{y, -x}`, `{-y, x}/(x^2 + y^2)`). Examples: van der
  Pol `{y, (1 - x^2) y - x}` -> `{{-3.5, 3.5}, {-4.5, 4.5}}` (the cycle whole),
  Lotka-Volterra `{x (1 - y), y (x - 1)}` -> `{{-0.3, 1.8}, {-0.3, 1.8}}`,
  `{y, x - x^3}` -> `{{-2.2, 2.2}, {-1.5, 1.5}}` (both homoclinic loops). A field
  with none of these gets the surface windows of its components, trimmed to
  where the whole field is real (`{Log[x], 1/y}` -> `{{0, 10}, {-10, 10}}`). A
  list of fields gives the hull. Used by `VectorPlot[{vx, vy}]` and
  `VectorPlot[{vx, vy}, x, y]`.
- `StreamPlot`EstimatePlotRange[...]`: the same estimator (a stream plot shows
  the same phase portrait). Used by `StreamPlot[{vx, vy}]` and
  `StreamPlot[{vx, vy}, x, y]`.

Vector-field routines (`[{vx, vy}, {x, y}]` or `[{vx, vy}]`; a list of fields
gives a list):

| Routine | Answer |
|---|---|
| `VectorPlot`EstimatePlotRange`Equilibria` | the zeros of the field, sorted, each `<\|"Point" -> {x, y}, "Type" -> t, "Eigenvalues" -> {l1, l2}, "Index" -> i\|>`; `t` from the trace and determinant of the Jacobian: `"Saddle"`, `"StableNode"`, `"UnstableNode"`, `"StableFocus"`, `"UnstableFocus"`, `"Center"`, `"Degenerate"` (determinant 0; its index from the winding number: `{x^2 - y^2, 2 x y}` has 2). A linear centre is reported `"Center"` only when the return map shows closed orbits (Lotka-Volterra's `{1, 1}`); otherwise it is the weak focus it is (`{y, -x - x^2 y}`: `"StableFocus"`). Infinitely many: `<\|"Points" -> those in the estimated window, "Infinite" -> True, "Period" -> {Px, Py}\|>` |
| `VectorPlot`EstimatePlotRange`Singularities` | `<\|"Points" -> {<\|"Point" -> {x, y}, "Type" -> t, "Index" -> i\|>, ...}, "Curves" -> {{x, y}, ...}\|>`: the zeros of the components' denominators; an isolated one (the denominator keeps one sign and stays away from 0 on small circles about it) is classified by the mean radial and tangential parts of `F/\|F\|` around it (`"Source"`, `"Sink"`, `"Vortex"`, `"SpiralSource"`, `"SpiralSink"`, `"Saddle"` for index -1, `"Other"`); a curve gives its bounding points, `<\|"Points" -> ..., "Infinite" -> True\|>` when it crosses circles of radius `10^4`, `10^5` |
| `VectorPlot`EstimatePlotRange`Nullclines` | `<\|"XNullcline" -> pts, "YNullcline" -> pts\|>`: the bounding points (extremes in `x` and in `y`) of `vx == 0` (the flow is vertical there) and `vy == 0` (horizontal), read from the numerators; an unbounded nullcline gives `<\|"Points" -> ..., "Infinite" -> True\|>` (`{y - x^2, x - 2}`: the parabola's vertex `{0., 0.}`, both infinite) |
| `VectorPlot`EstimatePlotRange`LimitCycles` | the isolated closed orbits about the equilibria and singular points of index +1 in the estimated window (every closed orbit encloses such a point), each `<\|"Around" -> {x, y}, "Point" -> {x, y}, "Extent" -> {{x0, x1}, {y0, y1}}, "Stability" -> "Stable" \| "Unstable"\|>`: sign changes of the drift of the Poincare return map along a ray, over radii `10^-3 .. 10^2` times the window, refined by bisection; the extent from one turn followed in the direction in which the cycle attracts. Van der Pol: one stable cycle, extent `{{-2.009, 2.009}, {-2.678, 2.678}}`; semi-stable cycles are not detected |
| `VectorPlot`EstimatePlotRange`Separatrices` | the four branches of the stable and unstable manifolds of each saddle in the estimated window (at most 8 saddles), followed from the eigenvectors: `<\|"Saddle" -> {x, y}, "Manifold" -> "Unstable" \| "Stable", "To" \| "From" -> the equilibrium reached (a connection), Infinity, or Missing["Unresolved"], "Extent" -> {{x0, x1}, {y0, y1}}\|>` |

```
In:  VectorPlot`EstimatePlotRange`Equilibria[{x (1 - y), y (x - 1)}]
Out: {<|"Point" -> {0., 0.}, "Type" -> "Saddle", "Eigenvalues" -> {-1., 1.}, "Index" -> -1|>,
      <|"Point" -> {1., 1.}, "Type" -> "Center", "Eigenvalues" -> {0. - 1. I, 0. + 1. I}, "Index" -> 1|>}
In:  VectorPlot`EstimatePlotRange`Singularities[{-y, x}/(x^2 + y^2)]
Out: <|"Points" -> {<|"Point" -> {0., 0.}, "Type" -> "Vortex", "Index" -> 1|>}, "Curves" -> {}|>
```

## DiscretePlot`EstimatePlotRange / RevolutionPlot3D`EstimatePlotRange / SphericalPlot3D`EstimatePlotRange

Estimators for the iterator-less forms of three more plotters, `HoldAll` and
quiet like the others. Design: §21 of
[`docs/design/plot_range_estimation.md`](../../design/plot_range_estimation.md).

- `DiscretePlot`EstimatePlotRange[f, n]` / `[f]` gives an integer range `{nmin, nmax}`.
  `f` is read at the integers only, each value evaluated at the exact integer (every
  integer of `[-64, 64]`, then blocks of six at `+-2^7 .. +-2^13`, changes between them
  bisected to the integer), so a sequence with no continuous reading (`Prime[n]`,
  `n!`, `Mod[n, 3]`, `(-1)^n`) is seen as the plot will draw it, and the continuous
  extension (Plot's candidates) only proposes far candidates that the integers beside
  them must confirm (`Sin[Pi n]` is the constant 0). The window: two periods of a
  periodic sequence (`Mod[n, 3]` -> `{-3, 3}`, `Sin[Pi n/6]` -> `{-12, 12}`); else the
  sign changes, extrema and domain ends selected as Plot selects (`Prime[n]` ->
  `{1, 21}`, `n!` starts at 0, `1/n` skips 0, `Sqrt[n - 1000]` -> `{1000, 1020}`), a lone
  feature ten steps to each side (`(n - 1000)^2 + 5` -> `{990, 1010}`), a converging side
  extended until the sequence stays within 5% of the visible deviation from its limit
  (`1/n` -> `{-20, 20}`, `(1 + 1/n)^n` -> `{-23, 21}`), a growth faster than any power
  (exponential or factorial-type) cut where `|f|` has grown 1000-fold past the features
  (`n!` -> `{0, 7}`, `E^n` -> `{-13, 7}`), an eventually constant tail given one step
  of margin (`Binomial[10, n]` -> `{-3, 13}`), and each side ending before a value
  that cannot be drawn (past the machine range, or over 0.05 s to evaluate: `(n!)!`
  -> `{0, 5}`). At least 20 steps where an end is free. A list gives the hull.
- `RevolutionPlot3D`EstimatePlotRange[f, t]` / `[f]` gives `{tmin, tmax}` for the
  profile; the angle stays the full turn. For a height `f`, `t` is the radius: a
  negative `t` would revolve to a second, different surface `z = f(-r)`, so the range is
  `{0, R}` with `[-R, R]` Plot's window of the surface's axial section `f(|t|)` (the
  features of `f` at `t > 0` mirrored, and the axis) -- `t^3 - 3 t` -> `{0, 3.6}`,
  `Exp[-t^2]` -> `{0, 2}`, `Log[t]` -> `{0, 2}`; a periodic `f` gets `R` = its period
  (`Cos[t]` -> `{0, 2 Pi}`); `Sqrt[t - 1]` starts at 1; `f` real only at negative `t`
  gets `{-R, 0}`. For a curve `{x, z}`, ParametricPlot's interval, halved when the
  profile is mirror-symmetric about the axis (its two halves revolve to the same
  surface), keeping the half at positive radius: the sphere `{Cos[t], Sin[t]}` ->
  `{-Pi/2, Pi/2}`, `{t, t^2}` -> `{0, 1.4}`; the torus `{2 + Cos[t], Sin[t]}` keeps
  `{0, 2 Pi}`, `{t, t^3}` keeps both halves (`z = r^3` and `z = -r^3`). Several profiles
  give the hull.
- `SphericalPlot3D`EstimatePlotRange[r, theta, phi]` / `[r]` is always
  `{{0., Pi}, {0., 2 Pi}}`: `r` is a function on the sphere of directions and these
  ranges cover each direction exactly once, so there is nothing to estimate (a
  narrower range drops part of the surface, a wider one repeats it; a radius of period
  `2 Pi/k` in `phi` still has `k` distinct lobes; where `r` is not real the plotter
  leaves the surface out). `[r]` accepts up to two free variables in canonical order
  (the first is the polar angle); three are `SphericalPlot3D`EstimatePlotRange::novar`.

DiscretePlot routines (`[f, n]` or `[f]`; a list gives a list). Points are exact:
integers, and `k + 1/2` for a sign change between `k` and `k + 1`. An unending set is
`<|"Points" -> ..., "Infinite" -> True, "Period" -> p|>` (`"Period"` when the sequence
is periodic).

| Routine | Answer |
|---|---|
| `DiscretePlot`EstimatePlotRange`Domain[f, n]` | runs `{{a, b}, ...}` of consecutive integers where `f` is real (`+-Infinity` for one that continues): `1/n` -> `{{-Infinity, -1}, {1, Infinity}}`, `Sqrt[5000 - n]` -> `{{-Infinity, 5000}}` |
| `DiscretePlot`EstimatePlotRange`SignChanges[f, n]` | `k + 1/2` where `f(k)`, `f(k + 1)` have opposite signs, `k` where `f(k) == 0` (not inside a run of zeros): `n^2 - 10` -> `{-7/2, 7/2}`, `Binomial[10, n]` -> `{-1, 11}` |
| `DiscretePlot`EstimatePlotRange`Extrema[f, n]` | `<\|"Maxima" -> {...}, "Minima" -> {...}\|>`, the local extrema of the sequence (a plateau at both ends): `n + Sin[Pi n]` has none |
| `DiscretePlot`EstimatePlotRange`Period[f, n]` | the least integer period (`Mod[n, 3]` -> 3, `Sin[Pi n/50]` -> 100, a constant -> 1), `Missing["QuasiPeriodic", P]` (`Sin[n]`), or `None` |
| `DiscretePlot`EstimatePlotRange`Growth[f, n]` | `<\|"-Infinity" -> g, "Infinity" -> g\|>`, `g` one of `<\|"Kind" -> "Polynomial", "Degree" -> p\|>`, `<\|"Kind" -> "Exponential", "Base" -> b\|>`, `<\|"Kind" -> "Factorial", "Order" -> c\|>` (`log\|f\| ~ c n log n`: `n!`, `n^n`), `"Bounded"`, `"Undefined"`, `"Unknown"`, read from the largest `\|f\|` in blocks at `2^10 .. 2^13` |
| `DiscretePlot`EstimatePlotRange`Limit[f, n]` | `<\|"-Infinity" -> L, "Infinity" -> L\|>`, machine reals, or `Missing["Unbounded" \| "NotConvergent" \| "Undefined"]`; from `Limit` of `f` or the ladder settling, believed only when 48 scattered integers in `[2^12, 2^13]` stay within half the dense deviation (`Boole[PrimeQ[n]]` does not converge) |
| `RevolutionPlot3D`EstimatePlotRange`MirrorSymmetry[{x, z}, t]` | the parameters `c` with `x(c + u) == -x(c - u)`, `z(c + u) == z(c - u)` (zeros of `x` tested at nine `u`): `{Cos[t], Sin[t]}` -> `{Pi/2, 3 Pi/2}`; a height gives `{0.}` when even |

```
In:  DiscretePlot`EstimatePlotRange[n!, n]
Out: {0, 7}
In:  DiscretePlot`EstimatePlotRange`Growth[2^n, n]
Out: <|"-Infinity" -> <|"Kind" -> "Exponential", "Base" -> 0.5|>, "Infinity" -> <|"Kind" -> "Exponential", "Base" -> 2.|>|>
In:  RevolutionPlot3D`EstimatePlotRange[{Cos[t], Sin[t]}, t]
Out: {-1.5708, 1.5708}
```

### The 3-D plots: ContourPlot3D, RegionPlot3D, ParametricPlot3D

Design: `docs/design/plot_range_estimation.md` §20. All `HoldAll`, `Protected`; the
variables keep their values; messages stay inside.

- `ContourPlot3D`EstimatePlotRange[f, x, y, z]` / `[f]` gives
  `{{xmin, xmax}, {ymin, ymax}, {zmin, zmax}}`. For an equation (or a list; a
  non-equation in a list is read as `f == 0`) the implicit surfaces: the extremes
  of `x`, `y`, `z` on them (`Solve[{h, h_y, h_z}]` ...), singular points, the points
  nearest the origin, axis crossings, grid scans (`S = 1, 10, 100`), the extremes of
  their intersection curves; a 10% margin for bounded surfaces
  (`x^2 + y^2 + z^2 == 1` -> `{-1.2, 1.2}^3`, the ellipsoid `x^2/4 + y^2 + z^2/9 == 1`
  -> `{{-2.4, 2.4}, {-1.2, 1.2}, {-4, 4}}`); a lone feature point eight radii of
  curvature; an unbounded picture a cube, grown until a surface approaching an
  asymptotic cone through the origin stays within 5% of the window of it
  (`x^2 + y^2 - z^2 == 1` -> `{-2.8, 2.8}^3`, `x y z == 1` -> `{-4, 4}^3`), then trimmed
  to the surfaces' extent (`z == x^2 + y^2` -> `{{-2.4, 2.4}, {-2.4, 2.4}, {-0.4, 4}}`).
  For a function, its level surfaces: each axis the hull of the
  `Plot3D`EstimatePlotRange` windows of the two coordinate sections through the
  origin containing it, with the 3-D critical points and the zero surface's bounding
  points; periodic axes two periods (`Sin[x] Sin[y] Sin[z]` -> `{-2 Pi, 2 Pi}^3`). A
  list of functions gives the hull.
- `RegionPlot3D`EstimatePlotRange[pred, x, y, z]` / `[pred]`: the boundary surfaces'
  features that lie on the region's boundary, their intersection curves' extremes,
  the region on grids; a bounded region whole with 10%
  (`z > x^2 + y^2 && z < 4` -> `{{-2.4, 2.4}, {-2.4, 2.4}, {-0.4, 4.4}}`), outside a
  bounded boundary 50% (`x^2 + y^2 + z^2 > 1` -> `{-2, 2}^3`), otherwise a cube with
  the cones (`x y z > 1` -> `{-4, 4}^3`).
- `ParametricPlot3D`EstimatePlotRange[{x, y, z}, t]` / `[{x, y, z}]`: ParametricPlot's
  curve estimator over three components -- one closing period of a closed curve
  (the trefoil `{0, 2 Pi}`), two turns `{0, 2 T}` of a helix
  (`r(t + T) == r(t) + shift`: `{Cos[t], Sin[t], t/5}` -> `{0, 4 Pi}`), two periods of
  the slowest component of a quasi-periodic curve, otherwise the components'
  features or the curve's own scale (`{t, t^2, t^3}` -> `{-1.1, 1.1}`).
  `[{x, y, z}, u, v]` (or two free variables) gives `{{umin, umax}, {vmin, vmax}}` for
  a surface, each point covered once: the sphere
  `{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}` -> `{{0, 2 Pi}, {0, Pi}}`, the torus
  `{{0, 2 Pi}, {0, 2 Pi}}`, the Moebius strip `u` in `{0, 2 Pi}`. A list of curves
  gives the hull.

3-D routines (`[body, {x, y, z}]` or `[body]`; ParametricPlot3D's `[{x, y, z}, t]`
or `[{x, y, z}, {u, v}]`):

| Routine | Answer |
|---|---|
| `ContourPlot3D`EstimatePlotRange`SingularPoints[eq]` | the points `{x, y, z}` with `h == 0` and `grad h == 0` (cone vertices, crossings of sheets); a family gives `<\|"Points" -> ..., "Infinite" -> True\|>` |
| `ContourPlot3D`EstimatePlotRange`SurfaceExtremes[eq]` | `<\|"XMin" -> {{x, y, z}, ...}, "XMax", "YMin", "YMax", "ZMin", "ZMax"\|>`: where a coordinate is locally extreme on the surface, classified by the surface's local graph (saddle-like and singular points excluded) |
| `ContourPlot3D`EstimatePlotRange`CriticalPoints[f]` | `<\|"Minima", "Maxima", "Saddles", "Degenerate"\|>`: the critical points of the function (Solve on the gradient, NSolve on the box), classified by the Hessian (`x^4 + y^4 + z^4 - 2 (x^2 + y^2 + z^2)`: 8, 1, 18) |
| `ContourPlot3D`EstimatePlotRange`AsymptoticCone[eq]` | `<\|"Bounded" -> b, "Cone" -> c, "Radius" -> r\|>`: whether the surface approaches an asymptotic cone through the origin (the hyperboloids, `x y z == 1`; not a paraboloid, a cylinder, a plane off the origin) and the radius from which it stays within 5% of the window of it; a list gives a list |
| `RegionPlot3D`EstimatePlotRange`Bounded[pred]` | `True` when no point of the region lies on spheres of radius `10^4 .. 10^6`; an empty region is bounded |
| `ParametricPlot3D`EstimatePlotRange`TranslationPeriod[{x, y, z}, t]` | `<\|"Period" -> T, "Shift" -> {dx, dy, dz}\|>` for `r(t + T) == r(t) + shift`, `shift != 0` (a helix), or `None` |
| `ParametricPlot3D`EstimatePlotRange`CoveringPeriods[{x, y, z}, {u, v}]` | `{Tu, Tv}`: each periodic parameter's extent covering the surface once (the sphere `{2 Pi, Pi}`), `None` for a non-periodic one |

```
In:  ContourPlot3D`EstimatePlotRange[x^2 + y^2 - z^2 == 1]
Out: {{-2.8, 2.8}, {-2.8, 2.8}, {-2.8, 2.8}}
In:  ContourPlot3D`EstimatePlotRange`SurfaceExtremes[z == x^2 + y^2]
Out: <|"XMin" -> {}, "XMax" -> {}, "YMin" -> {}, "YMax" -> {}, "ZMin" -> {{0., 0., 0.}}, "ZMax" -> {}|>
In:  ParametricPlot3D`EstimatePlotRange`TranslationPeriod[{Cos[t], Sin[t], t/5}]
Out: <|"Period" -> 6.28319, "Shift" -> {0., 0., 1.25664}|>
```

## Plot3D

**Automatic ranges.** `Plot3D[f]`, `Plot3D[f, x, y]` (and with options) choose
both ranges with `Plot3D`EstimatePlotRange`; `Plot3D[f]` takes the two free
variables of `f` in canonical order, else `Plot3D::novar`.

A function with no real value on the domain, an undefined symbol, or
`Plot3D[{}, ...]` is an empty `Graphics3D[{}, ...]`; equal bounds are
`Plot3D::plld` and a non-numeric bound `Plot3D::plln`.

`PlotPoints -> Automatic` and `MaxRecursion -> Automatic` keep the defaults;
`PlotPoints -> {nx, ny}` (or `{n}`) samples the adaptive base grid at the finer
of the two (the refinement then follows the surface).

`Mesh` (default `Automatic`) draws lines of constant `x` and `y`, each one
`Line` through the sampled surface (interpolated between sample rows, broken
where the surface is undefined): `Automatic` 15 equally spaced lines per
direction, `n` / `{nx, ny}` that many, `{{x1, ...}, {y1, ...}}` at those
values, `All` one per interior sample row, `Full` one per initial row, `None`
(or 0) none. `MeshStyle` styles them (default `GrayLevel[0.15]`).

`PlotStyle` is the style of the surface: it heads the surface's primitives
(`First[Plot3D[..., PlotStyle -> Red][[1]]]` is `RGBColor[1, 0, 0]`) and is
not an option of the result, so `Show` keeps it on this surface only.  A
numeric `PlotRange` is stored resolved over the `x` and `y` domain:
`PlotRange -> 1` is `{{xmin, xmax}, {ymin, ymax}, {-1.0, 1.0}}`.

**Automatic vertical range at a pole.** With `PlotRange` absent or `Automatic`,
the vertical band leaves out the spike of a pole, as `Plot` does for a curve:
`Plot3D[x^2/(1 - x^2 - y^2)]` shows `z` in about `{-10, 9}`, not
`{-177, 9604}`. A pole is a sample outside the robust band (median ± 4 MADs)
that is a local extreme with a jump wider than the band, and from which a
probe along the axes and diagonals finds values 100 times those around it.
A surface that only rises (`E^(3 x)`), a narrow peak
(`Exp[-100 (x^2 + y^2)]`) and a bowl keep their full extent and store no
range. When a band is trimmed it is stored as
`PlotRange -> {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}}`, the cells whose edge
crosses a pole (a sign change that grows under bisection) are left out, so
no face joins the two sides, and the cells where the surface leaves the band
are drawn from 4 × 4 sub-cells. The complete surface is kept, so
`Show[..., PlotRange -> All]` shows the spike. The 3-D window and raster
export now clip to a numeric `PlotRange` on every axis it fixes; before, they
framed the data and ignored it.

Samples and displays a function of two real variables as a surface.
- `Plot3D[f, {x, xmin, xmax}, {y, ymin, ymax}]`: samples `f` over a uniform
  grid on `[xmin,xmax] x [ymin,ymax]`, opens an orbit-camera window showing
  the surface, and returns it as a `Graphics3D[{Polygon[...], ...}, opts]`
  object. Each grid cell becomes one quad `Polygon[]`. A cell with some
  corners outside the real domain (or failing `RegionFunction`) is clipped
  at the boundary rather than dropped; see **Domain boundaries** below.
- `Plot3D[{f1, f2, ...}, {x,...}, {y,...}]`: plots several surfaces over the
  same domain, each in a distinct palette colour (the same `ColorData[97]`
  palette `Plot` uses).
- `Plot3D[f, {x,...}, {y,...}, opts...]`: as above, with options below.
- `HoldAll`: `f` and both iterator specs are not pre-evaluated.

Options: see **Feature summary** above. `HoldAll`, `Protected`. `ExclusionStyle` (default `GrayLevel[0.35]`) styles boundary edges when `RegionFunction` is active. `Options[Plot3D]` returns the full defaulted set (`Axes`, `Background`, `BoxRatios`, `ColorFunction`, `ColorFunctionScaling`, `ExclusionStyle`, `ImageSize`, `Lighting`, `MaxRecursion`, `Mesh`, `PlotLabel`, `PlotPoints`, `PlotRange`, `PlotStyle`, `RegionFunction`, `Ticks`).

**Domain boundaries.** Where a cell side runs from an accepted sample to one
that is not a finite real (or that `RegionFunction` rejects), the side is
bisected from the accepted end with the same evaluator, and the cell becomes the
clipped polygon (triangle to hexagon), so `Sqrt[1 - x^2 - y^2]` reaches its
equator instead of stopping a cell short. Both cells beside a side share one
search, so they meet at the same point and height. The cut is kept only when the
height settles there: three probes inside the cut, each `2^-10` of the last,
must show differences shrinking by at least half. That accepts any root
`(c - r)^p` with `p >= 0.1` and rejects logarithmic and power poles (a cell at
`Log[1 - x^2 - y^2]`'s rim stays open). A surface flat up to rounding noise is
accepted as settled. A cell whose two accepted corners are diagonal is one
hexagon when the middle of the cell is in the domain, else two triangles (the
saddle of `Sqrt[x y]`). An isolated failed sample (`1/x` at `x = 0`) leaves its
cells open, and features entirely between samples can be missed. Mesh lines run
to the cut. The cut's outline is drawn in `BoundaryStyle` (default black;
`BoundaryStyle -> None` hides it); with `RegionFunction` and no `BoundaryStyle`
the outline keeps `ExclusionStyle`. When a style other than a plain colour is
involved (`Opacity`, a `Directive`, an alpha colour), the faces, mesh and
outline of each surface sit in their own sibling lists, so `PlotStyle ->
Opacity[0.3]` makes the faces transparent and leaves the mesh and outline
opaque.

`BoxRatios -> {rx, ry, rz}` sets the display box's side-length ratios,
independent of the data ranges (the reference semantics). The default is
**`{1, 1, 0.4}`**: each axis is normalised to its data span and scaled by its
ratio, so a shallow z-range still reads as a surface instead of a flattened
sheet. A raw `Graphics3D[...]` with no `BoxRatios` renders at true scale.

`PlotStyle -> color` on a single surface renders it in that solid colour,
overriding the automatic `"Viridis"` height gradient (an explicit
`ColorFunction` still wins over both). With one surface, a flat list such as
`PlotStyle -> {Opacity[0.5], Green}` applies both directives. With several
surfaces the entries cycle, one per surface. A style without a colour, such as
`Opacity[0.5]`, keeps the default or the corresponding palette colour.
Use a nested list or a `Directive` to group the styles for one entry.

`Axes -> True` (the `Plot3D` default) draws the bounding box with ticks on each
of the three edges meeting at the `(xmin, ymin, zmin)` corner. **Major ticks**
land on the shared `nice_step` values, are labelled, and point **inward** (into
the box), with the value set just **outside**; **minor sub-ticks** subdivide
each major interval (shorter, unlabelled) using the same `frame_minor_divs`
policy as the 2D frame — a major step of 1 splits into 5, 2 into 4, 5 into 5, so
minors always fall on round values. Tick geometry is computed per render in
screen space, so mark lengths stay constant under `BoxRatios` scaling and any
camera orientation; labels always show true data values regardless of the
`BoxRatios` transform.

`Ticks` controls those axis ticks (`Axes -> True` must be in effect):

- `Ticks -> Automatic` (default) — adaptive major + minor ticks as above.
- `Ticks -> None` — the box is still drawn, but with no ticks or labels.
- `Ticks -> {xspec, yspec, zspec}` — one spec per axis (a missing trailing
  entry defaults to `Automatic`). Each spec is one of:
  - `Automatic` — adaptive major + minor ticks for that axis;
  - `None` — no ticks on that axis;
  - a list of positions `{v1, v2, ...}` — a labelled major tick at each `vi`
    (label is the number), with **no** minor sub-ticks;
  - a list of `{position, label}` pairs — as above but with an explicit label
    (a string is used verbatim; anything else is printed). A bare number and a
    `{position, label}` pair may be mixed in the same list.
- A `PlotPoints` grid no machine can hold (`PlotPoints -> 2^32`) emits `General::nomem` and throws the memory `SystemException` (audit Plot3D#1).

```mathematica
In[1]:= Plot3D[Sin[x] Cos[y], {x, -3, 3}, {y, -3, 3}]
Out[1]= -Graphics3D-

In[1b]:= Plot3D[Sin[x] Cos[y], {x, -3, 3}, {y, -3, 3}, Ticks -> None]
Out[1b]= -Graphics3D-  (* box drawn, no ticks *)

In[1c]:= Plot3D[Sin[x] Cos[y], {x, -3, 3}, {y, -3, 3},
           Ticks -> {{{-3, "left"}, {0, "mid"}, {3, "right"}}, {-2, 2}, Automatic}]
Out[1c]= -Graphics3D-  (* custom x labels, explicit y positions, automatic z *)

In[2]:= Plot3D[x^2 - y^2, {x, -2, 2}, {y, -2, 2}, ColorFunction -> "Rainbow", Mesh -> None]
Out[2]= -Graphics3D-  (* Rainbow maps z-height to hue *)

In[3]:= Plot3D[x + y, {x, -2, 2}, {y, -2, 2}, RegionFunction -> Function[{x, y, z}, x^2 + y^2 < 4]]
Out[3]= -Graphics3D-  (* exclusion boundary drawn in default GrayLevel[0.35] *)

In[4]:= Plot3D[x + y, {x,-2,2}, {y,-2,2},RegionFunction -> Function[{x,y,z}, x^2+y^2 <4],ExclusionStyle -> RGBColor[1, 0.3, 0]]
Out[4]= -Graphics3D-  (* exclusion boundary in orange *)

In[5]:= Plot3D[{Sin[x + y], Cos[x - y]}, {x, -2, 2}, {y, -2, 2}]
Out[5]= -Graphics3D-  (* palette colors for each surface *)

In[6]:= Plot3D[{x^2, x^2 + 1}, {x,-2,2}, {y,-2,2},PlotStyle -> {Blue, Red}]
Out[6]= -Graphics3D-  (* explicit per-surface colors *)

In[7]:= Plot3D[Sin[x] Cos[2 y], {x, -5, 5}, {y, -5, 5}, BoxRatios -> {1, 1, 1}]
Out[7]= -Graphics3D-  (* cube box: z filled to full height (default is {1,1,0.4}) *)
```

## ParametricPlot
`ParametricPlot[{x, y}]`, `ParametricPlot[{x, y}, t]` and `ParametricPlot[{x, y}, u, v]`
(with or without options) choose the parameter ranges with
`ParametricPlot`EstimatePlotRange`: a body with one free variable is a curve, with
two a region; `ParametricPlot::novar` (unevaluated) otherwise.

A computed table can supply several curves in each row.
`ParametricPlot[Table[{{t,a},{t,a+1/2}}, {a,0,2}], {t,0,1}]`
draws six curves. Multiple rows of consecutive coordinate pairs work too.
`ParametricPlot3D` uses triples. This applies to one-parameter curves.

`ColorFunction` receives `f[x, y, t]` for a curve (each scaled to `[0, 1]` unless
`ColorFunctionScaling -> False`), so `Hue[#]&` colours by `x`. `Mesh` uses the
shared grammar: on a curve `n` marks `n` points equally spaced in `t`, `{t1, ...}`
points at those `t`, `All` every sample, `Full` the initial samples; on a region
`n` / `{n1, n2}` draws lines of constant `t` and `r`; `MeshStyle` styles them. The default `PlotPoints` is 50 for a curve and
75 for the two-iterator region. A body never numeric on the range is an empty
`Graphics[{}, ...]`; equal bounds are `ParametricPlot::plld` and a stray argument
`ParametricPlot::nonopt` (as for `Plot`). The messages of a sample at a singular
point (`1/t` at `t = 0`, also through `PolarPlot`) are muted: that point is
simply excluded.

A curve is broken at the poles of its components in `t` that lie inside the
range (`Tan`/`Sec`/`Cot`/`Csc` arguments, negative powers: the pole kinds of Plot's
`Exclusions -> Automatic`), so a pole is a gap, not a stroke across the picture.
With an automatic `PlotRange` (none given, or `Automatic`) and no `RegionFunction`,
each coordinate's runaway tails at such a break are trimmed from the displayed range
exactly as Plot trims its y-band (the robust range of the samples, the outer
endpoints and interior turning points kept), and the result carries the resolved
`PlotRange`; the complete lines stay in the primitives for `Show[..., PlotRange -> All]`.
`ParametricPlot[{1/t, t}]` shows `x` in `+-2.97`, `y` in `+-4`; `PolarPlot[Tan[t]]`
`x` in `+-1`. The pieces between poles are sampled against the robust scale of the
whole curve, so the stretch next to a pole is not coarsened.

`RegionFunction` receives `f[x, y, u]` (`f[x, y, u, v]` for a surface), as in the
reference; a function of the point alone is still read.

Samples and displays a parametric planar curve or filled region.

**One-iterator form** — parametric curve:
- `ParametricPlot[body, {t, tmin, tmax}]`: evaluates `body` (which must
  produce a 2-element numeric list `{x, y}`) for each sampled `t` value;
  returns `Graphics[{Line[...], ...}, opts]`. `body` may be a literal `{fx,
  fy}` or any expression that evaluates to `{x, y}` (e.g. `r {Cos[t], Sin[t]}`
  with `r` set to a number elsewhere).
- `ParametricPlot[{{body1}, {body2}, ...}, {t, tmin, tmax}]`: plots multiple
  curves over the same parameter range in distinct palette colours.

**Two-iterator form** — filled parametric region:
- `ParametricPlot[body, {t, tmin, tmax}, {r, rmin, rmax}]`: samples a
  `PlotPoints × PlotPoints` grid of `(t, r)` pairs, maps each pair to `(x, y)`
  via `body`, and emits filled `Polygon[{p00,p10,p11,p01}]` quads for each
  valid grid cell.  Produces `Graphics[{Polygon[...], ...}, opts]`.  `Mesh ->
  All` overlays the grid lines.  The fill is **solid** by default; use
  `PlotStyle -> {color, Opacity[a]}` to get a transparent region.
- `PlotPoints -> {n1, n2}` samples `n1` points in `t` and `n2` in `r`
  (`(n1-1)(n2-1)` quads); `PlotPoints -> n` is `{n, n}` and `Automatic` keeps
  the default 75.  A grid too large to allocate emits `General::nomem`.

`HoldAll`, `Protected`. Options: see **Feature summary** above. The default `AspectRatio` is `Automatic`, so one unit along x is as long as one unit along y (an ellipse stays an ellipse); an explicit `AspectRatio` is honoured.

```mathematica
(* --- One-iterator: curves --- *)
In[1]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}]
Out[1]= -Graphics-  (* unit circle, AspectRatio -> Automatic *)

In[2]:= ParametricPlot[{Sin[2 t], Sin[3 t]}, {t, 0, 2 Pi}]
Out[2]= -Graphics-  (* Lissajous figure *)

In[3]:= ParametricPlot[{{Cos[t], Sin[t]}, {2 Cos[t], Sin[t]}}, {t, 0, 2 Pi}]
Out[3]= -Graphics-  (* two curves in palette colours *)

In[4]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi},
          ColorFunction -> (Hue[#] &)]
Out[4]= -Graphics-  (* rainbow-colored circle *)

In[5]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi},
          RegionFunction -> Function[{x, y}, x > 0]]
Out[5]= -Graphics-  (* right semicircle only *)

In[6]:= ParametricPlot[2 {Cos[t], Sin[t]}, {t, 0, 2 Pi}]
Out[6]= -Graphics-  (* computed body (not a literal List) -- works fine *)

(* --- Two-iterator: filled regions --- *)
In[7]:= ParametricPlot[{r Cos[t], r Sin[t]}, {t, 0, 2 Pi}, {r, 1, 2}]
Out[7]= -Graphics-  (* annular region, r from 1 to 2 *)

In[8]:= ParametricPlot[r^2 {Sqrt[t] Cos[t], Sin[t]},
          {t, 0, 3 Pi/2}, {r, 1, 2}]
Out[8]= -Graphics-  (* weighted spiral region *)

In[9]:= ParametricPlot[{r Cos[t], r Sin[t]}, {t, 0, 2 Pi}, {r, 1, 2},
          Mesh -> All]
Out[9]= -Graphics-  (* with grid lines overlaid *)
```

## PolarPlot
`PolarPlot[r]` and `PolarPlot[r, theta]` (with or without options) choose the angle
range with `PolarPlot`EstimatePlotRange` (one closing angle of a closed curve);
`PolarPlot::novar` (unevaluated) when `r` has two or more free variables. A
constant radius (`PolarPlot[2]`, `PolarPlot[{1, 2}]`) is drawn over one turn,
`{0, 2 Pi}`, of an angle it does not mention.

`Options[PolarPlot]` lists its defaults (`PlotPoints -> 75`, `AspectRatio -> Automatic`,
`PolarAxes -> False`, ...). A sample at a singular point (`1/t` at `t = 0`) is
excluded without a message.

Plots one or more curves given in polar coordinates `r(theta)`, converting
to Cartesian `{r*Cos[theta], r*Sin[theta]}` and sampling adaptively.  Returns a
`Graphics[...]` object (auto-displayed).

- `PolarPlot[r, {theta, tmin, tmax}]` — single polar curve.
- `PolarPlot[{r1, r2, ...}, {theta, tmin, tmax}]` — multiple curves in
  distinct palette colours.

`HoldAll`, `Protected`. Negative `r` values plot in the opposite direction. Default `AspectRatio -> Automatic` (equal unit length on x and y). Options: same as `ParametricPlot`; see **Feature summary** above. `PolarAxes -> True` is accepted but polar grid overlay is not yet rendered.

```mathematica
In[1]:= PolarPlot[1, {t, 0, 2Pi}]
Out[1]= -Graphics-  (* unit circle *)

In[2]:= PolarPlot[Sin[2t], {t, 0, 2Pi}]
Out[2]= -Graphics-  (* four-petal rose *)

In[3]:= PolarPlot[{1, 2}, {t, 0, 2Pi}, PlotStyle -> {Blue, Red}]
Out[3]= -Graphics-  (* two concentric circles *)

In[4]:= PolarPlot[t, {t, 0, 4Pi}, ColorFunction -> "Rainbow"]
Out[4]= -Graphics-  (* Archimedean spiral, rainbow-coloured *)

In[5]:= PolarPlot[Sin[2t], {t, 0, 2Pi}, Mesh -> All, PlotLabel -> "Rose"]
Out[5]= -Graphics-  (* rose with sample-point overlay and title *)
```

## PolarAxes
`PolarPlot` option: `True` requests a polar grid overlay (radial circles at
regular intervals plus angular degree/radian labels). Currently accepted and
documented but not yet rendered; Cartesian axes are drawn instead.

```mathematica
(* accepted on PolarPlot; Cartesian axes are drawn until the polar grid overlay lands *)
In[1]:= PolarPlot[1, {t, 0, 2 Pi}, PolarAxes -> True]
Out[1]= -Graphics-

(* the option is passed through verbatim as a Rule onto the Graphics[] object *)
In[2]:= Cases[PolarPlot[Sin[2 t], {t, 0, 2 Pi}, PolarAxes -> True], (PolarAxes -> v_) :> v, Infinity]
Out[2]= {True}

(* an inert, Protected option keyword -- it has no own-values of its own *)
In[3]:= {Head[PolarAxes], MemberQ[Attributes[PolarAxes], Protected]}
Out[3]= {Symbol, True}
```

## ParametricPlot3D
**Automatic ranges.** `ParametricPlot3D[{x, y, z}]`, `[{x, y, z}, t]` (a curve) and
`[{x, y, z}, u, v]` (a surface), with or without options, choose the parameter
ranges with `ParametricPlot3D`EstimatePlotRange`; a body of one free variable is a
curve, of two a surface, else `ParametricPlot3D::novar`.

A body never numeric on the range is an empty `Graphics3D[{}, ...]`; a singular
sample's messages are muted (the point is excluded); equal bounds are
`ParametricPlot3D::plld`. `Options[ParametricPlot3D]` lists its defaults.

`Mesh` (default `Automatic`): a surface draws lines of constant `u` and `v`
through the shared grid mesh (`Automatic` 15 per direction, `n`, `{n1, n2}`,
positions, `All`, `Full`, `MeshStyle`); a curve draws points (`All` every
sample, `n` or `{t1, ...}` at those parameter values). `PlotPoints -> {n}`
samples `n` in the first parameter and the default in the second. `PlotStyle`
heads each curve's or surface's primitives (a list cycles over the bodies) and
is not stored as an option.

Samples and displays a parametric 3D space curve or surface patch, returning
a `Graphics3D[...]` object rendered in an orbit-camera window.

**One-iterator form** — parametric space curve:
- `ParametricPlot3D[body, {t, tmin, tmax}]`: evaluates `body` (which must
  produce a 3-element numeric list `{x, y, z}`) for each sampled `t` value;
  returns `Graphics3D[{Line[...], ...}, opts]`. `body` may be a literal
  `{fx, fy, fz}` or any expression that evaluates to `{x, y, z}`.
- `ParametricPlot3D[{{body1}, {body2}, ...}, {t, tmin, tmax}]`: plots
  multiple space curves over the same parameter range in distinct palette
  colours.

**Two-iterator form** — parametric 3D surface patch:
- `ParametricPlot3D[body, {t, tmin, tmax}, {u, umin, umax}]`: samples a
  `PlotPoints × PlotPoints` grid of `(t, u)` pairs, maps each to `{x, y, z}`
  via `body`, and emits filled `Polygon[{p00,p10,p11,p01}]` quads for each
  valid grid cell. Produces `Graphics3D[{Polygon[...], ...}, opts]`.
- `PlotPoints -> {n1, n2}` samples `n1` points in `t` and `n2` in `u`
  (`(n1-1)(n2-1)` quads; `PlotPoints -> {2, 2}` draws one flat, unmeshed
  quad); `PlotPoints -> n` is `{n, n}` and `Automatic` keeps the default 25
  (issue #193).  A grid too large to allocate emits `General::nomem`.

`HoldAll`, `Protected`. Options: see **Feature summary** above. `ColorFunction` receives scaled spatial `{xs,ys,zs}` coordinates (not parameter values). `RegionFunction` is tried as `f[x,y,z]` first, then `f[x,y]`. Interactive controls same as `Plot3D`.

An explicit `BoundaryStyle -> {Black, Thick}` draws the outer edges of the
sampled parameter rectangle, independently of `Mesh`. Each patch owns its
outline, including both sides of a periodic seam. Edges without an incident
quad are omitted. This does not trace interior cuts of `RegionFunction`.
`None` and `Automatic` leave the outline off.

As in `Plot3D`, a flat `PlotStyle` list applies all its directives to a single
curve or patch. For example, `PlotStyle -> {AbsoluteThickness[3], Green}`
stores both directives on one curve (the 3D renderer draws the colour; it has
no line width, so the thickness is kept in the expression only). With two
curves it gives the thickness to the first and the colour to the second. Each
of several curves or surfaces is scoped in its own list, `{style, prims...}`,
so a directive of one (`Opacity[0.5]`) does not reach the next, and the legend
swatches take the colours actually drawn. `PlotStyle -> {}` keeps the default
colour.

```mathematica
(* --- One-iterator: space curves --- *)
In[1]:= ParametricPlot3D[{Cos[t], Sin[t], t/5}, {t, 0, 4 Pi}]
Out[1]= -Graphics3D-  (* helix *)

In[2]:= ParametricPlot3D[{Sin[2 t] Cos[t], Sin[2 t] Sin[t], Cos[t]}, {t, 0, 2 Pi}]
Out[2]= -Graphics3D-  (* spherical Lissajous *)

In[3]:= ParametricPlot3D[{{Cos[t], Sin[t], 0}, {Cos[t], 0, Sin[t]}}, {t, 0, 2 Pi}]
Out[3]= -Graphics3D-  (* two circles in different planes *)

In[4]:= ParametricPlot3D[{Cos[t], Sin[t], t/5}, {t, 0, 4 Pi},
          ColorFunction -> "Rainbow"]
Out[4]= -Graphics3D-  (* hue sweeps with z-height *)

In[5]:= ParametricPlot3D[{Cos[t], Sin[t], t/5}, {t, 0, 4 Pi}, Mesh -> All]
Out[5]= -Graphics3D-  (* with sample dots *)

(* --- Two-iterator: surface patches --- *)
In[6]:= ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]},
          {u, 0, 2 Pi}, {v, 0, Pi}]
Out[6]= -Graphics3D-  (* unit sphere *)

In[7]:= ParametricPlot3D[{(2 + Cos[v]) Cos[u], (2 + Cos[v]) Sin[u], Sin[v]},
          {u, 0, 2 Pi}, {v, 0, 2 Pi}]
Out[7]= -Graphics3D-  (* torus, R=2, r=1 *)

In[8]:= ParametricPlot3D[{u Cos[v], u Sin[v], u},
          {u, 0, 2}, {v, 0, 2 Pi},
          ColorFunction -> "Rainbow", Mesh -> All]
Out[8]= -Graphics3D-  (* cone with rainbow coloring and mesh *)

In[9]:= ParametricPlot3D[{{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]},
          {2 Cos[u] Sin[v], 2 Sin[u] Sin[v], 2 Cos[v]}},
          {u, 0, 2 Pi}, {v, 0, Pi}]
Out[9]= -Graphics3D-  (* two concentric spheres in palette colours *)

In[10]:= ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]},
           {u, 0, 2 Pi}, {v, 0, Pi}, Lighting -> None]
Out[10]= -Graphics3D-  (* flat color, no shading *)
```

## RevolutionPlot3D

`RevolutionPlot3D[f, {t, a, b}]` rotates the profile `{t, 0, f}` about
the z axis. A pair `{x, z}` gives the profile `{x, 0, z}`, a triple
`{x, y, z}` gives a space curve, and a list of profiles draws several
surfaces in one `Graphics3D`; several heights are written `{{f1}, {f2}}`.
An optional third argument `{p, lo, hi}` restricts the turn to an angle interval in radians. The default is a
full turn. The expression can depend on both parameters.

`RevolutionAxis` specifies a direction through the origin. Use `"X"`,
`"Y"`, `"Z"` or a nonzero three-vector (default `{0, 0, 1}`). Rotation
follows `RotationMatrix[p, axis]`. Surface sampling and the other options
are those of [ParametricPlot3D](#parametricplot3d), so `RegionFunction` and
`ColorFunction` receive the Cartesian point and the two parameters, not the
radius. `PlotLegends -> "Expressions"` labels each surface with the profile as
given. A malformed iterator is `RevolutionPlot3D::pllim`.

**Automatic range.** `RevolutionPlot3D[f]`, `RevolutionPlot3D[f, t]` (and with
options) choose the profile range with `RevolutionPlot3D`EstimatePlotRange` (a height's
`t` is the radius, `{0, R}`; a mirror-symmetric curve is drawn once up to the mirror)
and revolve through the full turn. No free variable is `RevolutionPlot3D::novar`.

```wolfram
RevolutionPlot3D[x^2, {x, 0, 1}, {p, 0, Pi}, Mesh -> None]
RevolutionPlot3D[{2 + Cos[t], Sin[t]}, {t, 0, 2 Pi}, PlotPoints -> {31, 61}]
RevolutionPlot3D[x^2, {x, 0, 1}, RevolutionAxis -> "X"]
```

## SphericalPlot3D

`SphericalPlot3D[r, {t, a, b}, {p, c, d}]` samples the radius `r` at
polar angle `t` from the positive z axis and azimuth `p` from the
positive x axis toward the positive y axis. Angles are in radians.
Each point is `r {Sin[t] Cos[p], Sin[t] Sin[p], Cos[t]}`.
The radius may be negative. A list of radii gives several surfaces
in a single `Graphics3D`. Sampling and options are those of
[ParametricPlot3D](#parametricplot3d) (`RegionFunction` and `ColorFunction`
receive the Cartesian point and the two angles, not the radius).
`PlotLegends -> "Expressions"` labels each surface with its radius. A malformed
iterator is `SphericalPlot3D::pllim`.

**Automatic range.** `SphericalPlot3D[r]`, `SphericalPlot3D[r, t, p]` (and with
options) use the canonical ranges `{t, 0, Pi}`, `{p, 0, 2 Pi}`, which cover every
direction once (`SphericalPlot3D`EstimatePlotRange`: nothing to estimate). A radius of
one free variable is read as a function of the polar angle, a constant as a sphere;
three free variables are `SphericalPlot3D::novar`.

```wolfram
SphericalPlot3D[1 + Cos[t], {t, 0, Pi}, {p, 0, 2 Pi}, Mesh -> None]
SphericalPlot3D[{1, 2}, {t, 0, Pi}, {p, 0, 3 Pi/2}, PlotStyle -> {Red, Blue}]
```

## ListPlot
A `Joined -> True` line breaks at a missing entry (`ListPlot[{1, x, 3, 4},
Joined -> True]` draws only the segment from `{3, 3}` to `{4, 4}`). A stray
argument is `General::nonopt`, a bad `DataRange` value `ListPlot::drng`, and an
option that is neither ListPlot's, a `Graphics` option nor a recognised plotting
option is `ListPlot::optx` -- each leaving the call unevaluated rather than passing
the option into the result. `Filling -> {i -> {target, style}}` fills dataset `i`
only, in that style. A numeric `PlotRange` is stored resolved with the data's x
extent as the domain: `ListPlot[{1, ..., 6}, PlotRange -> 3]` stores
`{{1.0, 6.0}, {-3.0, 3.0}}`.

A list of pairs in which some pair is not numeric (`{{1, 2}, {3, x}}`) is still a
list of points, with the non-numeric pair missing -- not several height datasets.

Plots explicit data as a point (scatter) plot, returning a
`Graphics[{Point[...], ...}, opts]` object rendered through the same engine
as `Plot`/`Show`. Unlike `Plot` (which is `HoldAll` so its function body stays
symbolic), `ListPlot`'s data is concrete and **is** evaluated, so
`ListPlot[Range[10]]` and `ListPlot[Table[i^2, {i, 5}]]` work.

Data is classified into one or more datasets:

- `ListPlot[{y1, ..., yn}]` — a flat list of **heights**, plotted as the
  points `{i, yi}` (`x` running over `DataRange`, default `1` to `n`).
  Non-numeric entries are treated as missing and skipped (their index slot is
  still consumed).
- `ListPlot[{{x1, y1}, ..., {xn, yn}}]` — a list of **coordinate pairs**,
  plotted as the given points (a scatter plot).
- `ListPlot[{data1, data2, ...}]` — several **datasets** (any element that is
  itself a sublist and not a flat pair list), each drawn in a distinct palette
  colour (`ColorData[97]`, as for multi-curve `Plot`).

A non-list argument, an empty list, or all-missing data leaves `ListPlot`
unevaluated.

Options: see **Feature summary** above. Defaults: `Axes -> True`, `AspectRatio -> 1/GoldenRatio`. Marker size adapts to scatter density; an explicit `PointSize` overrides it.

```mathematica
In[1]:= ListPlot[{1, 4, 9, 16, 25}]
Out[1]= -Graphics-

In[2]:= ListPlot[{{0, 0}, {1, 1}, {2, 4}, {3, 9}}]
Out[2]= -Graphics-

In[3]:= ListPlot[{{1, 1}, {2, 4}, {3, 9}}, Joined -> True]
Out[3]= -Graphics-

In[4]:= ListPlot[{Table[Sin[n], {n, 20}], Table[Cos[n], {n, 20}]},
            PlotLegends -> {"sin", "cos"}]
Out[4]= -Graphics-

In[5]:= ListPlot[{1, 4, 9, 16}, Filling -> Axis]
Out[5]= -Graphics-
```

## DiscretePlot

`DiscretePlot[f, {n, nmin, nmax, dn}]` evaluates a function at the values of
a `Table` iterator and returns one `Graphics`. The default step is 1.
`{n, nmax}` starts at 1. Use `{n, {x1, x2, ...}}` for explicit positions.
The samples appear in order of increasing abscissa. The iterator is local.
Exact iterator values (integers, rationals) are evaluated exactly, as `Table`
does, and only the result is made numeric (`DiscretePlot[Mod[3^n, 10], {n, 38,
41}]` draws 9, 7, 1, 3); a machine-real iterator is compiled. A series with no
numeric value keeps its place in the palette, styles and legends.

A list of functions gives several series. Nested lists are flattened. The point, line, fill, style and
legend code is shared with [ListPlot](#listplot). The default filling
draws stems to the axis. `Joined -> True` connects adjacent samples and
fills to the axis. `Filling -> None` removes the fill. A missing ordinate
breaks a joined line. The iterator supplies the horizontal coordinates.

**Automatic range.** `DiscretePlot[f]`, `DiscretePlot[f, n]` (and with options)
choose an integer range with `DiscretePlot`EstimatePlotRange`, reading `f` at the
integers only (`DiscretePlot[Prime[n]]` plots `{n, 1, 21}`, `DiscretePlot[Mod[n, 3]]`
two periods `{n, -3, 3}`). No free variable is `DiscretePlot::novar`.

```wolfram
DiscretePlot[n^2, {n, 5}]
DiscretePlot[Sin[t], {t, 0, 6, 1/2}, Filling -> None, Joined -> True]
DiscretePlot[{x, x^2}, {x, {0, 1, 3}}, PlotStyle -> {Red, Blue}]
```

## StreamPlot

**Automatic ranges.** `StreamPlot[{vx, vy}]`, `StreamPlot[{vx, vy}, x, y]` (and
with options) choose both ranges with `StreamPlot`EstimatePlotRange` (the phase
portrait's window; a list of fields gives the hull); `StreamPlot[{vx, vy}]`
takes the two free variables in canonical order, else `StreamPlot::novar`.

Traces **evenly-spaced** streamlines of a 2-D vector field `{vx, vy}`
(Jobard–Lefebvre placement). Each line is grown in both directions from
its seed by RK4 integration of the *normalized* field — a fixed arc-length
step, so point spacing and rendered curvature stay uniform regardless of
local speed — and runs until it nears another line, leaves the domain,
reaches a critical point, or closes on itself (so a rotational field draws
whole circles). A uniform hash grid keeps the lines evenly spaced and from
overlapping. Each line is rendered in the reference's **dashed-arrow style** — a
run of short dashes (each a curve-following `Line[...]` capped by a small filled
arrowhead triangle at its downstream tip) separated by gaps — so the flow
direction reads everywhere and neighbouring lines stay distinct; the result is a
`Graphics[...]` object
(auto-displayed). (`StreamAnimate -> True` instead emits one unbroken
`AnimatedStreamline[...]` per line, whose particle dots flow in an interactive
window.)

`StreamPoints` sets the line density (higher → more, closer lines; default 25);
`StreamScale -> s` caps each line's arc length at `s`·(domain diagonal),
while the default (and `None`/`Automatic`) lets every line run to its
natural end.

`HoldAll`, `Protected`. Options: see **Feature summary** above. Defaults: `Frame -> True`, `Axes -> False`, `AspectRatio -> 1`. `ColorFunction` is an alias for `StreamColorFunction`. The result is built from `Line[...]` dashes with small `Polygon` arrowheads (no `Arrow` primitives). Several fields `StreamPlot[{{vx, vy}, {wx, wy}, ...}, ...]` overlay one set of streamlines per field, each in its own palette colour (unless `StreamStyle` or a `ColorFunction` is given). A field with no streamline (`{0, 0}`) is an empty plot, `Graphics[{}, ..., PlotRange -> {{xmin, xmax}, {ymin, ymax}}]`.

**`StreamAnimate -> True | False`** (default `False`): when `True`, each
streamline is emitted as `AnimatedStreamline[...]` instead of `Line[...]`.
The shape draws identically either way, but in an interactive window (a
`Show`/`StreamPlot` window, or embedded in `Animate`/`Manipulate`) a few
particle dots additionally flow along each streamline in real time,
following the field's actual downstream direction — a genuinely new
capability, not a gap-fill: the reference's `StreamPlot` has no equivalent.
No window-opening call is needed for the animation itself; the interactive
renderer already redraws continuously, so the dots animate for free the
moment the result is shown.

```mathematica
StreamPlot[{vx, vy}, {x, xmin, xmax}, {y, ymin, ymax}]
StreamPlot[{vx, vy}, {x, xmin, xmax}, {y, ymin, ymax}, opts...]
```

```mathematica
(* --- Basic stream plots --- *)
In[1]:= StreamPlot[{-y, x}, {x, -2, 2}, {y, -2, 2}]
Out[1]= -Graphics-   (* circular rotation *)

In[2]:= StreamPlot[{1 - y^2, x}, {x, -3, 3}, {y, -2, 2}]
Out[2]= -Graphics-   (* nonlinear field *)

In[3]:= StreamPlot[{Sin[x + y], Cos[x - y]}, {x, 0, 2 Pi}, {y, 0, 2 Pi}]
Out[3]= -Graphics-

(* --- Denser seeding --- *)
In[4]:= StreamPlot[{-y, x}, {x, -2, 2}, {y, -2, 2}, StreamPoints -> 25]
Out[4]= -Graphics-

(* --- StreamScale: let streams run freely --- *)
In[5]:= StreamPlot[{-y, x}, {x, -2, 2}, {y, -2, 2}, StreamScale -> None]
Out[5]= -Graphics-

(* --- Speed-colored streams --- *)
In[6]:= StreamPlot[{-y, x}, {x, -2, 2}, {y, -2, 2}, StreamColorFunction -> "Rainbow"]
Out[6]= -Graphics-

(* --- Custom style --- *)
In[7]:= StreamPlot[{x, -y}, {x, -2, 2}, {y, -2, 2}, StreamStyle -> {Thickness[0.004], RGBColor[0.8, 0.2, 0.1]}]
Out[7]= -Graphics-

(* --- RegionFunction: mask to a disk --- *)
In[8]:= StreamPlot[{-y, x}, {x, -2, 2}, {y, -2, 2}, RegionFunction -> Function[{x, y}, x^2 + y^2 < 1.5^2]]
Out[8]= -Graphics-

(* --- Arrow primitive directly --- *)
In[9]:= Graphics[{Blue, Arrow[{{0,0}, {1,0}, {1,1}}]}]
Out[9]= -Graphics-

(* --- Animated flow particles --- *)
In[10]:= StreamPlot[{-y, x}, {x, -2, 2}, {y, -2, 2}, StreamAnimate -> True]
Out[10]= -Graphics-   (* dots visibly orbit along each circular streamline *)
```

## RegionPlot

`RegionPlot[pred, {x, xmin, xmax}, {y, ymin, ymax}]` fills the part of the
rectangle where `pred` evaluates to `True`. `RegionPlot[pred]`,
`RegionPlot[pred, x, y]` (and with options) choose both ranges with
`RegionPlot`EstimatePlotRange` (`RegionPlot::novar` when `pred` does not have
two free variables). Nested lists are flattened. A list of predicates overlays
several regions in one `Graphics`. The full rectangle is the default plot
range. The frame is on, the axes are off and the aspect ratio is 1.

The initial sampling grid is shared with [ContourPlot](#contourplot).
`PlotPoints` sets the number of cells along each axis (default 75) and
accepts a pair. On edges where the predicate changes, `MaxRecursion`
bounds the number of bisections (default 4). A component that does not
reach any grid node can be missed. Increase `PlotPoints` for small features.

`PlotStyle` and `BoundaryStyle` set the fill and outline independently.
By default each region uses its palette colour at opacity 0.3 with a
matching opaque outline two points wide. A fill colour supplied through
`PlotStyle` is opaque unless an opacity is given. The automatic boundary
keeps the palette colour. A style without a colour (`Dashed`) keeps the 0.3
opacity fill. Use `None` to suppress either the fill or the
outline. The default mesh is off. `Mesh`,
`MeshStyle`, `ScalingFunctions` and `PlotLegends` use the shared plotting
options. `RegionFunction` restricts the region on the grid and in the edge
refinement. An option RegionPlot does not use (`ColorFunction`, `Contours`,
`ContourStyle`, an unknown name) is `RegionPlot::optx` and leaves the call
unevaluated. A `Throw` or `Abort` in the predicate ends the plot.

```wolfram
RegionPlot[x^2 + y^2 < 1, {x, -2, 2}, {y, -2, 2}]
RegionPlot[x < y && x + y < 1, {x, 0, 1}, {y, 0, 1}, BoundaryStyle -> None]
RegionPlot[{x < 0, y > 0}, {x, -1, 1}, {y, -1, 1}, PlotStyle -> {Red, Blue}]
```

## ContourPlot
`PlotPoints -> {nx, ny}` samples `nx` cells along x and `ny` along y (also
`DensityPlot` and `ComplexPlot`); `PlotPoints -> Automatic` keeps the default.

Generates iso-contour lines of a 2-D function `f(x, y)` using the marching
squares algorithm and returns a `Graphics[...]` object (auto-displayed).

A sign change across a pole is not a contour: every grid edge whose values
straddle a level is bisected toward the sign change (12 steps), and when `|f - level|`
grows past both end values (or `f` is not real there) the edge spans a pole and no
segment ends on it. `ContourPlot[y == x + 1/x]` no longer draws the line `x == 0`, nor
`y == Tan[x]` the lines `x == +-Pi/2`. Equations are always scanned; the levels of a
function only when it compiles (an interpreted body would pay the bisection for every
crossing edge of every level).

```mathematica
ContourPlot[f, {x, xmin, xmax}, {y, ymin, ymax}]
ContourPlot[f, {x, xmin, xmax}, {y, ymin, ymax}, opts...]
ContourPlot[f], ContourPlot[f, x, y], ContourPlot[f, opts...]
```

The iterator-less forms choose both ranges with `ContourPlot`EstimatePlotRange`
(the two free variables of `f` in canonical order; `ContourPlot::novar` and
unevaluated when there are not two): `ContourPlot[x^2 + y^2 == 1]`,
`ContourPlot[{x^2 + y^2 == 4, y == x^2}]`, `ContourPlot[Sin[x] Sin[y]]`.

`HoldAll`, `Protected`. Uses marching squares with bilinear saddle-cell disambiguation. Options: see **Feature summary** above. Defaults: `Frame -> True`, `Axes -> False`, `AspectRatio -> 1`, `PlotPoints -> 75`. `Contours -> {}` (or `0`) draws no contour lines.

For a scalar field, `PlotRange -> {zmin, zmax}` selects a height band. For
an equation, or a list of bodies, it is an ordinary Graphics `PlotRange` (the
plotted level of `lhs == rhs` is the zero of `lhs - rhs`, which a band would
hide).
The resulting 2D graphic retains the horizontal and vertical domain.
Automatic contour levels use round steps inside the band (or inside the
sampled range if omitted). An explicit count requests equally spaced
interior levels.

**Over a region.** `ContourPlot[f, {x, y} ∈ reg]` (`reg` a `Rectangle`, `Polygon`,
`Triangle`, `Disk` or sector, `Annulus`) draws the contours of `f` inside the
region by **marching triangles** on a Delaunay mesh of it (`PlotPoints^2`
triangles, `PlotPoints` default 75; the code is `fem_contourplot` in
`src/numerical_calculus/fem.c`). Each level crossing is located on the function
itself along the triangle edge (Illinois iteration, not the linear
interpolant), and each contour piece is then refined `MaxRecursion` times
(default 4) by midpoints moved onto the contour along its normal, so the
polylines lie on the true level set and their length converges as the square
of the final spacing (the circle `x^2 + y^2 == 1/4`: length error 9e-7).
A boundary point where `f` equals the level is classified by the sign `f` takes
just inside, so a function that vanishes on the whole boundary (a Dirichlet
eigenfunction) has no contour **along** the boundary, while a contour that
meets the boundary is followed to the point where that inner sign changes
(found along the boundary edge moved inward) — `ContourPlot[u == 0, {x, y} ∈ reg]`
of an eigenfunction draws its nodal set in the open region. A triangle whose
sign pattern around the perimeter (vertices and edge midpoints) disagrees with
its vertices', or whose linear interpolant is a poor model near the level (a
saddle, where two contours cross), is split into four and treated again, up
to 24 times. A mesh function (`NDEigensystem`, `NDSolve` over a region) is
evaluated on its own mesh directly. Equations give level 0; `Contours -> {c1, ...}` or `n`
otherwise (default 10 levels). The result is `Graphics[{Line[...], ...},
PlotRange -> bounds, Frame -> True]` (lines only: no shading in this form).
SIAM Problem 17's L-shape (nodal line of the third eigenfunction, length 2):
2.0000012 in 0.08 s with the default `NDEigensystem` mesh.

```mathematica
(* --- Basic contour plots --- *)
In[1]:= ContourPlot[Sin[x] + Cos[y], {x, -3, 3}, {y, -3, 3}]
Out[1]= -Graphics-  (* 10 auto-levels, coloured by height *)

In[2]:= ContourPlot[x^2 + y^2, {x, -2, 2}, {y, -2, 2}, Contours -> 5]
Out[2]= -Graphics-  (* 5 circular contours *)

(* --- Explicit contour values --- *)
In[3]:= ContourPlot[x^2 - y^2, {x, -2, 2}, {y, -2, 2}, Contours -> {-2, -1, 0, 1, 2}]
Out[3]= -Graphics-  (* hyperbolas at specified levels *)

(* --- Shading with ColorFunction --- *)
In[4]:= ContourPlot[Sin[x + y], {x, -3, 3}, {y, -3, 3},
          ColorFunction -> "Rainbow", ContourShading -> True]
Out[4]= -Graphics-  (* rainbow-filled density with contour lines *)

In[5]:= ContourPlot[x^2 + y^2, {x, -2, 2}, {y, -2, 2},
          ContourShading -> True, Contours -> 8]
Out[5]= -Graphics-  (* thermal-gradient fill, 8 levels *)

(* --- Lines only --- *)
In[6]:= ContourPlot[Sin[x] Cos[y], {x, -Pi, Pi}, {y, -Pi, Pi},
          ContourShading -> False, ContourStyle -> {Thickness[0.006]},
          PlotPoints -> 40]
Out[6]= -Graphics-

(* --- Labels --- *)
In[7]:= ContourPlot[x^2 + y^2, {x, -2, 2}, {y, -2, 2},
          ContourLabels -> True, Contours -> 5]
Out[7]= -Graphics-  (* level values annotated at first segment *)

(* --- RegionFunction: circular mask --- *)
In[8]:= ContourPlot[x^2 + y^2, {x, -3, 3}, {y, -3, 3},
          RegionFunction -> Function[{x, y}, x^2 + y^2 < 4],
          ContourShading -> True]
Out[8]= -Graphics-

(* --- ContourStyle: cycle explicit colours --- *)
In[9]:= ContourPlot[Sin[x + y], {x, -3, 3}, {y, -3, 3},
          ContourStyle -> {Red, Blue, Green}, Contours -> 6]
Out[9]= -Graphics-  (* cycles Red, Blue, Green across 6 levels *)

(* --- Suppress lines, shading only --- *)
In[10]:= ContourPlot[Sin[x] + Cos[y], {x, -3, 3}, {y, -3, 3},
           ContourStyle -> None, ContourShading -> True,
           ColorFunction -> "Temperature"]
Out[10]= -Graphics-
```

---

## DensityPlot

**Automatic ranges.** `DensityPlot[f]`, `DensityPlot[f, x, y]` (and with
options) choose both ranges with `DensityPlot`EstimatePlotRange` (the surface's
window); `DensityPlot[f]` takes the two free variables in canonical order, else
`DensityPlot::novar`.

A `PlotPoints` value too large to allocate (`2^32 + 2`) aborts with
`General::nomem` rather than being truncated to a small grid; a logarithmic
`ScalingFunctions` over a range reaching zero keeps its positive part (three
decades below the upper end); a legend over a plot with no numeric sample spans
`0..1`.


```
DensityPlot[f, {x, xmin, xmax}, {y, ymin, ymax}, opts...]
```

Renders `f(x,y)` as a heatmap by shading each grid cell with the colour corresponding to its average `f` value. `HoldAll`, `Protected`. Default `ColorFunction`: thermal blue→yellow ramp. Options: see **Feature summary** above.

**Examples:**

```mathematica
(* Basic heatmap *)
In[1]:= DensityPlot[Sin[x] Sin[y], {x, -4, 4}, {y, -3, 3}]
Out[1]= -Graphics-

(* Rainbow colour scheme *)
In[2]:= DensityPlot[x^2 - y^2, {x, -2, 2}, {y, -2, 2},
          ColorFunction -> "Rainbow", PlotPoints -> 60]
Out[2]= -Graphics-

(* Custom ColorFunction + legend *)
In[3]:= DensityPlot[Sin[x + y], {x, 0, 6}, {y, 0, 6},
          ColorFunction -> (GrayLevel[#]&), PlotLegends -> Automatic]
Out[3]= -Graphics-

(* RegionFunction: circular mask *)
In[4]:= DensityPlot[x^2 + y^2, {x, -3, 3}, {y, -3, 3},
          RegionFunction -> Function[{x,y}, x^2 + y^2 < 4]]
Out[4]= -Graphics-
```

---

## ArrayPlot
A translucent cell colour (`RGBColor[r, g, b, a]` with `a < 1`, `Opacity`, ...)
gets a rectangle covering exactly its own cell; opaque cells keep the one-cell
overlap that closes rendering seams (an overlap a translucent neighbour would
blend over).


An explicit `Frame` option, `Frame -> False` included, replaces the injected
`Frame -> True` default (also `ComplexPlot`); the result carries one `Frame` rule.

```
ArrayPlot[array, opts...]
```

Renders a 2D array (nested `List` or `NDArray`) as a grid of coloured cells,
one per entry — a discrete heatmap with **no interpolation** between cells,
unlike `DensityPlot`'s sampled function grid. Row 1 of `array` is drawn at
the top, column 1 at the left. Not `HoldAll` — `array` is an ordinary
already-evaluated expression. An `NDArray` (a dense numeric buffer by
construction) is ingested via the same `na_load_matrix` loader
(`src/linalg/numarray.h`) the linear-algebra surface uses; a nested `List`
is classified cell by cell (see below). `Protected`.

```
ArrayPlot[colorArray, opts...]
```

A cell that is already a colour literal (`RGBColor`/`GrayLevel`/`Hue`/
`CMYKColor`) paints that colour directly instead of one derived from
`ColorFunction`. Numeric and colour cells freely mix within the same array:
`ArrayPlot[{{1, 0, Pink}, {0, 1, Red}}]` calls out two cells explicitly
while the rest still follow the normal heatmap; `ArrayPlot[{{Red, Blue},
{Blue, Red}}]` (every cell a colour) lets `ArrayPlot` double as a raw
pixel-grid renderer. A cell that is neither a colour literal nor a plain
number leaves the whole call unevaluated.

**Options**

| Option | Default | Description |
|--------|---------|-------------|
| `ColorFunction` | `"Greyscale"` | Named ramp string or `f[t] → color` (`t ∈ [0,1]`); see **Named ColorFunction ramps** above. The default is white at the array minimum, black at the maximum — the reference's own `ArrayPlot` default, unlike every other plotter here (thermal). Only applies to numeric cells |
| `ColorFunctionScaling` | `True` | Normalise entries to `[0,1]` before calling `ColorFunction`; `False` passes the raw value |
| `ColorRules` | `None` | `{v1 -> c1, v2 -> c2, ...}` (or a single `v -> c`): an explicit colour for numeric cells whose value exactly equals `v`, checked before `ColorFunction`. Cells matching no rule still get the normal scaled `ColorFunction` colour |
| `Mesh` | `None` | `All`/`True`: draw grey (`GrayLevel[0.5]`) grid lines between cells |
| `PlotLegends` | `None` | `Automatic`: attach a vertical colour scale bar (only when at least one cell is numeric — an all-colour array has no scalar scale to show) |
| Standard Graphics options | — | `AspectRatio` defaults to `rows/cols` (square cells) rather than `1/GoldenRatio`; `Frame` (default `True`), `Axes` (default `False`), `PlotRange`, `ImageSize`, `Background`, `PlotLabel`, … pass through |

**Examples**

```mathematica
(* Basic grid heatmap: default Greyscale ramp *)
In[1]:= ArrayPlot[{{1, 0, 1}, {0, 1, 0}, {1, 0, 1}}]
Out[1]= -Graphics-

(* Random matrix with a named ramp and cell mesh *)
In[2]:= ArrayPlot[RandomReal[1, {20, 20}], ColorFunction -> "Rainbow", Mesh -> All]
Out[2]= -Graphics-

(* Raw pixel grid: cells are colour literals, painted as-is *)
In[3]:= ArrayPlot[{{Red, Blue}, {Blue, Red}}]
Out[3]= -Graphics-

(* Legend bar for a numeric array *)
In[4]:= ArrayPlot[Table[Mod[i + j, 5], {i, 10}, {j, 10}], PlotLegends -> Automatic]
Out[4]= -Graphics-

(* ColorRules: explicit colours for named values, greyscale elsewhere *)
In[5]:= ArrayPlot[{{1, 0, 0.5}, {0, 1, 0.5}}, ColorRules -> {1 -> Pink, 0 -> Yellow}]
Out[5]= -Graphics-

(* Numeric and colour cells mixed freely in the same array *)
In[6]:= ArrayPlot[{{1, 0, 0, Pink}, {1, 1, 0, Pink}, {1, 0, 1, Red}}]
Out[6]= -Graphics-
```

---

## ComplexPlot`EstimatePlotRange / ComplexPlot3D`EstimatePlotRange

`ComplexPlot`EstimatePlotRange[f, z]` gives a rectangle `{zmin, zmax}` of the complex
plane (the corners, as in the iterator `{z, zmin, zmax}`) that shows what a domain
colouring of `f` is about: its zeros and poles, branch points and the cuts that leave
them, essential singularities, two periods of a periodic `f`, and for a lone feature
the scale at which `|f|` passes through the readable band `[1/2, 2]` of the lightness
ramp. The rectangle is square (ComplexPlot draws at `AspectRatio -> 1`): the
features' enclosing circle widened by half their typical spacing. It keeps `|f|`
displayable: where `|f|` grows faster than any power to more than 1000 times its
level across the features, the square is cut down (or moved away from the growth)
to where it stays within that, keeping every member of a finite set of features
and the features nearest the centre, and never shrinking below their spacing
(`MathieuC[3, 1, z]`, 10^1292 at the old corners `+-8 +-8 I`: `+-2.2 +-2.2 I`;
`Exp[Exp[z]]`: two periods, moved to `Re z <= 2`). The estimate takes a few
milliseconds for a typical compiled body (MathieuC ~0.4 s); an interpreted one
(`Zeta`) gets coarser grids (~0.6 s). `[f]` uses the
single free variable; a list `{f1, ...}` gives the hull. `ComplexPlot3D`EstimatePlotRange`
gives the same window. Used by `ComplexPlot[f]`, `ComplexPlot[f, z]`, `ComplexPlot3D[f]`
and `ComplexPlot3D[f, z]` (with or without options). Design:
`docs/design/plot_range_estimation.md` §19.

```
In:  ComplexPlot`EstimatePlotRange[z^2 - 1, z]
Out: {-2. - 2. I, 2. + 2. I}
In:  ComplexPlot`EstimatePlotRange[Sin[z]]             (* two periods, exact *)
Out: {-6.28319 - 6.28319 I, 6.28319 + 6.28319 I}
In:  ComplexPlot`EstimatePlotRange[Log[z]]             (* branch point 0, zero 1 *)
Out: {-0.5 - 1. I, 1.5 + 1. I}
In:  ComplexPlot`EstimatePlotRange[Exp[1/z]]
Out: {-1.8 - 1.8 I, 1.8 + 1.8 I}
In:  ComplexPlot`EstimatePlotRange[MathieuC[3, 1, z]]  (* growth in Im z cut at 1000-fold *)
Out: {-2.2 - 2.2 I, 2.2 + 2.2 I}
In:  ComplexPlot`EstimatePlotRange[Exp[Exp[z]]]        (* two periods, away from the growth *)
Out: {-10.5664 - 6.28319 I, 2. + 6.28319 I}
```

Feature routines (`[f, z]` or `[f]`; a list gives a list). A point set is sorted by
real, then imaginary part; an infinite one is `<|"Points" -> representatives,
"Infinite" -> True, "Period" -> P, "AccumulatesAt" -> z1|>`.

| Routine | Answer |
|---|---|
| `ComplexPlot`EstimatePlotRange`Zeros[f, z]` | `{{z0, m}, ...}`, the zeros with their orders: Solve over the complexes, then argument-principle grids refined by Newton's method, each kept when `f` winds `m` times on two small circles about it (`(z^2 + 1)^3 (z - 2)` -> `{{-I, 3}, {I, 3}, {2., 1}}`; `Sin[z]`: period `Pi`; `Sin[1/z]`: accumulating at 0) |
| `ComplexPlot`EstimatePlotRange`Poles[f, z]` | `{{z0, m}, ...}`: the denominator of `Together[f]`, the pole arguments of `Tan`, `Sec`, `Gamma`, `Zeta`, ... and the grids, each kept when `f` winds `-m` times (`Gamma[z]`: infinite, no period) |
| `ComplexPlot`EstimatePlotRange`BranchPoints[f, z]` | where the argument `u` of a multivalued head (`Sqrt` and fractional powers, `Log`, the inverse trigonometric and hyperbolic functions, `ProductLog`) takes a branch value and the head branches there (`Log`: `u - b` of nonzero order; `u^(p/q)`: order `k` with `k p/q` not an integer), `f` discontinuous on every small circle (`Sqrt[z^2 - 1]` -> `{-1., 1.}`; `Sqrt[z^2]` -> `{}`; `Log[z^2]` -> `{0.}`) |
| `ComplexPlot`EstimatePlotRange`BranchCuts[f, z]` | one `<\|"Function" -> h[u], "Cut" -> cond, "Lines" -> {Line[...], ...}\|>` per multivalued occurrence: the principal cut in `u` (`Sqrt`, `Log`: `Im[u] == 0 && Re[u] < 0`; `ArcSin`: `Im[u] == 0 && Abs[Re[u]] >= 1`; `ArcTan`: `Re[u] == 0 && Abs[Im[u]] >= 1`; ...) and its preimage in the estimated window, traced where `f` jumps across it |
| `ComplexPlot`EstimatePlotRange`EssentialSingularities[f, z]` | the points where the spread of `log |f|` on a circle grows as the circle shrinks (`Exp[1/z]` -> `{0.}`), from the poles of the arguments of transcendental heads, and the accumulation points of zeros, poles or branch points (`Tan[1/z]` -> `{0.}`) |
| `ComplexPlot`EstimatePlotRange`Period[f, z]` | the least period in the plane (`Sin[z]` -> `2 Pi`, `Exp[z]` -> `2 Pi I`, `Sin[(1 + I) z]` -> `Pi - Pi I`, `Sin[z]^2` -> `Pi`), or `None` (`Sin[z] + Exp[z]`) |

---

## ComplexPlot

```
ComplexPlot[f, {z, zmin, zmax}, opts...]
ComplexPlot[f], ComplexPlot[f, z], ComplexPlot[f, opts...]
```

**Automatic ranges.** With the iterator left out, the rectangle is chosen by
`ComplexPlot`EstimatePlotRange` (above); `ComplexPlot[f]` takes the single free
variable of `f`, else `ComplexPlot::novar` and the call stays unevaluated.

Domain-colouring plot of the complex function `f` over the rectangular region
in the complex plane with corners `zmin` and `zmax`.  `z` is bound to
`Complex[x, y]` at each grid point; `f` must return a complex or real number.
Each cell's **hue** encodes `Arg(f(z))` on the cyclic `"Cyclic"` ramp, and
`|f(z)|` sets an **HSL lightness** via `L = |f|/(1+|f|)` (so `L = 1/2` at
`|f| = 1`): below `1/2` the hue fades toward black (zeros → black), above it
toward white (poles → white).  This makes `ComplexPlot[f]` byte-for-byte
identical to `ComplexPlot[f, ColorFunction -> "Cyclic"]`.  `ComplexPlot` is
`HoldAll`.

Points on top of a pole (where `f` diverges, e.g. `z = 0` for `(z^3-3)/z`) are
dropped silently — the informational `Power::infy` chatter the interpreter
would emit at those grid points is muted during sampling, as in `Plot`.

**Options**

| Option | Default | Description |
|--------|---------|-------------|
| `PlotPoints` | `400` | Grid resolution per axis (high default for smooth gradients) |
| `ColorFunction` | `"Cyclic"` | A named ramp string, or a function of the **eight** reference arguments — `#1 Re[z]`, `#2 Im[z]`, `#3 Abs[z]`, `#4 Arg[z]`, `#5 Re[f]`, `#6 Im[f]`, `#7 Abs[f]`, `#8 Arg[f]` (so `#8` is the phase of the value; e.g. `ColorFunction -> (Hue[#8 + 0.5] &)`). A one-argument colour map (a `ColorData` gradient) is instead keyed to the scaled `Arg[f]`. **`"PhaseRings"`** — hue = `Arg`, brightness = `(1+cos(2π·log|w|))/2` (one ring per e-fold of `|w|`); highlights poles and zeros as dense concentric ring clusters. Other ramps keyed to normalised `Arg`: `"Cyclic"`, `"Rainbow"`, `"CoolTones"`, `"WarmTones"`, `"Greyscale"`, `"Temperature"` |
| `ColorFunctionScaling` | `True` | Scale each of the eight arguments to `[0,1]` across the sampled domain before calling a custom `ColorFunction` (no effect on named-string ramps) |
| `RegionFunction` | `None` | `f[x,y]` mask; excluded cells are not drawn |
| `PlotLegends` | `None` | `Automatic` / `True`: draw a vertical phase color scale bar (thermal or hue ramp, −π at bottom, +π at top) |
| Standard Graphics options | — | `Frame` (default `True`), `Axes` (default `False`; each default applies unless that option is given, so `Axes -> True` keeps the frame), `AspectRatio` (default `1`), `PlotRange`, `AxesLabel`, `GridLines`, `ImageSize`, `Background`, `PlotLabel`, … Options may also be given as a list, `ComplexPlot[f, {z, a, b}, {PlotPoints -> 50}]`. `ComplexPlot3D`'s `Graphics3D` gets `Axes -> True` and none of the 2-D raster defaults |

**Examples**

```mathematica
(* domain colouring: hue = Arg[f], lightness folds in |f| (zeros black, poles white) *)
In[1]:= ComplexPlot[z^2, {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 40]
Out[1]= -Graphics-

(* poles of a rational function, with the phase legend bar *)
In[2]:= ComplexPlot[(z^2 + 1)/(z^2 - 1), {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 40, PlotLegends -> Automatic]
Out[2]= -Graphics-

(* "PhaseRings" ramp: one brightness ring per e-fold of |f|, clustering at poles and zeros *)
In[3]:= ComplexPlot[(z^3 - 3)/z, {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 40, ColorFunction -> "PhaseRings"]
Out[3]= -Graphics-

(* custom colour map: #8 is the phase Arg[f], rotated by half a turn *)
In[4]:= ComplexPlot[Sin[z], {z, -Pi - Pi I, Pi + Pi I}, PlotPoints -> 30, ColorFunction -> (Hue[#8 + 0.5] &)]
Out[4]= -Graphics-

(* the head is an ordinary Graphics[] object *)
In[5]:= Head[ComplexPlot[z, {z, -1 - I, 1 + I}, PlotPoints -> 10]]
Out[5]= Graphics

(* the cyclic phase ramp and high grid default *)
In[6]:= Options[ComplexPlot, {PlotPoints, ColorFunction}]
Out[6]= {PlotPoints -> 400, ColorFunction -> "Cyclic"}
```

---

## ComplexPlot3D

`ComplexPlot3D[{f1, f2, ...}, ...]` overlays one surface per function (combined by
`Show`, whose range union covers them all).

**Vertical range.** The automatic `PlotRange` is `Plot3D`'s (shared routine
`plot3d_height_band`, `src/graphics/plot3d.c`): the full extent of `|f|` when
nothing runs away, however steep the growth (`MathieuC[3, 1, z]` on `±2 ± 2 I`
reaches 418 at the corners, and the range is `{0.012, 418.06}`); at a spike that
runs away (a pole, an essential singularity) the band is trimmed there and
keeps the smooth surface elsewhere (`Gamma[z]` on `±4 ± 4 I`: its poles clipped,
its rise to `Γ(4) = 6` at `Re z = 4` kept). Past a trimmed band the surface is
held 5% above the box and the renderer clips it at `PlotRange`, so a pole leaves
through the top of the box; cells climbing out of the box are redrawn from
4 x 4 sub-cells of real values. A constant `|f|` gets a box around its level. An
explicit `PlotRange` (`All` or a range) is kept as given and the surface
reaches the true `|f|`; `PlotRange -> Automatic` is the default.

```
ComplexPlot3D[f, {z, zmin, zmax}, opts...]
ComplexPlot3D[f], ComplexPlot3D[f, z], ComplexPlot3D[f, opts...]
```

**Automatic ranges.** With the iterator left out, the rectangle is chosen by
`ComplexPlot3D`EstimatePlotRange` (the ComplexPlot window); a list of functions gets
the hull. No unique free variable: `ComplexPlot3D::novar`, unevaluated.

Three-dimensional surface plot of a complex function: **height = `|f(z)|`**,
**colour = `Arg(f(z))`** on the cyclic `"Cyclic"` ramp (the hue of `ComplexPlot`
without its lightness, which the height already shows; so the phase legend
describes the surface). The display box defaults to `BoxRatios -> {1, 1, 0.4}`,
as `Plot3D`.
`z` is bound to `Complex[x, y]` at each grid point; the result is a
`Graphics3D[...]` object rendered in the orbit-camera window.
`ComplexPlot3D` is `HoldAll`.

**Options**

| Option | Default | Description |
|--------|---------|-------------|
| `PlotPoints` | `200` | Grid resolution per axis |
| `ColorFunction` | `"Cyclic"` by arg | A named ramp string, or a function of the eight arguments `Re[z], Im[z], Abs[z], Arg[z], Re[f], Im[f], Abs[f], Arg[f]` (same convention as `ComplexPlot`) |
| `ColorFunctionScaling` | `True` | Scale the eight arguments to `[0,1]` before calling a custom `ColorFunction` |
| `RegionFunction` | `None` | `f[x,y]` mask |
| `PlotLegends` | `None` | `Automatic` / `True`: the vertical phase colour bar of `ComplexPlot` (`$StreamColorBar[-π, π, ramp]`, the surface's own ramp) |
| `PlotRange` | `Automatic` | see **Vertical range**; `All` or an explicit range is kept |
| `BoxRatios` | `{1, 1, 0.4}` | as `Plot3D`; a given `BoxRatios` wins (`AspectRatio` shapes the image and passes through beside it) |
| `Lighting` | `Automatic` | `None` disables Lambertian shading for accurate phase colours |
| Standard Graphics3D options | — | pass through to the `Graphics3D[...]` result |

**Examples**

```mathematica
(* height = |f(z)|, colour = Arg[f(z)] on the "Cyclic" ramp *)
In[1]:= ComplexPlot3D[z^2, {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 30]
Out[1]= -Graphics3D-

(* a simple pole, flat-shaded for true phase colours, with the phase legend *)
In[2]:= ComplexPlot3D[1/z, {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 30, Lighting -> None, PlotLegends -> Automatic]
Out[2]= -Graphics3D-

(* the result is a Graphics3D[] object rendered in the orbit-camera window *)
In[3]:= Head[ComplexPlot3D[Sin[z], {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 20]]
Out[3]= Graphics3D

(* a lower grid default than ComplexPlot: this is an N x N polygon mesh, not a raster *)
In[4]:= Options[ComplexPlot3D, {PlotPoints, Lighting}]
Out[4]= {PlotPoints -> 200, Lighting -> Automatic}

(* smooth growth keeps its full height; the box is 1:1:0.4 *)
In[5]:= g = ComplexPlot3D[MathieuC[3, 1, z], {z, -2 - 2 I, 2 + 2 I}];
        Options[g, {PlotRange, BoxRatios}]
Out[5]= {PlotRange -> {{-2.0, 2.0}, {-2.0, 2.0}, {0.0119915, 418.059}}, BoxRatios -> {1.0, 1.0, 0.4}}
```

---

## BarChart

A non-numeric entry (a symbol, `Missing[]`, a complex number) keeps its slot
empty, so the later bars stay at their positions. Several datasets
`{{a1, a2, ...}, {b1, ...}}` form one group per dataset, centred at x = 1, 2, ...,
its bars side by side and coloured by position within the group. With
`BarSpacing -> s` the gap between groups is `s` times the group width (the
group is `1/(1 + s)` wide); without it the bars are 0.8 wide as before.

```
BarChart[{v1, v2, ..., vn}, opts...]
BarChart[{{v1,...}, {w1,...}, ...}, opts...]
```

Draws a vertical bar chart. Single-dataset: `n` bars at `x = 1..n`. Multi-dataset: grouped bars in distinct palette colours. Options: `ChartStyle` (a colour, a list cycled over the bars, or a gradient name such as `"Rainbow"` / `"Viridis"` sampled along the bars; a name with no gradient falls back to the palette), `ChartLabels`, `BarSpacing` (gap fraction, default `0.2`; `None` is touching bars, `Automatic` the default), standard `Graphics` options. Ragged data `{1, {2, 3}}` treats each element as a dataset, a scalar being a one-bar dataset. `BarChart[<|k1 -> v1, ...|>]` draws the values with the keys as `ChartLabels` (unless given). Defaults: `Axes→True`, `AspectRatio→0.618`.

**Examples:**

```mathematica
(* Simple bar chart *)
In[1]:= BarChart[{3, 1, 4, 1, 5, 9, 2, 6}]
Out[1]= -Graphics-

(* Custom colours and labels *)
In[2]:= BarChart[{2.5, 4.1, 3.3, 5.7},
          ChartStyle -> {Red, Blue, Green, Orange},
          ChartLabels -> {"Q1", "Q2", "Q3", "Q4"}]
Out[2]= -Graphics-

(* Grouped datasets *)
In[3]:= BarChart[{{1, 3, 2}, {4, 2, 5}}, BarSpacing -> 0.3]
Out[3]= -Graphics-

(* Negative values *)
In[4]:= BarChart[{3, -1, 4, -1, 5}]
Out[4]= -Graphics-
```

---

## Histogram

`{dw}` gives bins of width exactly `dw` on multiples of it; `{min, max, dw}`
gives bins of width exactly `dw` from `min`, the last one reaching past `max`
when `dw` does not divide the range. Exact numeric data (`Pi`, `E`) are
numericized, not dropped.

```
Histogram[data, opts...]
Histogram[data, k, opts...]
Histogram[data, {step}, opts...]
Histogram[data, {min, max, step}, opts...]
Histogram[data, bins, height, opts...]
```

The optional third argument selects bar heights. `"Count"` (the default)
uses the number in each bin. `"Probability"` divides by the total count
inside the bins. `"PDF"` divides that fraction by the bin width, giving
unit total area when at least one observation falls inside the bins.

Bins numeric `data` and draws a frequency histogram. Default bin count: Sturges' rule (`⌈log₂(n)⌉ + 1`). With an explicit `{min, max, step}` the bins are left-closed, `[min + k step, min + (k+1) step)`, and data outside them is **not counted** (`Histogram[{1, 5, 9, 15}, {0, 10, 5}]` has bar heights 1 and 2: 15 is in no bin). Options: `ChartStyle` (the bins' single fill colour; default the first palette colour), standard `Graphics` options. The bins are contiguous (there is no `BarSpacing`). A bin count too large to allocate (`Histogram[data, 2^32 + 2]`) aborts with `General::nomem` rather than being truncated. Defaults: `Axes→True`, `AspectRatio→0.618`.

**Examples:**

```mathematica
(* Auto-binned histogram *)
In[1]:= Histogram[Table[RandomReal[], {200}]]
Out[1]= -Graphics-

(* Bind data first, then vary bin specs *)
In[2]:= data = Table[RandomReal[], {200}]

(* Explicit bin count *)
In[3]:= Histogram[data, 20]
Out[3]= -Graphics-

(* Fixed bin width *)
In[4]:= Histogram[data, {0.1}]
Out[4]= -Graphics-

(* Explicit range and width *)
In[5]:= Histogram[data, {0, 1, 0.05}]
Out[5]= -Graphics-
```

---

## VectorPlot

**Automatic ranges.** `VectorPlot[{vx, vy}]`, `VectorPlot[{vx, vy}, x, y]` (and
with options) choose both ranges with `VectorPlot`EstimatePlotRange`;
`VectorPlot[{vx, vy}]` takes the two free variables in canonical order, else
`VectorPlot::novar`.

A `ColorFunction` receives `f[x, y, vx, vy, n]` (each scaled to `[0, 1]` under
`ColorFunctionScaling -> True`); the older `f[vx, vy, n]` and `f[n]` forms are
still tried after it.

```
VectorPlot[{vx, vy}, {x, xmin, xmax}, {y, ymin, ymax}, opts...]
```

Draws a grid of arrows for the vector field `{vx, vy}`. `HoldAll`, `Protected`. Default `ColorFunction`: the `"Viridis"` ramp keyed to speed. Arrow sizing is screen-normalized so arrows stay visible across mixed-scale axes. Options: see **Feature summary** above. `VectorPoints -> n` is an `n` × `n` grid, `VectorPoints -> {nx, ny}` an `nx` × `ny` one. `VectorScale -> None` makes lengths proportional to magnitude; a real value `f` draws every arrow `f` grid spacings long. A logarithmic `ScalingFunctions` over a range reaching zero keeps only its positive part (three decades below the upper end), as `DensityPlot`, `ContourPlot` and `StreamPlot` do.

**Examples:**

```mathematica
(* Simple rotation field *)
In[1]:= VectorPlot[{-y, x}, {x, -2, 2}, {y, -2, 2}]
Out[1]= -Graphics-

(* Gradient field with Rainbow colouring *)
In[2]:= VectorPlot[{x, y}, {x, -3, 3}, {y, -3, 3},
          ColorFunction -> "Rainbow", VectorPoints -> 20]
Out[2]= -Graphics-

(* Magnitude-proportional arrows *)
In[3]:= VectorPlot[{Sin[y], Cos[x]}, {x, 0, 2Pi}, {y, 0, 2Pi},
          VectorScale -> None]
Out[3]= -Graphics-

(* RegionFunction: unit disk only *)
In[4]:= VectorPlot[{-y, x}, {x, -1.5, 1.5}, {y, -1.5, 1.5},
          RegionFunction -> Function[{x,y}, x^2 + y^2 < 1]]
Out[4]= -Graphics-

(* the result is a Graphics[] object built from Arrow[] primitives *)
In[5]:= Head[VectorPlot[{-y, x}, {x, -1, 1}, {y, -1, 1}, VectorPoints -> 5]]
Out[5]= Graphics
```

---

## Animate
A discrete control `{t, {v1, v2, ...}}` steps `t` through the listed values
(the slider runs over their positions and shows the current value).


The control spec's variable is not evaluated, so a global value of `t` does not
break `Animate[t, {t, 0, 1}]`. The stepped form `{t, tmin, tmax, dt}` is a
discrete control: `t` takes exactly the values `Range[tmin, tmax, dt]`, as a
`{t, {v1, v2, ...}}` list would. A step that is not positive, or bounds that are
not numbers, leave `Animate` unevaluated.

```
Animate[expr, {t, tmin, tmax}, opts...]
```

Opens an interactive animation window that evaluates `expr` at each frame with the
iterator variable `t` bound to the current parameter value. `Animate` is `HoldAll`
and `Protected`: the body `expr` is not evaluated until the frame is drawn.

Returns `Null` once the window is closed (the animation window is the output).

**Options:**

| Option | Default | Description |
|--------|---------|-------------|
| `AnimationDirection` | `Forward` | `Forward`, `Backward`, `ForwardBackward`, `BackwardForward` |
| `AnimationRate` | auto | parameter units per second; overrides `DefaultDuration` |
| `AnimationRepetitions` | `Infinity` | number of loop passes; integer or `Infinity` |
| `AnimationRunning` | `True` | `True` starts playing immediately; `False` opens paused |
| `AppearanceElements` | `All` | `All`, `None`, or a list of element names |
| `DefaultDuration` | `1.0` | seconds for one full parameter pass |
| `ControlPlacement` | `Bottom` | `Bottom` or `Top` |
| `RefreshRate` | `60` | target display FPS |

**AppearanceElements names:** `"PlayPauseButton"`, `"ProgressSlider"`, `"AnimationSlider"`,
`"StepLeftButton"`, `"StepRightButton"`, `"DirectionButton"`, `"FasterSlowerButtons"`,
`"ResetButton"`.

**Keyboard shortcuts:** `Space` (play/pause), `←`/`→` (step 2%), `R` (reset), `Esc` (close).

**3D content.** `expr` may also evaluate to a `Graphics3D[...]`/`Plot3D[...]` result:
the content area gets its own persistent orbit camera on top of the playback
controls — drag to rotate, scroll to zoom, right-drag (or middle-drag) to pan.
The camera view survives across frames independently of the animated data, and
`R`/the toolbar's Reset button reset both the animation phase and the camera view.
The 2D and 3D **hover trace** cursor (see `Show`'s "Interactive window
controls") is also active here, and a `StreamPlot[..., StreamAnimate -> True]`
result animates its flow particles with no extra wiring needed.

**Examples:**

```mathematica
(* Rotating sine wave *)
In[1]:= Animate[Plot[Sin[x + t], {x, 0, 2 Pi}], {t, 0, 2 Pi}]

(* Bouncing circle *)
In[2]:= Animate[Graphics[Disk[{t, 0}, 0.5], PlotRange -> {{0, 5}, {-1, 1}}],
          {t, 0, 5}, AnimationDirection -> ForwardBackward]

(* Slow-motion parametric curve unrolling, start paused *)
In[3]:= Animate[
          ParametricPlot[{Cos[u], Sin[u]}, {u, 0, t}],
          {t, 0.01, 2 Pi},
          DefaultDuration -> 4,
          AnimationRunning -> False]

(* Loop exactly 3 times *)
In[4]:= Animate[Plot[Sin[n x], {x, 0, 2 Pi}], {n, 1, 5},
          AnimationRepetitions -> 3, AnimationRate -> 2]

(* Control bar at top, only slider + play button *)
In[5]:= Animate[Plot[Exp[-t x^2], {x, -3, 3}], {t, 0.1, 5},
          ControlPlacement -> Top,
          AppearanceElements -> {"PlayPauseButton", "ProgressSlider"}]

(* 3D content -- orbit camera plus playback controls *)
In[6]:= Animate[Plot3D[Sin[x + t] Cos[y], {x, -3, 3}, {y, -3, 3}], {t, 0, 2 Pi}]
```

---

## Manipulate
A discrete control with more values than the button row holds (32) becomes a
slider over the list's positions, still binding the variable to the values
(`Manipulate[x, {x, Range[33]}]`), and a labelled control `{{u, u0, label},
umin, umax}` shows `label` in place of the variable's name.


The control variable is local: the spec `{x, 0, 1}` is evaluated without
evaluating `x`, so a global `x = 5` is irrelevant.

```
Manipulate[expr, {u, umin, umax}, ...]
```

Opens an interactive window with one control row per variable and re-evaluates
`expr` with each variable bound to its current value whenever a control
changes. `Manipulate` is `HoldAll` and `Protected`: `expr` is not evaluated
until the first frame is drawn. Unlike `Animate`, every control is
independently user-driven from the first frame — there is no animation phase
or playback transport.

Returns `Null` once the window is closed (the interactive window is the
output).

**Control specs** (any number of them, one row each):

| Form | Meaning |
|------|---------|
| `{u, umin, umax}` | continuous slider, default value `umin` |
| `{u, umin, umax, du}` | continuous slider with step `du` (snaps) |
| `{{u, u0}, umin, umax}` | continuous slider, explicit default `u0` |
| `{{u, u0}, umin, umax, du}` | continuous slider, explicit default + step |
| `{u, {v1, v2, ...}}` | discrete button set, default `v1` |
| `{{u, u0}, {v1, v2, ...}}` | discrete button set, explicit default `u0` |

Click-drag a slider handle, or click a button in a discrete row, to change
that control's value — other controls are unaffected. A **Reset** button in
the footer restores every control to its default. `Esc` closes the window.

**3D content.** `expr` may also evaluate to a `Graphics3D[...]`/`Plot3D[...]`
result: the content area gets its own persistent orbit camera — drag to
rotate, scroll to zoom, right-drag (or middle-drag) to pan — independent of
the controls below it. The camera view survives across frames even as
controls reshape the surface, and the **Reset** button restores both the
control defaults and the camera view. The 2D and 3D **hover trace** cursor
(see `Show`'s "Interactive window controls") is also active here, and a
`StreamPlot[..., StreamAnimate -> True]` result animates its flow particles
with no extra wiring needed.

**Examples:**

```mathematica
(* Continuous control *)
In[1]:= Manipulate[Plot[Sin[n x], {x, 0, 2 Pi}], {n, 1, 5}]

(* Discrete control -- switch between functions *)
In[2]:= Manipulate[Plot[f, {x, -5, 5}], {f, {Sin[x], Cos[x], x^2}}]

(* Explicit default + step *)
In[3]:= Manipulate[
          Graphics[Disk[{0, 0}, r], PlotRange -> {{-5, 5}, {-5, 5}}],
          {{r, 2}, 0.5, 5, 0.25}]

(* Multiple controls, mixing continuous and discrete *)
In[4]:= Manipulate[Plot[a Sin[x] + b, {x, 0, 2 Pi}],
          {a, 0, 3}, {b, {-1, 0, 1}}]

(* 3D content -- orbit camera plus the usual control row *)
In[5]:= Manipulate[Plot3D[Sin[x + n] Cos[y], {x, -3, 3}, {y, -3, 3}], {n, 0, 3}]
```
