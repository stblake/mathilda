# Graphics option audit (December 2026)

Companion to [`graphics_options.md`](graphics_options.md). Every plotting and
graphics head was enumerated (`Names` filtered on Plot/Chart/Graphics/Show,
plus a grep of `symtab_add_builtin` in `src/graphics/`): `Plot`, `ListPlot`,
`ParametricPlot` (curve and region forms), `PolarPlot`, `Plot3D`,
`ParametricPlot3D` (curve and surface), `ContourPlot`, `DensityPlot`,
`ArrayPlot`, `ComplexPlot`, `ComplexPlot3D`, `VectorPlot`, `StreamPlot`,
`BarChart`, `Histogram`, `Graphics`, `Graphics3D`, `Show`, the layout heads,
`Options`/`AbsoluteOptions` on them, and the window, PDF and notebook (Plotly)
back ends. `ListLinePlot`, `ListPlot3D`, `RegionPlot`, `LogPlot`, `LogLogPlot`,
`LogLinearPlot` and `ListLogPlot` do not exist in Mathilda (out of scope here:
new builtins, not option handling).

Method: three probe scripts run with `./Mathilda -file`.

1. Every head called with ~60 option values (each `PlotRange` form, `PlotPoints`
   `n`/`{n}`/`{n, m}`/`Automatic`/invalid, each `Mesh` form, `MeshStyle`,
   `PlotStyle` forms, `AspectRatio`, `ImageSize`, `AxesLabel`, `Filling`,
   `ColorFunction`, `PlotLegends`, `MaxRecursion`, `BoxRatios`, unknown
   options, ...); any result that is not a `Graphics`/`Graphics3D` recorded.
   This found the crash (exit 139) as well.
2. For the sampling options, the primitives with and without the option
   compared; identical primitives mean the option was ignored.
3. `Options[head, {...}]` compared with the code's defaults; `Show`, the back
   ends and the layout heads exercised by hand.

The reference implementation (`wolframscript`) was consulted for semantics only:
what a value means, what is stored, which message is emitted.

Severity: **wrong answer / crash** > **unevaluated** > **ignored option** >
**cosmetic** (missing message, missing default).

| # | Severity | Routine | Option | Repro | Status |
|---|---|---|---|---|---|
| 1 | crash | `ParametricPlot` (region) | `ColorFunction` | `ParametricPlot[{r Cos[t], r Sin[t]}, {t, 0, 3}, {r, 0, 1}, ColorFunction -> "Rainbow"]` overflowed the primitive array (heap overflow, exit 139 in the probe) | fixed `d361d9f0a` |
| 2 | wrong answer | `ParametricPlot`, `ParametricPlot3D`, `PolarPlot`, `StreamPlot`, `VectorPlot` (list body) | iterator variable | with `s = 5` (or any global value) `ParametricPlot3D[{s, t, s + t}, {s, 0, 1}, {t, 0, 1}]` was an empty plot: the body re-dispatch read the variable's global value back in | fixed `16d3b157e` |
| 3 | wrong answer | `Show` (3D) | `PlotStyle` | #196: the style of a 3D plot was an option of the whole picture: lost in `Show[p, c]`, applied to everything in `Show[c, p]` | fixed `128159765`, `f5df3d34b` |
| 4 | wrong answer | `Show` (3D) | `PlotRange` | #197: a 3D `{zmin, zmax}` range was dropped by `Show` | fixed `96d349b0a` |
| 5 | wrong answer | `Plot`, `ListPlot`, `Plot3D` | `PlotRange -> s` | #208: stored as the bare number, which on a `Graphics` means `{-s, s}` on every axis: `Show` cut the plotted domain | fixed `4e7eab9df` |
| 6 | wrong answer | notebook export (3D) | exact coordinates | #209: `Polygon` with `1/2` or `Sqrt[3]/2` gave mesh indices `2^64 - 1` | fixed `96d349b0a` |
| 7 | wrong answer | notebook, window, PDF | `PlotRange` | each back end read a different subset: `s` and `{{x0, x1}, All}` ignored by the window and notebook, only `{{..}, {..}}` honoured by the PDF; one graphic drew three different ranges | fixed `07ab01839` |
| 8 | wrong answer | notebook export (2D) | single primitive | `Graphics[Line[...]]` (no List around the primitive) produced no plot at all | fixed `07ab01839` |
| 9 | wrong answer | `Plot`, `ListPlot` | `Filling -> {i -> {target, style}}` | #200: the style was dropped and every curve was filled, not only curve `i` | fixed `3f68a70f8` |
| 10 | wrong answer | `Plot3D` | `Mesh -> n` | #199: always one line per sample row, whatever `Mesh` said | fixed `0a9dc2a49` |
| 11 | unevaluated | `ParametricPlot3D` | `Mesh -> n`, `{n1, n2}`, `Automatic`, `Full` | #198 | fixed `0a9dc2a49` |
| 12 | unevaluated | `ParametricPlot3D`, all 2D samplers | `PlotPoints -> {n}` | #206: a list shorter than the variables | fixed `ed4508143` |
| 13 | unevaluated | `Show` | `GraphicsRow`, `GraphicsGrid`, `GraphicsArray` | #207: the heads did not exist; `Show::gtype` | fixed `f4a1e1fa4` (and `GraphicsColumn`) |
| 14 | unevaluated | `PlotRange[g]`, `AbsoluteOptions[g, PlotRange]` | -- | #203 | fixed `f4a1e1fa4` |
| 15 | unevaluated | `Plot` | `Mesh -> n`, `{n}`, `Automatic`, `Full`, invalid | only `None`/`All`/`True` were read | fixed `242867190` |
| 16 | unevaluated | `ParametricPlot`, `PolarPlot` | `Mesh -> Automatic`, `{n}`, `{n1, n2}`, `Full`, invalid | | fixed `242867190` |
| 17 | unevaluated | `Plot`, `ParametricPlot`, `PolarPlot`, `ParametricPlot3D` | `MaxRecursion -> Automatic` | only `Plot3D` accepted the default value | fixed `d9310fbbf` |
| 18 | ignored option | `ParametricPlot` (region) | `Mesh -> n` | a line on every cell edge whatever `Mesh` said | fixed `242867190` |
| 19 | ignored option | `Plot`, `ParametricPlot`, `PolarPlot`, `Plot3D`, `ParametricPlot3D` | `MeshStyle` | | fixed `242867190` (2D), `0a9dc2a49` (3D) |
| 20 | ignored option | `ParametricPlot3D` (several bodies) | `PlotStyle -> {s1, s2}` | the palette was used instead | fixed `128159765` |
| 21 | ignored option | notebook export (3D) | `PlotRange`, `BoxRatios` | the scene always auto-ranged with the data's proportions | fixed `07ab01839` |
| 22 | ignored option | window renderer (3D) | `PlotRange` | the box and camera always frame the data; honouring a range needs polygon clipping against the box | **left**: needs clipping in `render3d.c`; the notebook export honours it |
| 23 | ignored option | `Plot3D`, `ParametricPlot3D` | `Filling` | | **left**: 3D filling is a new feature (no fill geometry exists) |
| 24 | ignored option | `Plot3D` | `PlotLegends` | no legend data for surfaces | **left**: the 3D renderer has no legend; a feature, not option plumbing |
| 25 | ignored option | `ContourPlot`, `DensityPlot`, `ComplexPlot`, `ComplexPlot3D`, `VectorPlot`, `StreamPlot` | `Mesh`, `MeshStyle` | accepted and ignored | **left**: these plots have no mesh drawing; adding it is a feature per plot |
| 26 | ignored option | `ContourPlot` | `RegionFunction` | accepted and ignored | **left**: needs masking in the marching-squares pass |
| 27 | ignored option | `ListPlot` | `Mesh`, `ColorFunction` | accepted (listed as known) and ignored | **left**: low use; `ListPlot` draws every point already |
| 28 | ignored option | `ParametricPlot`, `PolarPlot` | `Exclusions`, `Filling` | accepted and ignored (the reference has `Exclusions` for `ParametricPlot`) | **left**: no exclusion detection exists for parametric curves |
| 29 | missing message | all samplers | `PlotPoints -> -1` | unevaluated without a word (reference: `head::ppts`) | fixed `6d85f5801` |
| 30 | missing message | `Plot`, `ParametricPlot`, `PolarPlot`, `Plot3D`, `ParametricPlot3D` | `Mesh -> foo` | unevaluated without a word (reference: `Mesh::ilevels` and the plot drawn) | fixed `242867190`, `0a9dc2a49` |
| 31 | missing message | all plots | `PlotRange -> foo` | passed through raw (reference: `General::prng`, the value dropped) | fixed `4e7eab9df` |
| 32 | missing message | `Show` | 2D with 3D | unevaluated without a word (reference: `Show::gcomb`) | fixed `49635d5ff` |
| 33 | missing message | `Plot`, `Plot3D`, `ParametricPlot`, `ParametricPlot3D`, `ArrayPlot`, ... | unknown option (`Foo -> 1`) | accepted silently (reference: `head::optx`, unevaluated); `ListPlot` already checks | **left**: rejecting needs a complete option table per head (otherwise a valid option the table misses would make the plot unevaluated); the tables were completed for four heads (#34) as a step |
| 34 | cosmetic | `Options[ParametricPlot]`, `Options[ContourPlot]`, `Options[DensityPlot]`, `Options[Plot]` | defaults | empty, or missing options the plot honours | fixed `988e00819` |
| 35 | cosmetic | `Options[ArrayPlot]`, `Options[VectorPlot]`, `Options[StreamPlot]`, `Options[BarChart]`, `Options[Histogram]` | defaults | empty | **left**: same fix as #34, not yet written for these heads |
| 36 | cosmetic | `Options[ParametricPlot3D, Mesh]` | default | `None` although the default mesh of a surface is drawn | fixed `0a9dc2a49` (`Automatic`) |
| 37 | cosmetic | `Plot`, `ListPlot` | `PlotStyle` | the single-curve style is kept as a picture option (`Options[Plot[..., PlotStyle -> Red], PlotStyle]` is non-empty; the reference stores none) | **left (by design)**: the 2D zoom re-sampler, the 2D notebook export and the PDF read it; `Show` bakes it into the plot's scope, so it never restyles other graphics. Moving it onto the primitives touches the re-sampler and every 2D back end |
| 38 | cosmetic | `ListPlot` | `PlotRange -> s` | stored as `{{xmin, xmax}, {-s, s}}`; the reference stores `{0, s}` for `ListPlot` only (but `{-s, s}` for `Plot`) | **left (deliberate)**: one meaning of `s` for every plot |
| 39 | cosmetic | `GraphicsRow`/`GraphicsGrid` | `Graphics3D` cells | the call stays unevaluated | **left**: a 3D cell cannot be mapped into a 2D layout without a 3D inset |
| 40 | cosmetic | `PlotRange[g]` | `Automatic` on a runaway curve | gives the full extent; the window clips spikes (`Tan`) to a robust band | **left**: the robust band lives in the Raylib renderer; the extent is the drawn data |

Counts: crash 1; wrong answer 9; unevaluated 7; ignored option 11; missing
message 5; cosmetic 7 (40 findings). Fixed 27 (the ten issues among them);
left 13, each with its reason above.

Leaks: `leaks --atExit` over a script exercising every new path (meshes,
filling, layouts, `PlotRange[g]`, `AbsoluteOptions`, invalid values) reports
0 leaks.
