# Graphics options: one shared layer

Status: implemented (`src/graphics/graphics_options.{c,h}`), December 2026.
Issues: #196, #197, #198, #199, #200, #203, #206, #207, #208, #209.
Audit: [`graphics_options_audit.md`](graphics_options_audit.md).

## The problem

Every plotting routine (`Plot`, `ListPlot`, `ParametricPlot`, `PolarPlot`,
`Plot3D`, `ParametricPlot3D`, `ContourPlot`, `DensityPlot`, ...) had its own
`split_options` that parsed, defaulted, validated and stored its options. Each
grew a private reading of the shared options, so the same value meant different
things to siblings: `PlotPoints -> {2}` worked in one routine and left another
unevaluated, `Mesh -> 3` drew three lines in one and every sample row in
another, `PlotRange -> 0.5` was stored raw by `Plot` and then reread with
`Graphics` semantics by `Show`. `Show` itself merged 2D and 3D differently.

## The layer

`graphics_options.h` is the one place each shared option is read. A routine
keeps its own loop over its trailing rules, but for a shared option it calls the
shared parser instead of interpreting the value itself.

| option | function | accepts |
|---|---|---|
| lookup on a result | `gopt_find`, `gopt_is_graphics` | first rule wins |
| `PlotRange` | `gfx_plot_range_resolve`, `gfx_plot_range_rule` | `Automatic`, `All`, `Full`, `s`, `{min, max}`, `{spec_x, spec_y[, spec_z]}` with each axis `Automatic`/`All`/`Full`/`{min, max}`/`s`, and either end of a pair `Automatic` |
| a graphic's range | `gfx_graphic_range` | `PlotRange[g]`, `AbsoluteOptions`, `Show`, layout heads |
| extent of primitives | `gfx_prims_extent` | Point, Line, Polygon, Arrow, Rectangle, Disk, Circle, Text, curves, GraphicsComplex, 3D solids |
| `PlotPoints` | `gfx_plot_points` | `n`, `Automatic`, `{n1, ..., nk}` (short list padded with the routine's defaults, `Automatic` entries allowed) |
| `Mesh`, `MeshStyle` | `gfx_mesh_parse`, `gfx_mesh_grid_lines` | `None`, `False`, `True`, `All`, `Full`, `Automatic`, `n`, `{n1, n2}`, `{{p...}, {q...}}`, mixed `{n, {q...}}` |
| `Filling`, `FillingStyle` | `gfx_filling_for_curve` | `Axis`, `Bottom`, `Top`, `y`, `{i -> target}`, `{i -> {target, style}}`; a `FillingStyle` list cycles per curve |
| style scope | `gfx_style_scope` | `{style, prims...}` |

### Two kinds of axis in PlotRange

A plot's axes are either *domain* axes (the iterator axes of `Plot` and
`Plot3D`, the data's x of `ListPlot`) or *dependent* axes. `Automatic` and
`Full` on a domain axis mean the domain; a bare number `s` leaves a domain axis
alone and means `{-s, s}` on a dependent axis. A `Graphics` has no domain axes,
so on a `Graphics` `s` is `{-s, s}` on every axis. This one distinction is the
difference between `Plot[..., PlotRange -> 0.5]` and
`Graphics[..., PlotRange -> 0.5]`; it is carried by `GfxRangeCtx.ndomain`, not
by a per-routine reading.

## What a plot stores in its result

1. **Styles on the primitives.** A plot's `PlotStyle` becomes a directive at the
   head of a `List` scope around that curve's or surface's primitives; it is not
   an option of the picture, so it cannot restyle other graphics combined with
   it, and it is not lost when the plot is not the first argument of `Show`.
   The 3D plots follow this rule outright. The 2D `Plot` and `ListPlot` still
   also carry `PlotStyle` as a renderer hint (the 2D zoom re-sampler reads it),
   and `Show` bakes that hint into the plot's own scope before combining, so
   the visible rule is the same.
2. **Resolved values for the options the user gave.** Where the meaning of a
   value depends on the routine, the routine writes the explicit form: a
   numeric `PlotRange` is stored as `{{xmin, xmax}, {ymin, ymax}[, {zmin, zmax}]}`.
   A purely symbolic value (`Automatic`, `All`, `Full`) is stored as given: the
   renderer, `PlotRange[g]` and `AbsoluteOptions` resolve it on demand through
   the same function, `gfx_graphic_range`.
3. **Defaults left implicit.** A default the routine did not need to resolve is
   not written into the result; `Options[Plot3D]` lists it.

## One Show merge rule, 2D and 3D

`Show[g1, g2, ..., opts]`:

- each input's primitives become one `List` scope, with that input's own style
  (`PlotStyle`) baked in;
- the options are `g1`'s, overridden by `opts`;
- `PlotRange` is the union of the inputs' resolved ranges when any input fixes
  one (`gfx_graphic_range`), else it is left automatic;
- `$PlotResample` (2D zoom re-sampling) is dropped, legends are concatenated.

`GraphicsRow`, `GraphicsGrid` and `GraphicsArray` evaluate to a `Graphics`
(each cell's primitives mapped affinely into its cell, through the same range
resolver), so `Show` accepts them like any other input.

## Notebook export

`graphics3d_to_plotly_json` walks the primitive tree as the renderers do
(Lists are scopes, `Directive[...]` applies its directives, one primitive may
hold several lines or polygons) and coerces every coordinate with
`gfx_coerce_double`, so exact coordinates are drawn and every mesh index is in
range.
