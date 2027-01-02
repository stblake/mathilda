---
source: src/graphics/graphics_init.c
---
**Algorithm.** `Graphics` is an inert, protected head registered by `register_inert` in
`src/graphics/graphics_init.c`. Its arguments evaluate normally, so named colours and `Table` calls
inside it are expanded, and the result stays as data. Drawing starts only when a finished result is
displayed or exported. Three renderers walk the same tree. `draw_primitive` in `render.c` draws in a
window, with the options read by `gfx_options_parse`. `graphics_export_pdf` in `graphics_export.c`
writes vector PDF. `graphics_to_plotly_json` in `graphics_json.c` produces the figure for notebooks and
web pages.

**Data structures.** The first argument is a primitive or a nested list; the other arguments are rules.
A `List` opens a style scope: colour, opacity, thickness, point size and dash pattern are saved at the
start and restored at its end, and `Directive` applies its members in the current scope. Sizes are
resolved by `gfx_thickness_pts`, `gfx_point_radius_pts` and `gfx_dash_pts` in `plot_common.c`. The plot
functions also store metadata nodes such as `$PlotLegendData` among the options.

**Complexity / limits.** Drawing is linear in the number of primitives. The automatic range comes from
`gfx_prims_extent` in `graphics_options.c`, one pass over the tree. Unknown primitives and options are
ignored by the renderers without a message. PDF output covers two-dimensional graphics only.
