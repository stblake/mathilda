---
source: src/graphics/graphics_export.c
---
**What it is.** `Arrow` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** In the PDF writer (`src/graphics/graphics_export.c`), `arrow_data_points` reads the
path: a list of points, or a `BezierCurve` sampled at 32 points per segment by de Casteljau's rule.
`polyline_setback` cuts the requested length off each end, and returns nothing when the two gaps use up
the whole line. The shaft is then stroked and a filled triangle is drawn at the end, its size set by
`Arrowheads`. The window renderer (`draw_primitive` in `render.c`) draws the shaft with the current
thickness and a head no longer than 40 percent of the last segment. `gfx_prims_extent` in
`graphics_options.c` counts the points for the plot range. `graphics_json.c` has no case for it.
