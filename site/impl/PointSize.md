---
source: src/graphics/plot_common.c
---
**What it is.** `PointSize` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `gfx_point_radius_pts` in `src/graphics/plot_common.c` reads the number as a
diameter, multiplies it by the plot width and returns half of it as the radius in points. A size name
goes through `gfx_named_size`, which gives 2, 3, 5 and 8 points for `Tiny`, `Small`, `Medium` and
`Large`. The window renderer (`draw_primitive` in `render.c`) and the PDF writer (`apply_directive` in
`graphics_export.c`) use it. The notebook writer `graphics_json.c` does not: it draws all points with a
fixed marker of size 6.
