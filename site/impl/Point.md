---
source: src/graphics/render.c
---
**What it is.** `Point` is an inert, protected graphics primitive registered by `register_inert` in
`src/graphics/graphics_init.c`. It is only interpreted when a `Graphics` or `Graphics3D` object is
drawn.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` draws each point as a filled disk with the
radius set by `gfx_point_radius_pts`. The PDF writer (`draw_prim` in `graphics_export.c`) fills the
same disk as four Bezier arcs. `draw_prim_2d` in `graphics_json.c` collects all coordinates of one
`Point` into a single marker trace for notebook figures. `gfx_prims_extent` in `graphics_options.c`
adds the coordinates to the automatic plot range.

**Generated use.** `ListPlot`, `DiscretePlot` and the `Mesh` option of the curve plots emit one
multi-point `Point` for each data set.
