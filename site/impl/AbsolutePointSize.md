---
source: src/graphics/plot_common.c
---
**What it is.** `AbsolutePointSize` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no evaluation rule.

**Who reads it.** `gfx_point_radius_pts` in `src/graphics/plot_common.c` returns half its number as the
radius in points; `PointSize` goes through the same function but is first multiplied by the plot width.
The names `Tiny`, `Small`, `Medium` and `Large` give diameters of 2, 3, 5 and 8 points through
`gfx_named_size`. The window (`render.c`) and PDF (`graphics_export.c`) renderers apply it to `Point`.
The notebook writer `graphics_json.c` ignores it and uses a fixed marker size.
