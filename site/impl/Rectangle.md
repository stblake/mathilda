---
source: src/graphics/render.c
---
**What it is.** `Rectangle` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` converts the two corners to pixels and
fills the box between them with the current colour and opacity. The PDF writer (`draw_prim` in
`graphics_export.c`) writes a PDF rectangle and `draw_prim_2d` in `graphics_json.c` a closed filled
trace. `gfx_prims_extent` in `graphics_options.c` adds both corners to the plot range.

**Generated use.** `ContourPlot` and `DensityPlot` colour their cells with one `Rectangle` each, which
is why shading with many `PlotPoints` makes a large graphic.
