---
source: src/graphics/render.c
---
**What it is.** `Circle` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` draws the outline with the current colour,
thickness and dashing; a missing centre counts as `{0, 0}` and a missing radius as 1. In the PDF
writer, `path_circle` in `graphics_export.c` builds the circle from four cubic Bezier arcs.
`draw_prim_2d` in `graphics_json.c` samples it as a closed polyline for the notebook figure, and a
graphic that contains circles or disks at the top level is shown there without axes and with equal
scales. `gfx_prims_extent` in `graphics_options.c` adds the centre plus and minus the radius to the plot
range.
