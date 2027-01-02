---
source: src/graphics/render.c
---
**What it is.** `Line` is an inert, protected graphics primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` converts the points to pixels and passes
them to `draw_polyline`, which applies the current thickness and dash pattern along the whole path.
`draw_prim` in `graphics_export.c` writes a PDF path and strokes it. `draw_prim_2d` in
`graphics_json.c` makes one line trace. In three dimensions `bake_node` in `render3d.c` stores the
segments for the window.

**Generated use.** `Plot` and the other curve plots emit one `Line` for each unbroken run of samples;
contour plots emit one two-point `Line` per cell crossing, and the surface plots draw their mesh with it.
