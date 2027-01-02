---
source: src/graphics/render.c
---
**What it is.** `Polygon` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `draw_primitive` in `src/graphics/render.c` fixes the direction of the corners and
draws a triangle fan from the first one, which is exact for convex shapes only. The PDF writer
(`draw_prim` in `graphics_export.c`) writes the outline as one filled path. `graphics_json.c` writes a
filled trace in two dimensions and a mesh in three. In the 3D window `bake_node` in `render3d.c` also
splits each face into a triangle fan and lights it by its normal.

**Generated use.** `Plot3D`, `ParametricPlot3D`, `ContourPlot3D` and `RegionPlot3D` build surfaces from
it; `Filling`, `RegionPlot` and the two-parameter `ParametricPlot` use it in the plane.
