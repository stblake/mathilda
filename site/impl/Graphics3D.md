---
source: src/graphics/render3d.c
---
**Algorithm.** `Graphics3D` is an inert, protected head registered by `register_inert` in
`src/graphics/graphics_init.c`; its arguments evaluate and the object stays as data. When a result is
displayed in a window, `gfx3d_options_parse` in `src/graphics/render3d.c` reads the options and
`bake_node` walks the primitives once, turning every `Polygon` into a triangle fan with a normal and
every `Line` into segments. Lighting combines 30 percent ambient and 70 percent diffuse light. For
notebooks and web pages `graphics3d_to_plotly_json` in `graphics_json.c` writes a mesh, line and
marker trace for each style.

**Data structures.** The first argument is a primitive or nested list with the same scoping rules as in
`Graphics`; the rest are rules. The plot functions `Plot3D`, `ParametricPlot3D`, `ContourPlot3D` and
`RegionPlot3D` build the same object.

**Complexity / limits.** Linear in the number of primitives, which are converted once and not again when
the view turns. `BoxRatios` scales the three axes; without it the scene keeps its true proportions.
`AxesLabel`, `Boxed`, `ViewPoint` and `AspectRatio` are listed in `Options[Graphics3D]` but no renderer
reads them. There is no PDF output for three-dimensional scenes.
