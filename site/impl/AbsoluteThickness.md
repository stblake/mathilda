---
source: src/graphics/plot_common.c
---
**What it is.** `AbsoluteThickness` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. It never evaluates to anything else.

**Who reads it.** `gfx_thickness_pts` in `src/graphics/plot_common.c` returns its number unchanged as a
width in points, where `Thickness` multiplies by the plot width. Names go through `gfx_named_size`.
The function serves the window (`render.c`), PDF (`graphics_export.c`) and notebook
(`graphics_json.c`) renderers.

**Generated use.** `RegionPlot` (`region_primitives` in `contourplot.c`) emits `AbsoluteThickness[2]`
before the boundary lines so that the outline does not depend on the size of the figure.
