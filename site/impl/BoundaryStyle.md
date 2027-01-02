---
source: src/graphics/contourplot.c
---
**What it is.** `BoundaryStyle` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** In `RegionPlot` the option reader of `src/graphics/contourplot.c` stores it and
`region_style` resolves it for each region; `region_primitives` writes the outline as `Line` pieces after
`AbsoluteThickness[2]`, or leaves them out for `None`. `plot3d_split_options` in `plot3d.c` reads it for
`Plot3D`, `ContourPlot3D` and `RegionPlot3D`. In the last two, `iso_rim_lines` in `implicit3d.c` draws the
edges on the walls of the box, in `GrayLevel[0]` for `Automatic`. `split_options_param3d` in
`parametricplot3d.c` reads it for surfaces with two parameters.
