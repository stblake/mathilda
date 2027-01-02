---
source: src/graphics/plot_common.c
---
**What it is.** `Small` is an inert, protected symbol registered in `src/graphics/graphics_init.c`. The
named patterns `Dashed`, `Dotted` and `DotDashed` are written in terms of it.

**Who reads it.** `gfx_named_size` in `src/graphics/plot_common.c` maps it to 1 point for a thickness, 3
points for a point diameter and 4 points for a dash or gap. The callers are `gfx_thickness_pts`,
`gfx_point_radius_pts` and `gfx_dash_pts`, shared by the window, PDF and notebook renderers. In
`ImageSize -> Small`, `parse_image_size` in `graphics_json.c` reads it as 180 pixels.
