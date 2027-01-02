---
source: src/graphics/plot_common.c
---
**What it is.** `Tiny` is an inert, protected symbol registered in `src/graphics/graphics_init.c`. It
has no value; a directive that contains it is interpreted when the picture is drawn.

**Who reads it.** `gfx_named_size` in `src/graphics/plot_common.c` holds one small table per use: 0.5
points for a thickness, 2 points for a point diameter and 2 points for a dash. It is called by
`gfx_thickness_pts`, `gfx_point_radius_pts` and `gfx_dash_pts`, which serve the window, PDF and
notebook renderers. As an `ImageSize` it is read by `parse_image_size` in `graphics_json.c`, where it
means 90 pixels.
