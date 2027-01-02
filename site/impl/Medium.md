---
source: src/graphics/plot_common.c
---
**What it is.** `Medium` is an inert, protected symbol registered in `src/graphics/graphics_init.c`. It
only has a meaning inside a size directive or the `ImageSize` option.

**Who reads it.** `gfx_named_size` in `src/graphics/plot_common.c` returns 2 points for a thickness, 5
points for a point diameter and 7 points for a dash. `gfx_thickness_pts`, `gfx_point_radius_pts` and
`gfx_dash_pts` call it on behalf of the window, PDF and notebook renderers. `parse_image_size` in
`graphics_json.c` reads `ImageSize -> Medium` as 360 pixels.
