---
source: src/graphics/plot_common.c
---
**What it is.** `Large` is an inert, protected symbol registered in `src/graphics/graphics_init.c`.
`Thick` is defined as `Thickness[Large]`.

**Who reads it.** `gfx_named_size` in `src/graphics/plot_common.c` returns 3 points for a thickness, 8
points for a point diameter and 12 points for a dash. The three converters `gfx_thickness_pts`,
`gfx_point_radius_pts` and `gfx_dash_pts` pass the result to the window, PDF and notebook renderers,
so a named size is the same in all of them. `ImageSize -> Large` is read by `parse_image_size` in
`graphics_json.c` as 576 pixels.
