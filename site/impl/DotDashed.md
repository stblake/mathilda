---
source: src/graphics/graphics_init.c
---
**What it is.** `DotDashed` is a protected symbol with the own-value
`Dashing[{0, Small, Small, Small}]`, set by `register_directive` in `src/graphics/graphics_init.c`.

**Effect.** The four lengths alternate between drawn and blank: a zero-length dash that shows as a dot,
a gap, a dash, a gap. `gfx_dash_pts` in `src/graphics/plot_common.c` converts every `Small` to 4
points, so one period is 12 points long at any plot size. The window (`draw_polyline` in `render.c`),
the PDF writer (`set_stroke` in `graphics_export.c`) and the notebook writer (`graphics_json.c`) all
draw from that list.
