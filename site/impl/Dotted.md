---
source: src/graphics/graphics_init.c
---
**What it is.** `Dotted` is a protected symbol whose own-value `Dashing[{0, Small}]` comes from
`register_directive` in `src/graphics/graphics_init.c`.

**Effect.** The zero length is what makes dots. `gfx_dash_pts` in `src/graphics/plot_common.c` keeps
the zero and turns `Small` into 4 points. The PDF writer (`set_stroke` in `graphics_export.c`) switches
to round line caps when a pattern contains a zero length, so each empty dash appears as a filled
circle of the line's width. The window renderer draws a dot for the same case in `dashed_segment`
(`render.c`).
