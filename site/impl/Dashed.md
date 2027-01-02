---
source: src/graphics/graphics_init.c
---
**What it is.** `Dashed` is a protected symbol with the own-value `Dashing[{Small, Small}]`, set by
`register_directive` in `src/graphics/graphics_init.c`. The name is replaced as soon as the graphic is
evaluated.

**Effect.** `gfx_dash_pts` in `src/graphics/plot_common.c` converts each `Small` through
`gfx_named_size` to 4 points, so the pattern is the same at every plot size. The window, PDF and
notebook renderers use that result. As a directive it lasts to the end of its list; `Dashing[{}]`
switches back to solid lines inside the same list.
