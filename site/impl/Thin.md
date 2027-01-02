---
source: src/graphics/graphics_init.c
---
**What it is.** `Thin` is a protected symbol whose own-value `Thickness[Tiny]` is set by
`register_directive` in `src/graphics/graphics_init.c`. Evaluating a graphic replaces the name, so the
stored object contains `Thickness[Tiny]`.

**Effect.** `gfx_named_size` in `src/graphics/plot_common.c` gives 0.5 points for `Tiny` used as a
thickness, and `gfx_thickness_pts` hands that width to the window, PDF and notebook renderers. It does
not change with the plot size. A screen may still draw the line one pixel wide, since a pixel is the
smallest mark it can show.
