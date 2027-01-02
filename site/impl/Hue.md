---
source: src/graphics/render.c
---
**What it is.** `Hue` is an inert, protected colour head registered by `register_inert` in
`src/graphics/graphics_init.c`; the expression is stored as written.

**Who reads it.** `resolve_color` in `src/graphics/render.c` converts it when drawing, through
`rgba_from_hue`: the hue keeps only its fractional part (so it wraps), saturation and brightness are
clamped to 0 to 1, and the usual six-sector formula gives the red, green and blue channels. Missing
saturation and brightness count as 1. The PDF and notebook writers convert it the same way.

**Other uses.** `named_color_ramp` in `plot_common.c` returns `Hue[0.8 t]` for the `"Rainbow"` ramp.
`ld_blend_color` handles `Lighter` (saturation towards 0, brightness towards 1) and `Darker`
(brightness towards 0 only).
