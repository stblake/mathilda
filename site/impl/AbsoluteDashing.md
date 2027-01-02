---
source: src/graphics/plot_common.c
---
**What it is.** `AbsoluteDashing` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `gfx_dash_pts` in `src/graphics/plot_common.c` accepts both dashing heads. For this
one the lengths are used directly as points, where `Dashing` multiplies them by the plot width. The
other rules are shared: a single number stands for an equal dash and gap, a list of odd length is
doubled, an empty or all-zero list means solid, and no more than 64 lengths are kept. The window
(`render.c`), PDF (`graphics_export.c`) and notebook (`graphics_json.c`) renderers all call it.
