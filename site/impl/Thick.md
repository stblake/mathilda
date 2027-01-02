---
source: src/graphics/graphics_init.c
---
**What it is.** `Thick` is a protected symbol with an own-value, set by `register_directive` in
`src/graphics/graphics_init.c`. It evaluates to `Thickness[Large]`, so no renderer ever sees the
symbol itself once the graphic has been evaluated.

**Effect.** `gfx_thickness_pts` in `src/graphics/plot_common.c` asks `gfx_named_size` for the width of
`Large`, which is 3 points. The result does not depend on the plot size. The window, PDF and notebook
renderers use the same function. Because the symbol is protected, an assignment such as `Thick = 5` is
refused.
