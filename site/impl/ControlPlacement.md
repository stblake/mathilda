---
source: src/graphics/animate.c
---
**What it is.** `ControlPlacement` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` compares the value with the symbols
`Bottom` and `Top` and stores one of two enumeration values.

**Effect.** `graphics_animate` opens a window of 800 by 500 pixels and reserves a strip whose height depends
on the number of parameters, one slider row for each plus the button row. `Top` puts the strip at the upper
edge and moves the drawing area down by the same height; `Bottom` puts it at the lower edge.
