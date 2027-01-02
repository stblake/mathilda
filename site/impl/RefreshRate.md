---
source: src/graphics/animate.c
---
**What it is.** `RefreshRate` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` evaluates the value and accepts an integer or
a machine number. The default of 60 comes from `animate_opts_defaults`.

**Effect.** `graphics_animate` passes the number, cut to an integer, to the window library as the target
frame rate, which then waits at the end of a frame when there is time left. The phase advances by the
measured time since the last frame, so a low refresh rate makes the motion coarser but not slower.
