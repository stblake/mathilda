---
source: src/graphics/animate.c
---
**What it is.** `AnimationRate` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` evaluates the value and keeps it if it is
an integer or a machine number; an exact fraction such as 1/2 is not one and is ignored.

**Effect.** `graphics_animate` uses the rate as units of the first iterator per second. If it is not
positive, the span divided by `DefaultDuration` is used. For every frame the phase grows by the rate times the
speed factor times the elapsed time, divided by the span, so the motion does not depend on how many
frames are drawn.
