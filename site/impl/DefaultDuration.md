---
source: src/graphics/animate.c
---
**What it is.** `DefaultDuration` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` evaluates the value and accepts an integer
or a machine number. The default of 1.0 is set in `animate_opts_defaults`.

**Effect.** When no positive `AnimationRate` is given, `graphics_animate` divides the span of the first
parameter by the duration to get the rate. If the duration is not positive either, a pass takes one second.
The speed buttons change a separate factor and leave the duration as it is.
