---
source: src/graphics/animate.c
---
**What it is.** `AnimationRunning` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` compares the value with the symbols
`True` and `False`. Anything else leaves the default, `True`.

**Effect.** The value is the starting state of the `running` flag in `graphics_animate`. While the flag is off,
the phase does not change and the same parameter values are used for each redraw. The play button and the
space bar switch the flag, and so does reaching the last pass of `AnimationRepetitions`.
