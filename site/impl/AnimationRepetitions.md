---
source: src/graphics/animate.c
---
**What it is.** `AnimationRepetitions` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` stores -1 for `Infinity` and otherwise
evaluates the value and accepts an integer. Other values are ignored.

**Effect.** `graphics_animate` counts the passes each time the phase reaches the end of a sweep. For
`Forward` and `Backward` it jumps back to the start until the count is reached. For the two-way directions the
count goes up at the far end only. When the number is used up the loop stops advancing the phase but
keeps drawing, and the window remains open for the controls.
