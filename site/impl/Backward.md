---
source: src/graphics/animate.c
---
**What it is.** `Backward` is an inert, protected symbol registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no value of its own.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c`, as the value of `AnimationDirection`,
where it selects `ANIM_DIR_BACKWARD`.

**Effect.** `graphics_animate` starts with the phase at 1, the maximum of every parameter, and lowers it. At
0 the phase returns to 1 and a pass is counted. After the last pass allowed by `AnimationRepetitions` it stays
at 0, so the animation ends with the parameter at its minimum.
