---
source: src/graphics/animate.c
---
**What it is.** `Forward` is an inert, protected symbol registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no value and no effect outside an option.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c`, as the value of `AnimationDirection`. It
selects `ANIM_DIR_FORWARD`, which is also the default of `animate_opts_defaults`.

**Effect.** In `graphics_animate` the phase starts at 0 and grows. When it reaches 1 it is set to 0 again and
the pass counter goes up; once `AnimationRepetitions` passes are done the phase stays at 1 and the animation
stops on the last frame.
