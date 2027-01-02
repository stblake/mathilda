---
source: src/graphics/animate.c
---
**What it is.** `ForwardBackward` is an inert, protected symbol registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c`, as the value of `AnimationDirection`, where
it selects `ANIM_DIR_FORWARD_BACKWARD`.

**Effect.** In `graphics_animate` the phase starts at 0 and grows. On reaching 1 the direction flag is turned
round and a repetition is counted; on reaching 0 the flag is turned round again without counting. The
parameter values therefore follow a triangle wave, and one full cycle takes twice as long as a single
forward pass.
