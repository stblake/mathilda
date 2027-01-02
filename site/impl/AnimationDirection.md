---
source: src/graphics/animate.c
---
**What it is.** `AnimationDirection` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` compares the value, unevaluated, with the
four symbols `Forward`, `Backward`, `ForwardBackward` and `BackwardForward` and stores an enumeration
value. Another value is ignored without a message.

**Effect.** The loop in `graphics_animate` keeps a phase between 0 and 1 that drives all parameters. The
direction sets the starting end and what happens at each end: `Forward` and `Backward` jump back to
their start, and the two-way values reverse the sign of the motion.
