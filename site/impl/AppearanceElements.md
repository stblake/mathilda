---
source: src/graphics/animate.c
---
**What it is.** `AppearanceElements` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` keeps five switches: play, step,
direction, speed and reset. `None` turns all of them off. A literal list first turns them off and then turns
on those whose names it contains; names it does not know, and the slider names, have no effect. `All` leaves
the defaults, which are all on.

**Effect.** `graphics_animate` lays out one slot for each button that is switched on and draws the row
under the sliders. Key presses are handled separately and do not depend on these switches.
