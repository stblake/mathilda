---
source: src/graphics/graphics_init.c
---
**Algorithm.** `builtin_lighter` calls the shared `ld_builtin` with white as the target. The fraction
defaults to 1/3 and must be a real number from 0 to 1, otherwise the call returns `NULL` and stays
unevaluated. `ld_apply` maps over nested lists and hands each colour to `ld_blend_color`, which
replaces every channel `x` by `x + f (t - x)` through `ld_blend_component`. The target `t` depends on
the colour head: 1 for `RGBColor` and `GrayLevel`, 0 for the four inks of `CMYKColor`, and for `Hue`
saturation 0 and brightness 1 with the hue itself left alone. `Hue[h]` is first read as
`Hue[h, 1, 1]`. A trailing opacity argument is copied through.

**Data structures.** Ordinary expressions; channels are combined by the evaluator's own arithmetic, so
integers and rationals stay exact. If any channel or the fraction is inexact, all channels are
converted to machine numbers.

**Complexity / limits.** Linear in the number of colours. Blending is done channel by channel in the
colour's own space, not in a perceptual space, so equal fractions are not equal visual steps.
