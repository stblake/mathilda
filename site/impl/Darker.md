---
source: src/graphics/graphics_init.c
---
**Algorithm.** `builtin_darker` shares `ld_builtin` with `Lighter`, with black as the target. The
fraction defaults to 1/3; anything that is not a real number from 0 to 1 makes the call return `NULL`.
`ld_apply` walks nested lists, and `ld_blend_color` moves each channel `x` to `x + f (t - x)` by
`ld_blend_component`. The target is 0 for `RGBColor` and `GrayLevel`. For `CMYKColor` black is the ink
vector `(0, 0, 0, 1)`. For `Hue` only the brightness moves to 0, so hue and saturation are kept.
An opacity argument is copied unchanged.

**Data structures.** Plain expression trees. The blend uses the evaluator's arithmetic, so exact
channels give exact results; one inexact channel or an inexact fraction makes every channel a machine
number.

**Complexity / limits.** Linear in the number of colours. An argument that is not one of the four
colour heads stays unevaluated. `Darker[c, 1]` is always black, and the original colour cannot be
recovered from it.
