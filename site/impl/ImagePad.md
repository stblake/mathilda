---
source: src/imagegeom.c
---
**Algorithm.** `builtin_imagepad` reads the amounts, computes the new size and fills the new buffer. For a constant filling the whole buffer is set to the value or colour first. Then each row of the old image is copied as one block to its place. For the other fillings only the pixels of the frame are computed one by one: `pad_src_index` maps a position outside the image to the source pixel, by clamping (`"Fixed"`), by the remainder modulo `n` (`"Periodic"`), or by mirroring with period `2n-2` (`"Reflected"`) or `2n` (`"Reversed"`). The padding can therefore be deeper than the image.

A colour used on a one-channel image is reduced to its luminance.

A volume (`Image3D`) goes to `pad3_run`, with the same fillings except colours.

**Data structures.** One `double` buffer for the source and one for the result, which `build_as` turns into an image modelled on the input.

**Complexity / limits.** Linear in the number of output pixels. Amounts must be integers, and the result must keep at least one pixel in each direction. `Protected`.
