---
source: src/imagegeom.c
---
**Algorithm.** `builtin_imagecrop` first finds a window and then copies it.

- With a size `{w, h}` the window starts at `(W - w)/2` and `(H - h)/2`, rounded down, so an odd remainder is removed at the right and bottom. A third argument moves the window to one side: `Left` keeps the right part, `Top` keeps the lower part.
- Without a size `border_trim` moves each of the four sides inward while its whole row or column equals the top left pixel. An image of one colour is returned unchanged.

A volume (`Image3D`) accepts only a size with three numbers (`crop3_run`).

**Data structures.** The image is decoded to a `double` buffer. The result is built by `build_as`, which takes the input image as its model.

**Complexity / limits.** Linear in the number of pixels kept, plus the rows and columns examined when trimming. Sizes must be positive integers not larger than the image; otherwise the call stays unevaluated. `Protected`.
