---
source: src/imagefilter.c
---
**Algorithm.** `builtin_boxmatrix` reads the radius or pair of radii with `matrix_radii`. The box has `2 r1 + 1` rows and `2 r2 + 1` columns. Without a second argument the result has this size. With one, the result has the requested size, the box is centered in it, and each entry is 1 inside the box and 0 outside. If the requested size is smaller than the box, the box is cut.

Centering needs an equal margin on both sides, so the call stays unevaluated when the parity of the requested size differs from that of the box.

**Data structures.** A byte array is filled first and turned into a `List` of rows of integers by `matrix_from_buf`. The result is an ordinary integer matrix, not an image.

**Complexity / limits.** Linear in the number of entries. Radii must be nonnegative integers. There is no normalization and there are no options. `Protected`.
