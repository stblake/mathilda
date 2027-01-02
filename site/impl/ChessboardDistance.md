---
source: src/imagefilter.c
---
**What it is.** A symbol used as a setting. It has no evaluation rule; its attribute `Protected` is set in `src/attr.c` and its usage text in `src/info_symbols.c`.

**Where it is read.** `builtin_distancetransform` accepts it for `DistanceFunction`. It then runs `dt_chamfer` with cost 1 for both straight and diagonal steps: one pass over the image from the top left and one from the bottom right. For this metric the two passes give the exact distance. It works for plane images only, not for volumes.

`builtin_imagecorrelate` accepts it as the third argument and computes, at each pixel, the largest absolute difference between the neighbourhood and the kernel.

**Limits.** No other function in the kernel gives the name a meaning.
