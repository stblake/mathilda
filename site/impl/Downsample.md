---
references:
  - "R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983)."
  - "P. P. Vaidyanathan, *Multirate Systems and Filter Banks* (Prentice Hall, 1993)."
source: src/signal/resample.c
---
**Algorithm.** `builtin_downsample` calls the shared `updown(res, false)`. For a List, `list_depth` measures the nesting along first elements, and `rect_check` lowers that rank until the array is rectangular to that depth. `parse_steps` reads the step `n` and the optional offset `k`, each a positive integer or a list with one entry per level; missing levels default to 1. An offset larger than its step gives `::offset`. `down_rec` then builds `List`s recursively, keeping indices `k - 1 + j n` at each level, and `expr_copy`s the leaves (a reference-count bump), so exact and symbolic elements pass through untouched.

A visible `NDArray` or packed buffer goes to `nd_updown`, which never boxes. It sizes each level as `(d - k)/n + 1`. A rank-1 array of 8- or 16-byte elements is one strided copy of `uint64` words (complex values move as word pairs). Any other rank or dtype uses a multi-index walk with one `memcpy` of `ndt_elem_size(dtype)` bytes per element. `expr_new_ndarray_like` keeps the dtype, so an `int64` array stays exact.

**Data structures.** Boxed `List` trees for the symbolic path, and a raw byte buffer of the input's dtype for the buffer path. On allocation failure the call falls back to `ndarray_delist_and_reeval`. The head is on `pack.c`'s `AWARE` and `INT64_OK` lists. `Compile[]` rows `vi`, `vii`, `vk`, `vkk` keep the element type (`'S'`).

**Complexity / limits.** `O(output size)` time and memory; no arithmetic is done. There is no anti-alias filter; that is `Decimate`. A ragged List is processed only to its rectangular depth.
