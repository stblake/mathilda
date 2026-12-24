---
references:
  - "R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983)."
  - "P. P. Vaidyanathan, *Multirate Systems and Filter Banks* (Prentice Hall, 1993)."
source: src/signal/resample.c
---
**Algorithm.** `builtin_upsample` calls `updown(res, true)`, sharing the argument handling of `Downsample`: `list_depth`/`rect_check` find the rectangular rank, and `parse_steps` reads `n` and the offset `k` (scalars or per-level lists, `1 <= k <= n`). For a List, `up_rec` makes `d·n` slots per level, puts the recursively upsampled element at slot `k - 1` of each block, and fills the rest with `zero_rec` sub-blocks. `all_inexact` scans the leaves first, so the filler is `0.` when every element is a `Real`, MPFR or inexact `Complex`, and the exact `0` otherwise.

For an `NDArray` or packed buffer, `nd_updown` `calloc`s the output, so the zeros come free for every dtype. It scatters each input element to index `i·n + k - 1` per level: a strided word copy for rank 1, a multi-index walk otherwise. `expr_new_ndarray_like` keeps the dtype.

**Data structures.** Boxed `List` trees, or one zero-initialised buffer of the input's dtype. The head is on `pack.c`'s `AWARE` and `INT64_OK` lists. `Compile[]` rows `vi`, `vii`, `vk`, `vkk` keep the element type (`'S'`).

**Complexity / limits.** `O(Π n_i · size)` for the output, most of it zeros. `PolyphaseFilter` and `RationalResample` avoid forming the zeros when upsampling is followed by filtering.
