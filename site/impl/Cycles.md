---
source: src/permutations.c
---
**Algorithm.** `builtin_cycles` validates the cycle list with `cycles_check` (lists of distinct positive integers, disjoint across cycles). For a dense support it expands the cycles into a 0-based image array with `cycles_images` and rebuilds the canonical form with `images_to_cycles`, which walks each unvisited moved point, so cycles start at their smallest point, fixed points vanish and cycles are ordered by first point; a very sparse support is canonicalised directly by `cycles_canonical_sparse`. If the canonical form equals the input it returns `NULL`, so `Cycles` is a fixed point.

**Data structures.** A `uint32_t` image array of length equal to the largest point (point i+1 goes to `img[i]+1`).

**Complexity / limits.** O(max point) per canonicalisation (O(m log m) on the sparse path). Invalid input stays unevaluated.
