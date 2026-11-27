---
source: src/permutations.c
---
**Algorithm.** `builtin_permutationcycles` validates the list with `list_images` (entries a permutation of `1..n`, else `PermutationCycles::permlist`), producing a 0-based image array, and converts it with `images_to_cycles`, the same canonical builder `Cycles` uses. With a second argument it moves the cycle list under that head instead of `Cycles`.

**Data structures.** A `uint32_t` image array of length n.

**Complexity / limits.** O(n).
