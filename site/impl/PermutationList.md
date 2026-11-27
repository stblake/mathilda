---
source: src/permutations.c
---
**Algorithm.** `builtin_permutationlist` gets an image array from `list_images` (a permutation list, validated) or `cycles_expr_images` (a `Cycles`). The support is trimmed to the largest moved point; with a requested length n shorter than that it emits `PermutationList::lowlen`, otherwise it pads with fixed points and returns the list via `images_to_list`.

**Data structures.** A `uint32_t` image array and an output copy of the requested length.

**Complexity / limits.** O(max(n, support)). Without a length the identity gives `{}`, and a permutation list is returned at its own length.
