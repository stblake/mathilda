---
source: src/permutations.c
---
**Algorithm.** `builtin_groupelements` calls `perm_group_elements`, which first turns a named group into a `PermutationGroup` (`named_group_to_permgroup`: symmetric from (1 2) and (1 ... n), alternating from (1 2 k), cyclic from (1 ... n), dihedral from a rotation and a reflection). It widens every generator's image array to the group degree, seeds a hash set with the identity, and closes breadth-first: each element in insertion order times each generator, added with `permset_add` when new. The cells are then sorted lexicographically (`perm_cmp`) and each is rendered with `images_to_cycles`. Optional positions select from that list, negative from the end.

**Data structures.** `PermSet`: a contiguous `uint32_t` cell array of `count x deg` images in insertion order plus an open-addressing slot table hashed by `perm_hash`.

**Complexity / limits.** O(|G| x generators x degree) time and O(|G| x degree) memory. When elements x degree exceeds `PERM_MAX_CELLS` (2^27, about 512 MB) the call is left unevaluated.
