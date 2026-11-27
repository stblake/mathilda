---
source:
  - src/funcprog.c
  - src/permutations.c
---
**Algorithm.** `builtin_permute` (in `funcprog.c`) builds `dest[i]`, the 0-based target of the element at position i. For a permutation list it validates distinct entries in `1..k` (`Permute::permlist`), finds the largest moved position (`Permute::lowlen` if past the end) and copies the images; for `Cycles` it validates disjointness and maps each c_j to c_{j+1}. The output places each element at its destination, keeping the head. For a `PermutationGroup` it calls `perm_group_elements` (in `permutations.c`) and emits one rearranged copy per group element, built directly from the element's image array. A visible `NDArray` is delisted and re-evaluated.

**Data structures.** A `size_t` destination array, a `seen` byte map for validation, and for groups the contiguous image array returned by the closure.

**Complexity / limits.** O(n) for one permutation; O(|G| x n) for a group. Named groups (`CyclicGroup[n]` and so on) are recognised by `GroupElements` but not by `Permute`, which leaves such a call unevaluated.
