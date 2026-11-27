---
source: src/permutations.c
---
**Algorithm.** `builtin_grouporder` first checks `named_group_kind`: `CyclicGroup[n]` is n, `DihedralGroup[n]` 2n, and `SymmetricGroup[n]`/`AlternatingGroup[n]` are n! (halved for the alternating group) computed with GMP's `mpz_fac_ui` and normalised. Any other group is enumerated by `perm_group_elements` (the closure `GroupElements` uses) and its element count returned.

**Data structures.** For named groups only a GMP integer; otherwise the `PermSet` closure, freed after counting.

**Complexity / limits.** Closed forms are O(1) or one factorial at any degree up to 100000. A `PermutationGroup` costs a full enumeration, bounded by `PERM_MAX_CELLS`, since no Schreier-Sims order computation is implemented.
