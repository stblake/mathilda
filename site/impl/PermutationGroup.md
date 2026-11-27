---
source: src/permutations.c
---
**Algorithm.** `PermutationGroup` has no evaluator: `permutations_init` only marks it `Protected` and sets its docstring, so `PermutationGroup[{g1, ...}]` stays as written and the generators are the representation. Group functions reach it through `perm_group_elements`, which converts each generator with `cycles_expr_images`, takes the degree as the largest moved point, and closes the set under composition.

**Data structures.** The inert expression itself; the closure uses the `PermSet` hash set of image arrays only while a group function runs.

**Complexity / limits.** Every query recomputes the closure, O(|G| x generators x degree); results are not cached on the group.
