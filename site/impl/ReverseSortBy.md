---
source: src/sort.c
---
**Algorithm.** `builtin_reverse_sort_by` reduces the work to `SortBy`. For two arguments it builds the corresponding `SortBy` call (`sort_call_as`), runs `builtin_sort_by`, and reverses the elements of the result with `reverse_top_level`. Ties are broken by the canonical order of the elements themselves, so after the reversal equal keys appear in reverse canonical order.

The form with an ordering function p is not a reversal of the finished list. `sort_by_with_p` puts the elements in canonical order first and then merge-sorts them with the test `p[key2, key1]`, that is, with the two arguments of p exchanged. An association is sorted by `f` of each value, and the keys go with their values. With one argument the operator form stays unevaluated until it is applied.

**Data structures.** The keys are computed once per element and stored next to the elements. A packed array is reversed directly in its buffer, one row at a time.

**Complexity / limits.** n evaluations of `f`, O(n log n) comparisons, and a linear reversal. Attributes: `Protected`.
