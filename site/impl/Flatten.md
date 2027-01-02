---
source: src/list/flatten.c
---
**Algorithm.** `builtin_flatten` checks the level argument first. For the plain and the numbered form, `flatten_rec` walks the expression from left to right: a part whose head is the one being flattened is replaced by its elements as long as levels remain, and anything else is collected. The head defaults to the head of the first argument; a third argument names another.

For a list of lists of levels, `fg_parse` reads the groups and adds the levels not mentioned as groups of their own. `fg_collect` lists every part at the deepest level named, with its position; `fg_sort` orders them by the position read in the order of the groups (a merge sort); and `fg_build` cuts the sorted sequence into the nested result. Nothing requires the rows to have equal length.

**Data structures.** A growing array of references to the collected parts; the parts themselves are shared, not copied. A packed list or `NDArray` is reshaped on its buffer by `ndstruct_flatten`. A `LinkedList` gives a `LinkedList`.

**Complexity / limits.** Linear in the number of parts for the ordinary form, with constant stack use for nesting in the last argument; `O(n log n)` for the regrouping form. Attribute: `Protected`.
