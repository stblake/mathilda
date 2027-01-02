---
source: src/assoc.c
---
**Algorithm.** `builtin_positionindex` groups the elements with `group_indices`, the routine that also serves grouping functions. It gives every distinct element a group number with the help of a hash table, and then lays the positions out group by group in one array. From that the function builds one rule `element -> {positions}` for each group, in the order in which the elements first appear.

`ops_positionindex`, a wrapper installed in `src/assoc_ops.c`, adds the form for an association: each distinct value is mapped to the list of keys that hold it.

**Data structures.** An open-addressing hash table over the distinct elements, and arrays with the order, start and size of the groups. Positions are ordinary integers counted from 1.

**Complexity / limits.** Linear in the length of the list. Elements are the same when they are structurally equal, as with `SameQ`; `1` and `1.` get separate entries. Only the top level is indexed: in a list of lists the sublists are the elements. An argument that is not a list or an association leaves the call unevaluated. `Position` is the better choice for a single value or for a pattern. Attribute: `Protected`.
