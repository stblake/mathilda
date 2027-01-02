---
source: src/part.c
---
**Algorithm.** `builtin_last` is the mirror image of `First`. An ordinary expression gives its last argument; an association gives the value of its last entry (`first_last_element`). For a packed array or `NDArray`, `ndstruct_head_tail` reads the last element, or the last row of a higher-dimensional array, from the buffer. A linked list returns its last element through `ll_first_last`, without walking through the list.

An atom or an expression without arguments gives the second argument if there is one. Otherwise `first_last_empty` gives the message `normal` or `nolast` and the call stays unevaluated. Rational and complex numbers count as atoms, so `Last[2/3]` is not 3.

**Data structures.** None. Arguments are stored in an array, so the last one is found by its index, and it is shared with the original by reference count.

**Complexity / limits.** Constant time for any length; the last row of an array costs one copy of that row. The elements are taken in stored order: `Last[a + b]` is the last term in the canonical order of `Plus`, not as it was typed. Attribute: `Protected`.
