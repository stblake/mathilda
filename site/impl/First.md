---
source: src/part.c
---
**Algorithm.** `builtin_first` looks at the kind of its argument.

- An ordinary expression: the first argument is returned. If the expression is an association, its first entry is a rule and the right-hand side of it is returned (`first_last_element`).
- A packed array or `NDArray`: `ndstruct_head_tail` reads the first element from the buffer, or the first row when the array has more than one dimension.
- A linked list: `ll_first_last` returns the first element without walking through the list.
- An atom or an expression without arguments: the second argument if there is one. Otherwise `first_last_empty` gives the message `normal` or `nofirst`, and the call stays unevaluated. Rational and complex numbers count as atoms.

**Data structures.** None. The element is shared with the original by reference count, not copied.

**Complexity / limits.** Constant time for lists of any length; the first row of an array costs one copy of that row. The call does not hold its argument, so the whole of `expr` is evaluated first. Attribute: `Protected`.
