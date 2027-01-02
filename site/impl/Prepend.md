---
source: src/core.c
---
**Algorithm.** `builtin_prepend` makes a new expression with the same head, the new element first and all old arguments after it. The result is evaluated, so a head such as `Plus` sorts its arguments again.

Other kinds of first argument have their own paths:

- An association: `assoc_add_rules` puts the rule, or the list of rules, at the front. An old entry with the same key is removed.
- A packed array or `NDArray`: `ndstruct_append` allocates one larger buffer and copies the element and the old data into it, if the element fits the type of the array. Otherwise the array is turned into a list first, so an exact integer in front of real numbers stays exact.
- An atom: the message `Prepend::normal`, and the call stays unevaluated.

A list whose elements are all numbers is offered for packing at the end (`append_offer_pack`).

**Data structures.** A new array of argument pointers; the elements are shared by reference count.

**Complexity / limits.** Linear in the length of the expression. Building a list by repeated `Prepend` is therefore quadratic; `Table`, `Sow` and `Reap`, or `Reverse` at the end are faster. `PrependTo` also stores the result in a variable. Attribute: `Protected`.
