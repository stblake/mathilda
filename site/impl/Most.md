---
source: src/part.c
---
**Algorithm.** `builtin_most` makes a new expression with the same head and all arguments except the last. The evaluator then evaluates the result, so `Most[a + b]` is `a` and not `Plus[a]`. An association keeps its head and so remains an association.

A packed array or `NDArray` is handled by `ndstruct_head_tail`, which copies all rows except the last in one block and returns an array of the same type. If that is not possible, for example when only one row would be left to drop, `ndstruct_delist_repack` does it on an ordinary list. Linked lists have their own routine.

An atom gives the message `normal`, and an expression without arguments gives `norest` (`most_rest_decline`). The call then stays unevaluated.

**Data structures.** A new array of argument pointers; the elements themselves are shared with the original by reference count.

**Complexity / limits.** Linear in the number of elements, because the pointers are copied. Removing elements one at a time in a loop is therefore quadratic; use `Take` or `Drop` with a count. Attribute: `Protected`.
