---
source: src/part.c
---
**Algorithm.** `builtin_rest` makes a new expression with the same head and all arguments from the second on. The evaluator evaluates the result, so a sum with one term left becomes that term. An association keeps its head, and its remaining entries keep their keys.

For a packed array or `NDArray`, `ndstruct_head_tail` copies everything after the first row in one block and returns an array of the same type. When it cannot, for example because nothing would be left, `ndstruct_delist_repack` does the work on an ordinary list. Linked lists have their own routine.

An atom gives the message `normal`, and an expression without arguments gives `norest` (`most_rest_decline`). The call then stays unevaluated.

**Data structures.** A new array of argument pointers; the elements are shared with the original by reference count.

**Complexity / limits.** Linear in the number of elements. A recursion that calls `Rest` at every step is quadratic in the length of the list, and its depth is limited by `$RecursionLimit`; `Fold` or `Scan` avoids both. Attribute: `Protected`.
