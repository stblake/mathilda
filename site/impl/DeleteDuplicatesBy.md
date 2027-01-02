---
source: src/list/setops.c
---
**Algorithm.** `builtin_deleteduplicatesby` walks through the elements once. For each it evaluates `f[element]` and tries to add the result to a hash set. If the value is new, the position of the element is recorded as kept; if it is already there, the element is dropped. At the end the kept elements are collected in their original order. Values are compared as `SameQ` does, so `1` and `1.` count as different.

For an association `f` is applied to the values, and the result is an association with the surviving entries. The head of any other expression is kept, so the function also works on `g[...]`.

**Data structures.** `LLIdxSet`, an open-addressing hash set of positions, which looks the values up in an array of all the results of `f`. An array of the kept positions. The input is read through `LLSeq`, which covers ordinary expressions, associations and linked lists.

**Complexity / limits.** Linear in the length: one evaluation of `f` and one hash probe for each element. The results of `f` are all held in memory until the end. There is no compiled path, since `f` can return anything. An argument without elements, such as a number, leaves the call unevaluated. With one argument, `DeleteDuplicatesBy[f]` is an operator that can be applied to a list. Attribute: `Protected`.
