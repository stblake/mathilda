---
source: src/parse.c
---
**Definition.** `List` has no C function of its own. A list is an ordinary `EXPR_FUNCTION` node whose head is the symbol `List` (interned as `SYM_List`); the evaluator evaluates the elements, splices `Sequence`, drops `Nothing`, and leaves the node in place. The attributes are `Locked` and `Protected`.

**Representation.** The parser (`src/parse.c`) turns `{...}` into a `List[...]` node and the printer (`src/print.c`) writes it back with braces; `FullForm` shows the head. A rectangular list of machine numbers can be stored as a dense buffer (`src/pack.c`): large numeric results of functions such as `Range` and `Table` are packed automatically. A packed list still has the head `List`, prints the same and compares equal to the ordinary one; `PackedArrayQ` tells them apart.

**Who reads it.** `Listable` functions thread over lists in the evaluator. Structural functions in `src/list/` and `src/part.c` accept any head but use `List` for their results, and functions that take ranges, variables or specifications expect them in a `List`.

**Complexity / limits.** Reading an element is constant time. Appending or prepending copies the list.
