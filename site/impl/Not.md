---
source: src/boolean.c
---
**Algorithm.** `builtin_not` (registered in `boolean_init`) folds the two literal Booleans (`Not[True]` is `False`, `Not[False]` is `True`) and then rewrites the negations that have a direct written form. `Not[Not[a]]` returns the inner argument `a`. A two-argument relation is replaced by its complement: `Equal`/`Unequal` swap, `Less` becomes `GreaterEqual` and back, `Greater` becomes `LessEqual` and back. `Element[x, d]` becomes `NotElement[x, d]` unless the first argument is an `Alternatives` or `List`, because "some xi is not in d" is not the same statement as "no xi is in d". Anything else, including a relation chain (`Inequality[...]`), a connective such as `a && b`, and a non-Boolean atom, returns `NULL` and stays as `Not[e]`.

**Data structures.** None beyond the argument tree. Heads are compared as interned `SYM_*` pointers, and the flipped relation is a fresh two-argument node built from copies of the operands.

**Complexity / limits.** O(1) work per call, plus the copy of the two operands when a relation flips. `Not` has only `Protected`: it is not `Listable`, so `Not[{True, False}]` stays unevaluated (use `Not /@ list`). De Morgan expansion is not done at evaluation time; `LogicalExpand` does it. Inside `Compile[]`, `Not` of a Boolean operand lowers to `OP_NOT` (`src/compile/compile_emit_logic.c`).
