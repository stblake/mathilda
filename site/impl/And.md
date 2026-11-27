---
source: src/boolean.c
---
**Algorithm.** `builtin_and` runs with `HoldAll`, so it evaluates its arguments itself, left to right. The first argument that evaluates to `False` ends the call: everything evaluated so far is freed, the rest are never evaluated, and the result is `False`. Arguments that evaluate to `True` are dropped, and the others are kept in their evaluated form. `And[]` and an all-`True` call give `True`, `And[e]` evaluates and returns `e`, and a single survivor is returned bare. When nothing changed (no `True` dropped and no argument rewritten, tested with `expr_eq`), the builtin returns `NULL` so the evaluator can reach its fixed point.

**Data structures.** A heap array of the evaluated surviving arguments, rebuilt into a new `And` node. `Flat` and `OneIdentity` (set in `src/attr.c`) make the evaluator flatten nested `And`s before the builtin sees them.

**Complexity / limits.** One evaluation per argument up to the first `False`, so O(n) plus the cost of the arguments. Only the literal symbols `True`/`False` are acted on: duplicates and contradictions (`a && a`, `a && !a`) are kept, and `Simplify` reduces those. In `Compile[]` (`src/compile/compile_emit_logic.c`) `And` over Boolean operands lowers to a chain of `OP_AND`; the compiled form evaluates every operand rather than short-circuiting.
