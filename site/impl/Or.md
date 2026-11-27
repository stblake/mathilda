---
source: src/boolean.c
---
**Algorithm.** `builtin_or` mirrors `builtin_and` with the roles of `True` and `False` swapped. Under `HoldAll` it evaluates the arguments left to right and returns `True` at the first argument that evaluates to `True`, without evaluating the rest. Arguments that evaluate to `False` are dropped, and the others are kept evaluated. `Or[]` and an all-`False` call give `False`, `Or[e]` is `e`, and a lone survivor is returned bare. When no argument changed, the builtin returns `NULL`.

**Data structures.** A heap array of surviving evaluated arguments, rebuilt into a new `Or` node. `Flat` and `OneIdentity` (from `src/attr.c`) flatten nested `Or`s first.

**Complexity / limits.** O(n) evaluations up to the first `True`. Only literal Booleans are folded: `a || b || a` keeps the repeat, and `!a || a` is not reduced to `True` at evaluation time (`Simplify` does that). `Compile[]` lowers `Or` over Boolean operands to `OP_OR` (`src/compile/compile_emit_logic.c`), evaluating every operand.
