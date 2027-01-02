---
source: src/logic.c
---
**Algorithm.** `builtin_nand` scans its evaluated arguments once. The first `False` gives `True` at once. `True` arguments are dropped and the others kept. If none is kept, every argument was `True` and the result is `False`, which also covers `Nand[]`. If one is kept, the result is its negation `Not[e]`. If some were dropped and two or more remain, the call is rebuilt with those that remain. If nothing changed, `NULL` is returned and the call stays unevaluated.

The head is not `HoldAll`, so there is no short circuit: all arguments are evaluated before the scan. The decision functions of the same file (`TautologyQ`, `SatisfiableQ`, `BooleanMinimize`) do not call this handler. They know `Nand` as a connective and evaluate it with word operations in `bp_eval`.

**Data structures.** A temporary array of pointers to the kept arguments.

**Complexity / limits.** Linear in the number of arguments, after the sort that `Orderless` causes. Attributes: `Orderless`, `Protected`.
