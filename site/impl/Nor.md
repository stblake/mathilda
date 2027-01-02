---
source: src/logic.c
---
**Algorithm.** `builtin_nor` scans its evaluated arguments once. The first `True` gives `False` at once. `False` arguments are dropped and the others kept. If none is kept, every argument was `False` and the result is `True`, which also covers `Nor[]`. If one is kept, the result is its negation `Not[e]`. If some were dropped and two or more remain, the call is rebuilt with those that remain. If nothing changed, `NULL` is returned and the call stays unevaluated.

The head is not `HoldAll`, so there is no short circuit: all arguments are evaluated before the scan. The truth-table functions of the same file do not call this handler; `bp_eval` treats `Nor` as a connective and computes it for 64 assignments at once.

**Data structures.** A temporary array of pointers to the kept arguments.

**Complexity / limits.** Linear in the number of arguments, after the sort that `Orderless` causes. Attributes: `Orderless`, `Protected`.
