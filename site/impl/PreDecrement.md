---
source: src/core.c
---
**Algorithm.** `builtin_predecrement` calls the shared worker `increment_core` with the step 1, mode `IC_SUB` and `pre = true`. The worker evaluates the indices of the target once, evaluates the target to get the old value, evaluates `Plus[old, Times[-1, 1]]`, and writes the result back by evaluating `Set[target, new]`. Because `pre` is true it returns the new value; that flag is the only difference from `Decrement`. A symbol without an OwnValue, or an indexed expression that evaluates to itself, gives `PreDecrement::rvalue`, and the call stays unevaluated. A `Throw` or `Abort` raised while the indices or the old value are evaluated is passed on before anything is assigned.

**Data structures.** A temporary copy of the target with its indices evaluated, so that the read and the write address the same element.

**Complexity / limits.** One read, one addition and one assignment; for a list value the addition is linear in its length. Attributes: `HoldFirst`, `Protected`.
