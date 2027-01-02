---
source: src/core.c
---
**Algorithm.** `builtin_increment` calls the shared worker `increment_core` with the step 1, mode `IC_ADD` and `pre = false`. The worker

1. evaluates the indices of the target once (`lvalue_freeze_parts` for `Part`; the arguments of an indexed value `f[i]`), so that the read and the write address the same element;
2. evaluates the target to get the old value; a symbol without an OwnValue, or an indexed expression that evaluates to itself, gives `Increment::rvalue` and stays unevaluated;
3. forms `Plus[old, 1]` and evaluates it, so lists thread and symbolic values simplify;
4. writes the result back by evaluating `Set[target, new]`;
5. returns the old value, because `pre` is false.

A list target `{a, b}++` is treated as `{a, b} = {a, b} + 1`. The same worker serves `Decrement`, `PreIncrement`, `PreDecrement`, `AddTo`, `SubtractFrom`, `TimesBy` and `DivideBy`; they differ in the mode, the step and the `pre` flag.

**Data structures.** A temporary copy of the target with its indices evaluated.

**Complexity / limits.** One read, one addition and one assignment. Attributes: `HoldFirst`, `Protected`.
