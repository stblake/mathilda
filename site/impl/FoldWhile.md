---
source: src/funcutil.c
---
**Algorithm.** `builtin_foldwhile` calls `foldwhile_core`, which it shares with `FoldWhileList`. It needs exactly four arguments, and the third one must be a list. The loop works on the current value, which is x at the beginning. It evaluates `test[value]` and stops unless the result is the symbol `True`, so an undecided test stops the loop as well. Then it takes the next element, evaluates `f[value, element]`, and continues with the result. It also stops when no element is left. This form returns the value at which the loop stopped.

The test is applied to each value exactly once, and never to the value that is reached with the last element, since there is nothing left to decide.

**Data structures.** Only the current value is kept.

**Complexity / limits.** At most one application of `f` and one of `test` per element. The whole list is an ordinary argument and is evaluated before the loop starts, so an early stop saves the applications of `f` and not the creation of the list. Attributes: `Protected`.
