---
source: src/cond.c
---
**Algorithm.** `builtin_trueq` takes one argument. The head has no Hold attribute, so the evaluator has already evaluated the argument to its fixed point. The handler compares the result with the interned symbol `True`, which is a comparison of two pointers, and returns `True` or `False`. Everything else gives `False`: a symbol, a number, a list of truth values, or a comparison that could not be decided. No attempt is made to prove the expression with `Simplify` or with the current assumptions. With a number of arguments other than one, `TrueQ::argx` is issued and the call stays unevaluated.

**Data structures.** None.

**Complexity / limits.** O(1) after the evaluation of the argument. Attributes: `Protected`.
