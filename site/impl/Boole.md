---
source: src/boolean.c
---
**Algorithm.** `builtin_boole` takes one argument and looks at the symbol it has evaluated to: the interned symbol `True` gives the integer 1, `False` gives 0. Any other expression gives `NULL`, so the call stays unevaluated and can be decided later, when a replacement or an assignment settles the condition. The head is `Listable`, so the evaluator threads it over lists before the handler runs. A visible Boolean `NDArray` is an atom and is not threaded; the handler maps its buffer directly to an int64 array of ones and zeros.

`Integrate` and `Sum` recognise `Boole` factors on their own; that code is not part of this function.

**Data structures.** None for a scalar. An array result is one new buffer of the same shape.

**Complexity / limits.** O(1) for a scalar and linear for an array. Attributes: `Listable`, `Protected`.
