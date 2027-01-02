---
source: src/core.c
---
**Algorithm.** `builtin_identity` returns a reference to its single argument, which the evaluator has already
evaluated. With zero or several arguments it returns nothing, and the call stays unevaluated.

**Special treatment.** Other functions recognise the symbol `Identity`. `composition_simplify` in `src/core.c` removes it
from `Composition` and `RightComposition` and returns it for an empty composition.
`builtin_inverse_function` gives `Identity` as its own inverse.

**Complexity / limits.** Constant time; the argument is shared by reference count and not copied. The function is not
`Listable` and has no hold attribute. Attribute: `Protected`.
