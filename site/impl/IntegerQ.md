---
source: src/core.c
---
**Algorithm.** `builtin_integerq` returns `True` exactly when `expr_is_integer_like` accepts
the evaluated argument: the node is a 64-bit integer (`EXPR_INTEGER`) or a GMP integer
(`EXPR_BIGINT`). Everything else returns `False`, including approximate numbers with an
integral value and symbolic expressions that happen to equal an integer but have not been
simplified to one.

**Complexity / limits.** Constant time: one comparison of a type tag, independent of the size
of the integer. Assumptions are not consulted; `Element[n, Integers]` is the function that
uses them. A call with another number of arguments stays unevaluated. Attribute: `Protected`.
