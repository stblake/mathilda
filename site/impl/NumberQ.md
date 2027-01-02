---
source: src/core.c
---
**Algorithm.** `builtin_numberq` inspects the type of its evaluated argument. The node types
`EXPR_INTEGER`, `EXPR_BIGINT`, `EXPR_REAL` and `EXPR_MPFR` give `True`. A node with the head
`Rational` or `Complex` gives `True` only if `core_is_number_node` confirms that it is a
number: a rational of two integers, or a complex number with two explicit real parts. An
unevaluated `Complex[x, 1]` therefore gives `False`. Everything else gives `False`.

**Relation to NumericQ.** `NumericQ` uses a recursive test, `is_numeric_quantity`, which also
accepts constants and calls of functions with the `NumericFunction` attribute.

**Complexity / limits.** Constant time. A call without exactly one argument stays unevaluated.
Attribute: `Protected`.
