---
source: src/core.c
---
**Algorithm.** `builtin_rationalq` returns `True` in two cases. Either the evaluated argument
is an integer of any size (`expr_is_integer_like`), or it has the head `Rational` with two
arguments that are both integers. The second check excludes expressions such as
`Rational[x, y]`, which stay unevaluated and are not numbers. Every other argument, including
machine and MPFR reals, gives `False`.

**Representation.** Rational numbers are kept in lowest terms with a positive denominator, and
a denominator of 1 collapses to an integer, so no reduction is needed here.

**Complexity / limits.** Constant time. A call without exactly one argument stays unevaluated.
Attribute: `Protected`.
