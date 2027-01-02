---
source: src/core.c
---
**Algorithm.** `builtin_inexactnumberq` calls `core_is_inexact_number` on its evaluated
argument:

- a machine real gives `True`;
- an MPFR real gives `True`;
- `Complex[re, im]` gives `True` if it is a genuine number (`core_is_number_node`) and at
  least one of the parts is inexact;
- anything else gives `False`.

The objects `Overflow[]` and `Underflow[]`, which stand for approximate results outside the
number range, are also accepted (`numeric_is_range_surrogate`).

**Complexity / limits.** Constant time: only the two parts of a complex number are visited,
and a symbolic expression is rejected at its head. A call without exactly one argument stays
unevaluated. Attribute: `Protected`.
