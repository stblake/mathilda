---
source: src/precision.c
---
**Algorithm.** `builtin_set_accuracy` turns the accuracy `n`, digits after the decimal point, into a precision and converts with `numericalize`, the engine behind `N`. For a number `x` the precision is `n + log10(Abs[x])`, rounded up to a whole digit and at least 1; the logarithm comes from `value_log10_abs`, which works for numbers far outside the machine range. In a compound expression each number gets its own conversion at its own magnitude.

- `Infinity` gives the exact value of every approximate number (`internal_exact_value`).
- `MachinePrecision` converts to machine numbers.
- A number too small to have any digit at the requested accuracy becomes an arbitrary-precision zero.

**Complexity / limits.** Results are arbitrary-precision (MPFR) numbers with a fixed number of bits; the accuracy of later results is not tracked. Precision is kept in whole digits, so `Accuracy` of the result can exceed `n` by up to one digit. An accuracy of 0 or less is accepted only while it leaves at least a part of a digit, as for `SetAccuracy[12345.6, -2]`; otherwise the call stays unevaluated. Attributes: `Listable`, `Protected`.
