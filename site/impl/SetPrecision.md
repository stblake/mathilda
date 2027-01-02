---
source: src/precision.c
---
**Algorithm.** `builtin_set_precision` reads the second argument with `parse_prec_arg` into a `NumericSpec` and converts the first with `numericalize`, the engine behind `N`. A positive number of digits gives arbitrary-precision (MPFR) numbers of the matching bit width; `MachinePrecision` gives machine numbers; `Infinity` replaces each approximate number by its exact rational value (`internal_exact_value`). A machine number is extended with its own binary digits, so `SetPrecision[0.1, 30]` shows the difference between the machine number and 1/10.

**Complexity / limits.** The requested precision is kept between `$MinPrecision` and `$MaxPrecision`. Zero or a negative number gives `SetPrecision::precbd` and the call stays unevaluated. Precision is a fixed width: it does not shrink as errors accumulate. Attributes: `Listable`, `Protected`.
