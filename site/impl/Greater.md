---
source: src/comparisons.c
---
**Algorithm.** `builtin_greater` calls `evaluate_inequality` with the accepted sign +1. Each neighbouring pair of arguments is ordered on its own by `compare_numeric_ex`, which chooses the method by the kind of the operands:

- integers and rationals: exactly, in machine integers or GMP;
- the real infinities: by sign;
- two inexact numbers, or an exact and an inexact one: with a relative tolerance, 2^-46 at machine precision, so that a difference in the last bits counts as equality;
- exact constants such as `E^Pi`: from their machine values if these are clearly apart (2^-40 relative and no sum that could cancel), otherwise at increasing MPFR precision. If even that cannot separate them, an exact zero test (`numeric_pair_zero_test`) may prove equality.

One pair that is certainly not greater makes the whole chain `False`, even next to symbolic pairs. Pairs that certainly hold are dropped from a chain that remains. If nothing is decided the call stays unevaluated.

**Data structures.** One verdict per pair, on the stack for up to 16 pairs.

**Complexity / limits.** Linear in the number of arguments. The head is not `Listable`. `Compile` lowers the two-argument form. Attributes: `Protected`.
