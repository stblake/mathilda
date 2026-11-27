---
source:
  - src/core.c
  - src/numeric.c
  - src/plus.c
  - src/times.c
---
**Algorithm.** `Overflow[]` is a symbolic result, not a builtin with an evaluator. `Overflow` is `Protected` (`src/attr.c`) and has its docstring set in `system_constants_init` (`src/core.c`). It is produced where a magnitude passes even MPFR's exponent range:

- An MPFR result overflows.
- The evaluator's last-resort net `numeric_sanitize_nonfinite` (`src/numeric.c`) meets a machine `+Inf` that no head promoted. The net (`nonfinite_construct`) rewrites `+Inf` to `Overflow[]`, `-Inf` to `Times[-1, Overflow[]]` and NaN to `Indeterminate`. It issues `General::ovfl` through `mth_message_gated`, so `Quiet` silences it and `Check` sees it, while an internal numeric probe stays silent.

A machine result that only overflows a double is not `Overflow[]`. Each head's machine-real path promotes it to an extended-exponent number instead (`Exp[800.]` is `2.72637*10^347`, not a machine number).

**Data structures.** A zero-argument call `Overflow[]`. `Plus` and `Times` absorb it (`is_overflow` in `src/plus.c` and `src/times.c`), so `Overflow[] + 1`, `2 Overflow[]` and `-Overflow[]` all evaluate to `Overflow[]`. The `Underflow[]` rules in `src/numeric.c` pair the two: `1/Overflow[]` is `Underflow[]`, and `Overflow[] Underflow[]` is `Indeterminate`.

**Complexity / limits.** `Overflow[]` carries no magnitude, sign or precision. Comparisons with it stay unevaluated, and `N` leaves it unchanged. A negative overflow cannot be told apart from a positive one: the `-1` that `nonfinite_construct` attaches is absorbed by `Times`, so `-Exp[10.^25]` and `Sinh[-10.^25]` both print `Overflow[]`.
