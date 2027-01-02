---
source: src/core.c
---
**What it is.** A read-only constant set by `system_constants_init` in `src/core.c` through
`register_system_constant`, which stores it as an OwnValue and sets `Protected`. The value
is `NUMERIC_MACHINE_PRECISION_DIGITS`, defined in `src/numeric.h` as `DBL_MANT_DIG` (53
bits) times `log10(2)`.

**Use.** The same macro is used by the C code that compares a requested number of digits
with machine precision, for example in `src/find_fit.c` and `src/random.c`. The user-level
symbol is not read back by that code: it only gives programs the value. The separate symbol
`MachinePrecision` is the one that `N`, `Precision` and the `WorkingPrecision` option
recognise.
