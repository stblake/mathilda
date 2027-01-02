---
source: src/core.c
---
**What it is.** A read-only constant with the value `DBL_MAX` from `<float.h>`, stored as a
machine real. `system_constants_init` in `src/core.c` registers it with
`register_system_constant`, which adds the OwnValue and sets the `Protected` attribute.

**Use.** Nothing in the C code reads the symbol. Overflow is detected in the arithmetic
itself: when a machine operation leaves the range of a `double`, the result is recomputed
with MPFR at 53 bits, so it keeps machine precision and gains a wider exponent. In a build
without MPFR there is no wider type, and `$MaxNumber` then equals this constant.
