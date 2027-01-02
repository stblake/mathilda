---
source: src/core.c
---
**What it is.** A read-only constant computed at startup by `system_constants_init` in
`src/core.c`. With MPFR the code creates a 53-bit number, sets it to positive infinity with
`mpfr_set_inf` and steps down once with `mpfr_nextbelow`. The result is the largest finite
value at MPFR's current maximum exponent. It is stored with `expr_new_mpfr_move` as an
arbitrary-precision number.

**Without MPFR.** There is no wider type, so the constant is `DBL_MAX`, the same as
`$MaxMachineNumber`.

**Attributes.** `register_system_constant` adds the OwnValue and sets `Protected`. Because
the exponent range is read from MPFR, the value can differ between builds.
