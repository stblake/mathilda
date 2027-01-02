---
source: src/core.c
---
**What it is.** A read-only constant computed at startup by `system_constants_init` in
`src/core.c`. With MPFR the code creates a 53-bit number, sets it to positive zero with
`mpfr_set_zero` and steps up once with `mpfr_nextabove`. That gives the smallest positive
value at MPFR's current minimum exponent. `expr_new_mpfr_move` stores it as an
arbitrary-precision number.

**Without MPFR.** The constant is `DBL_MIN`, the same as `$MinMachineNumber`.

**Attributes.** `register_system_constant` adds the OwnValue and sets `Protected`. The
exponent range is the one MPFR reports, so the value can differ between builds.
