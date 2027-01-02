---
source: src/numeric.c
---
**Algorithm.** `MachinePrecision` is an exact numeric constant. `N` gives it the value `53 Log10[2] = 15.9546`, from the constant table in `numeric.c`. Used as a precision argument, `parse_precision_arg` recognises the symbol before any value is taken and selects the machine path. That path works with doubles and calls the compiled kernels. A numeric precision selects arbitrary-precision numbers with the matching number of bits.

`Precision` returns the symbol for every machine real, and for an expression that contains one. The numerical functions have it as the default of `WorkingPrecision`.

**Data structures.** One interned symbol and one row in the constant table. A machine number is an IEEE double with 53 significant bits.

**Complexity / limits.** Constant time. Machine arithmetic has a limited range; results beyond it are kept as extended numbers with the same 53 bits. Attributes: `Constant`, `Protected`.
