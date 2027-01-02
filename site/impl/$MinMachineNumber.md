---
source: src/core.c
---
**What it is.** A read-only constant with the value `DBL_MIN` from `<float.h>`, the smallest
positive normalised `double`. `system_constants_init` in `src/core.c` passes it to
`register_system_constant`, which stores the OwnValue and sets the `Protected` attribute.

**Policy.** Mathilda regards a machine number as one with a 53-bit significand and a normal
exponent. IEEE subnormal numbers, which lie between zero and `DBL_MIN`, have fewer bits. An
arithmetic result in that range is therefore computed again with MPFR at 53 bits. The
symbol itself is not read by the C code; it only makes the limit available to programs.
