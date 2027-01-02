---
source: src/core.c
---
**What it is.** A read-only constant. `system_constants_init` in `src/core.c` passes the
name and `expr_new_real(DBL_EPSILON)` to `register_system_constant`, which stores the value
as an OwnValue and sets the `Protected` attribute. `DBL_EPSILON` comes from `<float.h>`, so
the number is the one of the `double` type that Mathilda was compiled with.

**Use.** Evaluating the symbol is an ordinary OwnValue lookup; there is no builtin function
behind it. The C numeric code uses `DBL_EPSILON` directly rather than reading the symbol, so
the constant is for user programs only. An assignment to it is refused with `Set::wrsym`,
because the symbol is protected.
