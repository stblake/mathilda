---
source: src/core.c
---
**Algorithm.** `system_constants_init` registers `expr_new_integer(CHAR_BIT * sizeof(void*))`, the width in bits of a memory reference pointer in this build. The value is exact and portable C99, and no run-time query is needed.

**Data structures.** One `Protected` integer OwnValue.

**Complexity / limits.** O(1). It is 64 on every current target and 32 only on a 32-bit build. It describes pointers, not Mathilda's machine integers, which are `int64_t` on every build.
