---
source: src/core.c
---
**Algorithm.** `system_constants_init` registers `$System` as the string `MTH_SYSTEM_STRING` through `register_system_constant`. That macro is chosen at compile time by a preprocessor ladder near the top of `src/core.c`, which tests `__APPLE__`, `_WIN32`/`_WIN64`, `__linux__` and the architecture macros (`__aarch64__`, `__x86_64__`, …). It gives strings such as `"Mac OS X ARM (64-bit)"` or `"Linux x86 (64-bit)"`. So the value describes the platform the binary was **compiled** for, which is the platform that binary compatibility depends on.

**Data structures.** One `Protected` OwnValue holding a string literal.

**Complexity / limits.** Free at run time, because nothing is probed. A build for a platform outside the ladder gets the generic fallback string for its OS branch.
