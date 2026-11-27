---
source: src/core.c
---
**Algorithm.** Registered beside `$System` in `system_constants_init` as the string `MTH_SYSTEM_ID`. The same compile-time preprocessor ladder in `src/core.c` that picks `MTH_SYSTEM_STRING` also picks this value (`"MacOSX-ARM64"`, `"MacOSX-x86-64"`, `"Linux-x86-64"`, `"Windows-x86-64"`, …). It uses only letters, digits and dashes, so it can name a directory.

**Data structures.** One `Protected` OwnValue holding a string literal.

**Complexity / limits.** O(1), with no run-time detection. It identifies the build target: two machines whose binaries share a `$SystemID` are binary compatible.
