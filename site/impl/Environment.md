---
source:
  - src/files.c
---
**Algorithm.** `builtin_environment` requires one string argument (`Environment::string` otherwise, and the call stays unevaluated; `Environment::argx` for a wrong count). An empty name or a name containing `=` returns `$Failed` directly; otherwise `getenv` supplies the value, and `$Failed` is returned when it is not set.

**Data structures.** No state; the result is a fresh copy of the environment string.

**Complexity / limits.** One `getenv` lookup. Rejecting `=` matters: `getenv` on such a name could match a prefix of another variable's `NAME=value` entry.
