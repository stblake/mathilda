---
source:
  - src/files.c
---
**Algorithm.** `builtin_directoryname` reads an optional trailing `OperatingSystem -> "Windows" | "Unix" | "MacOSX"` rule to decide whether a backslash also separates, then copies the name while collapsing runs of separators. Each of the `n` steps (default 1) drops trailing separators and then the final component, keeping the separator before it.

**Data structures.** One `malloc`'d copy of the name, edited in place by moving a length index; no filesystem access.

**Complexity / limits.** O(length of the name × n). Purely textual: the path need not exist, and `..` is not interpreted. A non-string first argument emits `DirectoryName::string`, a bad level `DirectoryName::intpm`.
