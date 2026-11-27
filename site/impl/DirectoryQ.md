---
source:
  - src/files.c
---
**Algorithm.** `builtin_directoryq` decodes the argument with `file_arg_path` (a `String` or `File["s"]`, `~` expanded) and returns `True` exactly when `stat` succeeds and `S_ISDIR` holds. Any other argument, an empty string, or a missing path gives `False`.

**Data structures.** No state; one temporary path string.

**Complexity / limits.** One `stat` call, which follows symbolic links. It never emits a message and never stays unevaluated (except for a wrong argument count).
