---
source:
  - src/files.c
---
**Algorithm.** `builtin_filetype` decodes the argument with `file_arg_path` (a `String` or `File["s"]`, `~` expanded) and calls `stat`. A failure gives `None`; otherwise `S_ISDIR` selects `Directory` or `File`. A non-file argument emits `FileType::badfile` and the call stays unevaluated.

**Data structures.** No state; one temporary path string.

**Complexity / limits.** One `stat` call, which follows symbolic links, so a link reports the type of its target and a dangling link reports `None`.
