---
source:
  - src/files.c
---
**Algorithm.** Not a builtin: a Protected system variable set in `files_init` from `documentsdir_from_env`. On Linux and Unix a non-empty `XDG_DOCUMENTS_DIR` wins. Otherwise `<home>/Documents` is used when `stat` shows it is an existing directory, and the home directory itself when it is not.

**Data structures.** One string OwnValue built with `dir_join` (trailing separators trimmed).

**Complexity / limits.** Computed once at startup, with one `stat` call. Left unset when there is no home directory.
