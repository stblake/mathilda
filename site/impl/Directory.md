---
source:
  - src/files.c
---
**Algorithm.** `builtin_directory` takes no arguments (`Directory::argx` otherwise) and returns `cwd_expr()`, which calls `cwd_dup`: `getcwd` into a buffer that starts at 256 bytes and doubles until the path fits (POSIX leaves `getcwd(NULL, 0)` unspecified, so it is not used).

**Data structures.** No state of its own. The directory stack that `SetDirectory` and `ResetDirectory` maintain is the file-static `g_dir_stack` in the same file.

**Complexity / limits.** One `getcwd` call. `$Failed` is returned if the working directory cannot be read.
