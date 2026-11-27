---
source:
  - src/files.c
---
**Algorithm.** `builtin_resetdirectory` pops the last entry of `g_dir_stack`, calls `chdir` on it, frees it, and returns the working directory from `cwd_expr`. On an empty stack it emits `ResetDirectory::dtop` and returns the current directory unchanged.

**Data structures.** The file-static `g_dir_stack` (`char**`, most recent last) shared with `SetDirectory` and `DirectoryStack`.

**Complexity / limits.** O(1) plus one `chdir`. If the popped directory no longer exists, `ResetDirectory::cdir` is emitted and the entry is still popped.
