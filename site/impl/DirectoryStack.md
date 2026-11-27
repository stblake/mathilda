---
source:
  - src/files.c
---
**Algorithm.** `builtin_directorystack` copies `g_dir_stack` into a `List` of strings in reverse order, so the most recent entry comes first. Arguments are ignored.

**Data structures.** The file-static `g_dir_stack` (`char**` with count `g_dir_count`), pushed by `SetDirectory` and popped by `ResetDirectory`.

**Complexity / limits.** O(depth) to build the list. It is a read-only view; nothing but `SetDirectory` and `ResetDirectory` changes the stack.
