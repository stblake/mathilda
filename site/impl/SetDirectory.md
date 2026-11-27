---
source:
  - src/files.c
---
**Algorithm.** `builtin_setdirectory` resolves the target: with no argument, `$HomeDirectory` (via `home_directory`); otherwise `file_arg_path` of a `String` or `File["s"]` (a leading `~` expanded). It records the old working directory with `cwd_dup`, calls `chdir`, and on success pushes the old directory onto `g_dir_stack` and returns the new working directory from `cwd_expr`.

**Data structures.** `g_dir_stack` is a growable `char**` array (initial capacity 8, doubled on demand) holding the directories left behind, most recent last, reachable until exit.

**Complexity / limits.** One `getcwd` and one `chdir`. A failed `chdir` emits `SetDirectory::cdir` and returns `$Failed` without touching the stack. The result is the canonical path, so a symlinked target comes back resolved.
