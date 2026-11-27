---
source:
  - src/files.c
---
**Algorithm.** `builtin_deletefile` first validates every argument with `file_arg_path` (a non-file argument emits `DeleteFile::badfile` and leaves the call unevaluated), then calls `delete_one` on each path. `delete_one` uses `lstat` to reject a missing path (`DeleteFile::fdnfnd`) or a directory (`DeleteFile::fdir`), then `remove`; a failed `remove` emits `DeleteFile::nffil`.

**Data structures.** No state. A list is handled in two passes over its elements: validate all, then delete each. A failure does not stop the rest of the list.

**Complexity / limits.** One `lstat` and one `remove` per file. Directories are never deleted. Because `lstat` is used, a symbolic link is removed rather than its target.
