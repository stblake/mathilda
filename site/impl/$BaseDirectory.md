---
source:
  - src/files.c
---
**Algorithm.** Not a builtin: a Protected system variable. `files_init` passes `basedir_from_env()` to `set_dir_variable`. `MATHILDA_BASE` wins when set; otherwise the value is `/Library/Mathilda` on macOS, `%PROGRAMDATA%\Mathilda` on Windows (`C:\ProgramData` when unset), and `/usr/share/Mathilda` elsewhere.

**Data structures.** One string OwnValue. `dir_join` builds the path with the host separator and trims trailing separators.

**Complexity / limits.** Computed once at startup. The directory is a convention: it need not exist.
