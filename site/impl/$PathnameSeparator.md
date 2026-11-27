---
source:
  - src/files.c
---
**Algorithm.** Not a builtin: a Protected system variable. `files_init` installs a one-character string built from the compile-time `HOST_SEP` (`'/'`, or `'\\'` on Windows).

**Data structures.** One string OwnValue. `HOST_SEP` is the same constant `FileNameJoin` uses as its default separator.

**Complexity / limits.** Fixed at build time for the host; it does not follow an `OperatingSystem` option.
