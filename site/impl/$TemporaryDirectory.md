---
source:
  - src/files.c
---
**Algorithm.** Not a builtin: a Protected system variable set in `files_init` from `tempdir_from_env`. That helper takes the first non-empty of `TMPDIR`, `TEMP` and `TMP`, falls back to `/tmp` (`C:\Windows\Temp` on Windows), and drops any trailing separators.

**Data structures.** One string OwnValue, installed with `symtab_add_own_value`. Stripping the trailing separator means `FileNameJoin[{$TemporaryDirectory, "f"}]` never doubles it.

**Complexity / limits.** Computed once at startup. The directory is not created or checked; it is whatever the environment names.
