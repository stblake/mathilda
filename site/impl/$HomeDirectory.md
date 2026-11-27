---
source:
  - src/files.c
---
**Algorithm.** Not a builtin: a Protected system variable. `files_init` calls `home_from_env`, which reads `HOME`, else (Windows) `USERPROFILE`, else `HOMEDRIVE` + `HOMEPATH`, and installs the string as the symbol's OwnValue with `symtab_add_own_value`. With none of these set the symbol is left without a value.

**Data structures.** One string OwnValue. The same environment lookup backs the `~` expansion that `file_arg_path` applies to `String` and `File["s"]` arguments, and `SetDirectory[]` reads the current OwnValue through `home_directory`.

**Complexity / limits.** Computed once at startup, so changing `HOME` later in the session does not move it. No trailing-separator normalisation is applied; the value is exactly what the environment holds.
