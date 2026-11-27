---
source:
  - src/files.c
---
**Algorithm.** Not a builtin: a Protected system variable. `files_init` sets it with `set_dir_variable("$PreferencesDirectory", userbasedir_from_env())`, the same helper that computes `$UserBaseDirectory`, so preferences live in the per-user base directory on every platform.

**Data structures.** One string OwnValue, an independent copy of the per-user base path.

**Complexity / limits.** Computed once at startup; follows `MATHILDA_USERBASE`. Left unset without a home directory; the directory need not exist.
