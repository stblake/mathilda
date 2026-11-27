---
source:
  - src/files.c
---
**Algorithm.** Not a builtin: a Protected system variable set in `files_init` by `set_dir_variable("$UserBaseDirectory", userbasedir_from_env())`. `MATHILDA_USERBASE` wins; on Windows `%APPDATA%\Mathilda` comes next; otherwise the home directory from `home_from_env` is joined with `Library/Mathilda` (macOS), `AppData\Roaming\Mathilda` (Windows) or `.Mathilda` (Unix).

**Data structures.** One string OwnValue built with `dir_join`. `$PreferencesDirectory` is built by the same `userbasedir_from_env` call.

**Complexity / limits.** Computed once at startup. It is left unset when there is no home directory, and the directory need not exist.
