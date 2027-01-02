---
source: src/files.c
---
**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$UserAddOnsDirectory", userbasedir_from_env())`. `$UserBaseDirectory` and
`$PreferencesDirectory` are filled by the same function, so the three are equal.

**How the value is found.** `userbasedir_from_env` returns `MATHILDA_USERBASE` when it is set
and not empty. Otherwise it builds a name from the home directory (`home_from_env`):
`Library/Mathilda` on macOS and `.Mathilda` on other Unix systems. On Windows it uses
`%APPDATA%\Mathilda`, or `AppData\Roaming\Mathilda` under the home directory. When no home
directory is known the result is `NULL` and the variable is left without a value.

**Who reads it.** No C code reads the symbol. `readwrite_init` calls
`mathilda_user_base_directory`, a wrapper of the same function, to place the directory and
its `Applications` folder on `$Path` before the system-wide ones.
