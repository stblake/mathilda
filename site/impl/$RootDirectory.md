---
source: src/files.c
---
**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$RootDirectory", rootdir_string())`.

**How the value is found.** On Unix systems `rootdir_string` returns the constant `"/"`. On
Windows it takes the environment variable `SystemDrive`, or `C:` when that is missing, and
appends a backslash.

**Who reads it.** Nothing in the C sources reads the symbol; `ParentDirectory`, `FileNameJoin`
and the other path functions recognise a root by its form. The value includes the final
separator, unlike the other directory variables.
