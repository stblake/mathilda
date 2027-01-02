---
source: src/files.c
---
**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$InitialDirectory", cwd_dup())`.

**How the value is found.** `cwd_dup` asks the operating system for the current working
directory of the process, so the name is absolute. `files_init` runs inside `core_init`, before
any user code, a script or `init.m` can call `SetDirectory`. If the system cannot report a
working directory the variable is left without a value.

**Who reads it.** Nothing in the C sources reads the symbol. `SetDirectory` and
`ResetDirectory` keep their own stack (`DirectoryStack[]`) and never touch it.
