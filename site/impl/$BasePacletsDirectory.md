---
source: src/files.c
---
**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$BasePacletsDirectory", paclets_of(basedir_from_env()))`.

**How the value is found.** `basedir_from_env` gives the system-wide base directory: the
environment variable `MATHILDA_BASE`, or a fixed name for the platform. `paclets_of` then
appends the component `Paclets` with `dir_join`, which uses the separator of the host system.

**Who reads it.** Nothing in the C sources reads the symbol, and `readwrite_init` does not put
the directory on `$Path`. The startup code that creates the base tree makes `Applications`,
`Autoload` and `Kernel`, not `Paclets`, so the directory need not exist.
