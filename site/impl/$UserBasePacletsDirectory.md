---
source: src/files.c
---
**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$UserBasePacletsDirectory", paclets_of(userbasedir_from_env()))`.

**How the value is found.** `userbasedir_from_env` gives the per-user base directory from
`MATHILDA_USERBASE` or the home directory, and `paclets_of` appends `Paclets`. When there is
no home directory `paclets_of` passes the `NULL` through, and `set_dir_variable` leaves the
symbol without a value; it is still marked `Protected`.

**Who reads it.** Nothing in the C sources reads the symbol. The directory is not on `$Path`
and is not created at startup.
