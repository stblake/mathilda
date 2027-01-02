---
source: src/files.c
---
**What it is.** A `Protected` variable holding a string. `files_init` sets it once, at
startup, with `set_dir_variable("$AddOnsDirectory", basedir_from_env())`. It is the same
function that fills `$BaseDirectory`, so the two are always equal.

**How the value is found.** `basedir_from_env` returns the environment variable
`MATHILDA_BASE` when it is set and not empty. Otherwise it returns a fixed name for the
platform: `/Library/Mathilda` on macOS, `%PROGRAMDATA%\Mathilda` on Windows
(`C:\ProgramData\Mathilda` when that variable is missing), `/usr/share/Mathilda` elsewhere.

**Who reads it.** No C code reads the symbol. `readwrite_init` calls the same C function to
put the directory and its `Applications` folder on `$Path`. The value is not updated when
the environment changes later, and the variable never checks that the directory exists.
