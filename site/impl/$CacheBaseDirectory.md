---
source: src/files.c
---
**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$CacheBaseDirectory", cachedir_from_env())`.

**How the value is found.** `cachedir_from_env` takes the first of these that exists:
`MATHILDA_CACHE`, used as it stands; on Windows `LOCALAPPDATA` with `Mathilda` appended; on
Unix systems other than macOS `XDG_CACHE_HOME` with `Mathilda` appended; and last a folder
under the home directory, `Library/Caches/Mathilda` on macOS, `AppData\Local\Mathilda` on
Windows, `.cache/Mathilda` elsewhere. Without a home directory the variable has no value.

**Who reads it.** Nothing in the C sources reads the symbol. It is a name for user code to
build paths from, and the directory is not created at startup.
