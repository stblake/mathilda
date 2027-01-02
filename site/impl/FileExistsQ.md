---
source: src/files.c
---
**Algorithm.** `builtin_fileexistsq` gets the path from a string or `File["name"]` with
`file_arg_path`, which also replaces a leading `~` by the home directory. It then makes one
`lstat` call and returns `True` when that succeeds. `lstat` looks at the name itself and does
not follow a symbolic link, so a link whose target is gone still counts as existing. The
kind of object is not examined.

**Data structures.** One `struct stat`, whose contents are not used.

**Complexity / limits.** One system call. Any failure gives `False`, including a directory on
the way that may not be searched, so `False` means "not visible to this process". A relative
name is resolved by the operating system against the current directory; `$Path` is not used.
An argument of another type leaves the call unevaluated. `Protected`, not `Listable`.
