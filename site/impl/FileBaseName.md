---
source: src/files.c
---
**Algorithm.** `builtin_filebasename` takes the name from a string or `File["name"]`
(`file_arg_name`) and never touches the file system. `filename_component` returns the text
after the last `/`. `extension_offset` then walks back from the end of that component to the
last `.`. The dot separates an extension only when it is neither the first nor the last
character, so `.bashrc` and `notes.` have none. The result is the component up to, but not
including, that dot, or the whole component when there is no extension.

**Data structures.** One buffer of the length of the base name, copied into the returned string.

**Complexity / limits.** Linear in the length of the name. The separator is `/` only. A
leading `~` is not expanded, since only the text matters. An argument of another type leaves
the call unevaluated. `Protected`, not `Listable`.
