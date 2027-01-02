---
source: src/files.c
---
**Algorithm.** `builtin_fileextension` takes the name from a string or `File["name"]`
(`file_arg_name`) and never touches the file system. `filename_component` returns the text
after the last `/`, so dots in directory names play no part. `extension_offset` scans that
component backwards for a `.` that is neither its first nor its last character and returns
the position after it, or the length of the component when there is no such dot. The result
is the text from that position on: the extension without its dot, or `""`.

**Data structures.** None beyond the returned string.

**Complexity / limits.** Linear in the length of the name. The separator is `/` only.
`FileBaseName` uses the same two helpers, so the two functions always split a name at the same
dot. An argument of another type leaves the call unevaluated. `Protected`, not `Listable`.
