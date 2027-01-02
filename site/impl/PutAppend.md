---
source: src/readwrite.c
---
**Algorithm.** `builtin_putappend` calls `put_common`, the function behind `Put`, with the `fopen`
mode `"a"`. The operating system then places every write at the end of the file, and a missing
file is created. The last argument is the destination; each argument before it is wrapped in
`InputForm`, printed with `expr_to_string` and followed by a newline. The parser turns
`expr >>> file` into the same call.

For an open `OutputStream` the text goes to that stream at its present position, exactly as with
`Put`, and the stream stays open.

**Data structures.** One string for each expression, freed after it is written.

**Complexity / limits.** The cost depends on the text added, not on the size of the file. If the
file does not end in a newline, the first expression continues its last line. The result is
`Null`; a file that cannot be opened gives `PutAppend::noopen` and `$Failed`. `Protected`.
