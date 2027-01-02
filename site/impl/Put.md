---
source: src/readwrite.c
---
**Algorithm.** `builtin_put` and `builtin_putappend` share `put_common`; they differ in the mode
given to `fopen`, `"w"` or `"a"`. The last argument is the destination, a string or
`File["name"]`. Every argument before it is wrapped in `InputForm`, printed with
`expr_to_string`, and written with a newline. With no other argument the loop does nothing and an
empty file is left. The parser turns `expr >> file` into the same call.

When the destination is an `OutputStream`, `stream_by_handle` finds the open file. The text is
written there and flushed, and the stream stays open. In that case `Put` and `PutAppend` do
the same.

**Data structures.** One string for each expression, freed after it is written.

**Complexity / limits.** Linear in the size of the output. The result is `Null`. A file that cannot
be opened gives `Put::noopen`, a closed stream `Put::openx`, both with the value `$Failed`. The
file is written in place, so an interruption can leave part of it. `Protected`.
