---
source: src/files.c
---
**Algorithm.** `builtin_fileprint` gets the path with `file_arg_path` (a string or `File["name"]`,
a leading `~` expanded) and reads the whole file into one buffer with `fileprint_slurp`. A file
that cannot be opened gives `FilePrint::noopen` and `$Failed`. `fileprint_split_lines` records
the start and length of each line. `fileprint_decode_selector` turns the second argument into
a start, an end and a step: `n` is the first `n` lines, `-n` the last `n`, and a `Span` a range,
in which negative positions count from the end and `All` means the natural end point.
`fileprint_emit` then writes the chosen lines with `fwrite`.

**Data structures.** The file buffer and an array of `LineSpan {start, len}`; no line is copied.

**Complexity / limits.** Linear in the size of the file, all of which is read even to print one
line. Bytes pass through unchanged, including zero bytes and text that is not UTF-8. A newline
is added when the last line printed has none. A selector of another type, or a zero step,
leaves the call unevaluated. `Protected`.
