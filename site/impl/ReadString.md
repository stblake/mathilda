---
source:
  - src/io/read.c
  - src/io/streams.c
---
**Algorithm.** `builtin_readstring` validates an optional terminator (a string or a list of strings). For a stream handle it reads from the input stream's buffer: `EndOfFile` at the end, otherwise `rs_chunk` copies from the current position up to `rs_find`'s first terminator match (or the end) and advances the position to the terminator, leaving it unread. For a file name it calls `files_slurp_raw` to read the whole file and returns the same slice from position 0, without registering a stream.

**Data structures.** Input streams are the in-memory `Stream` buffers of the registry in `src/io/streams.c` (`buf`, `len`, `pos`). `rs_find` scans for each terminator with `memcmp`, keeping the earliest hit.

**Complexity / limits.** O(bytes scanned × terminators) for the search, O(bytes returned) for the copy. Bytes are returned untouched (CRLF stays `\r\n`, no decoding). A file that cannot be opened emits `OpenRead::noopen` and gives `$Failed`; an empty file gives `EndOfFile`.
