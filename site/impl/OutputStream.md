---
source: src/io/streams.c
---
**What it is.** The head of the expression that stands for an open output stream. It is inert:
`streams_init` makes it `Protected`, and it has no builtin and no rules.

**Representation.** `src/io/streams.c` keeps a registry of open streams, each with a name, a
direction, an integer id and its file. The expression handed to the user is
`OutputStream[name, id]`, with a string and an integer. `stream_handle` recognises the head and
reads the id, and `stream_by_handle` finds the registry entry; `Write`, `WriteString`, `Close`
and, in `src/readwrite.c`, `Put` and `PutAppend` go through these two functions. The ids 1
and 2 are the standard output and the standard error stream.

**Limits.** `Close` removes the entry, and every copy of the expression then stands for
nothing. Writing to one gives a message. The expression has no meaning in another session.
