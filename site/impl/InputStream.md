---
source: src/io/streams.c
---
**What it is.** The head of the expression that stands for an open input stream. It is inert:
`streams_init` makes it `Protected`, and it has no builtin and no rules.

**Representation.** `src/io/streams.c` keeps a registry of open streams, each with a name, a
direction, an integer id and its file. The expression handed to the user is
`InputStream[name, id]`, an ordinary function expression with a string and an integer. The
id is the key. When `Read`, `ReadList`, `Skip`, `StreamPosition`, `SetStreamPosition` or
`Close` gets such an expression, `stream_handle` checks the head and reads the id, and
`stream_by_handle` finds the registry entry.

**Limits.** `Close` removes the entry, and every copy of the expression then stands for
nothing; reading from one gives a message and `$Failed`. The expression has no meaning in
another session. Copying it does not copy the position: two copies share one stream.
