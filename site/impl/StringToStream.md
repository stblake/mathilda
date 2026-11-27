---
source:
  - src/io/streams.c
---
**Algorithm.** `builtin_stringtostream` copies the string into a fresh `malloc`'d buffer, takes a registry slot with `alloc_slot`, and fills it as an input stream named `"String"` with position 0 and the next id from `g_next_id`. It returns the handle `InputStream["String", id]` from `stream_make_object`. A non-string argument emits `StringToStream::string` and returns `$Failed`.

**Data structures.** The stream is an ordinary `Stream` registry entry. Input streams are in-memory buffers whether they came from a file or a string, so every reader works on it unchanged. Entries are freed by `Close`, or by the `streams_shutdown` atexit hook.

**Complexity / limits.** O(length) to copy the string; reads then cost the same as on a file stream. Each call allocates a new id, so the handle's second element changes from call to call.
