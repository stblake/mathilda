---
source: src/io/streams.c
---
**What it is.** An inert, `Protected` head with no builtin and no rules. `streams_init` sets the
attribute; the docstring is in `src/info.c`. `File["name"]` is an ordinary function
expression with one string argument and evaluates to itself.

**Who reads it.** Each group of file functions unwraps it with its own small helper, which
accepts a string or a one-argument `File` of a string:

- `stream_filename_arg` in `src/io/streams.c`, for the stream and reading functions;
- `file_arg_path` and `file_arg_name` in `src/files.c`, for `FileExistsQ`, `FileSize`,
  `FileBaseName` and the other functions on names. `file_arg_path` also expands a leading `~`;
- `rw_file_arg` in `src/readwrite.c`, for `Get`, `Put` and `PutAppend`;
- `program_name` in `src/io/process.c`, for the program of `RunProcess`;
- similar helpers for `Import`, `Export` and `DumpSave`.

**Limits.** Any other form, such as `File[x]` with a symbol or `File["a", "b"]`, is not
unwrapped, and the calling function treats it as an invalid file name.
