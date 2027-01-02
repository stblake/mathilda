---
source: src/readwrite.c
---
**Algorithm.** `builtin_get` takes a string or `File["name"]` and calls `readwrite_get`.
`readwrite_resolve` finds the file. A name that ends in a backquote is a context: its
backquotes become `/`, and the endings `.m`, `/init.m` and `/Kernel/init.m` are tried in that
order (each followed by its second package extension), every one in all directories of `$Path`. Any other name
is tried as it stands and then, when it is relative, along `$Path`.

A file that starts with the MX signature goes to `mx_get`. Otherwise
`mathilda_run_file_as` (`src/loadmodule.c`) reads the whole file and alternates between
parsing one statement and evaluating it, so a definition is in force for the statements that
follow. It keeps the last value. While it runs, `$Input` and `$InputFileName` name the file. An
abort, a `Throw` or `Quit[]` ends the reading; after an abort or `Throw` the context state is
put back as it was.

**Data structures.** One buffer for the text and one expression for the last value.

**Complexity / limits.** Linear in the size of the file, apart from the evaluation itself. A
syntax error gives a message and the value `Null`. `Protected`.
