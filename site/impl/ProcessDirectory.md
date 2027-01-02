---
source: src/io/process.c
---
**What it is.** An inert option name. `process_init` registers the default
`ProcessDirectory -> Inherited` in `Options[RunProcess]`.

**Who reads it.** `builtin_runprocess`, through `read_option`: a rule in the call wins, and
otherwise the registered default is used. `Inherited` leaves the directory alone. Any other value
goes to `file_arg_path`, which accepts a string or `File["dir"]` and expands a leading `~`; a value
of another type gives `RunProcess::nodir` and `$Failed`.

**What it does.** The child process changes to the directory after the fork and before it starts
the program, so the parent is not affected. If the change fails, the child reports the stage and
the error through a pipe, and the parent gives `RunProcess::nodir`. Since the program is looked
up after the change, a relative program name is relative to the new directory.
