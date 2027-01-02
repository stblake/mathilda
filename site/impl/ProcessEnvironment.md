---
source: src/io/process.c
---
**What it is.** An inert option name. `process_init` registers the default
`ProcessEnvironment -> Inherited` in `Options[RunProcess]`.

**Who reads it.** `builtin_runprocess`, through `read_option`: a rule in the call wins over the
registered default. For `Inherited` the child gets Mathilda's environment. Any other value goes
to `build_env`, which accepts an association or a list of rules between strings. Names may not
be empty or contain `=`. It builds the `name=value` strings that the child process is
started with.

**Effect on the search.** `build_paths` takes the directories to search from the `PATH` of the new
environment when one is given, not from Mathilda's. With no `PATH` in it, only a program name
that contains a `/` can be found. All of this is prepared before the fork.
