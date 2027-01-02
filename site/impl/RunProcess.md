---
source: src/io/process.c
---
**Algorithm.** `builtin_runprocess` checks the command, the property and the options, and builds
everything the program needs before it forks: the arguments (in `OutputForm`), the environment
(`build_env`) and the list of files to try, one for each directory of `PATH` (`build_paths`).
`spec_run` then makes three pipes, forks, and the child starts the program directly, with no
shell in between. A fourth pipe carries an error back when the directory cannot be entered or the
program cannot be started. This is how "not found" (`RunProcess::pnfd`) is told apart from a
program that ran and failed.

`pump` feeds the input and reads both outputs in one `poll` loop, so large data on any of the three
cannot block the others. The loop wakes every 50 ms to look for an interrupt or the deadline
of `TimeConstrained`; either one kills the child.

**Data structures.** A `Spec` with the prepared strings, and one growing byte buffer for each output.

**Complexity / limits.** The outputs are held in memory and returned when the program has ended. A
program killed by a signal has the exit code 128 plus its number. On Windows the function gives
`RunProcess::nosup` and `$Failed`. Options `ProcessDirectory` and `ProcessEnvironment`, both
`Inherited` by default. `Protected`.
