---
source: src/io/process.c
---
**Algorithm.** `builtin_run` prints each argument in `OutputForm`, joins the texts with single spaces
(`join_outputform`) and gives the line to the C library function `system`, which starts the
system's shell and waits for it. The integer that `system` returns is the value, not decoded. On
Unix it is the wait status: the exit code is in the bits above the lowest eight, so exit code 1
reads as 256, and a command killed by a signal shows the number of the signal.

Before the call the output of Mathilda is flushed, so that the order on the terminal is right, and
the status line is switched off while the command runs. When Mathilda's own input is a private
channel, as in a notebook, the command gets an empty standard input instead. A command ended by
Ctrl-C also interrupts the evaluation.

**Data structures.** One string for the command line.

**Complexity / limits.** Blocks until the command ends; there is no deadline inside the wait. With no
argument the call stays unevaluated. Output is not captured. `Protected`.
