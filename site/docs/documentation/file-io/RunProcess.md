# RunProcess

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RunProcess["prog"]`**

runs the external program prog, waits for it, and gives \<|"ExitCode" -\> n, "StandardOutput" -\> "...", "StandardError" -\> "..."|\>.

**`RunProcess[{"prog", arg1, arg2, ...}]`**

passes command-line arguments.

**`RunProcess[cmd, "prop"]`**

gives only "ExitCode", "StandardOutput" or "StandardError"; All gives the association.

**`RunProcess[cmd, prop, input]`**

feeds input to the program's standard input.

<details>
<summary>Notes</summary>

The program is started directly, not through a shell, so \*, ~, | and \> have no special meaning. One that cannot be found gives RunProcess::pnfd and $Failed. Options: ProcessDirectory -\> Inherited (working directory), ProcessEnvironment -\> Inherited (an association that replaces the environment, PATH included).

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Everything about the run

```mathematica
In[1]:= RunProcess[{"echo", "hello"}]
Out[1]= <|"ExitCode" -> 0, "StandardOutput" -> "hello\n", "StandardError" -> ""|>
```

One property

```mathematica
In[2]:= RunProcess[{"sh", "-c", "exit 3"}, "ExitCode"]
Out[2]= 3
```

The third argument is the standard input

```mathematica
In[3]:= RunProcess[{"tr", "a-z", "A-Z"}, "StandardOutput", "shout"]
Out[3]= "SHOUT"
```

Choose the working directory

```mathematica
In[4]:= RunProcess["pwd", "StandardOutput", ProcessDirectory -> "/"]
Out[4]= "/\n"
```

And the environment

```mathematica
In[5]:= RunProcess[{"/bin/sh", "-c", "echo $GREETING"}, "StandardOutput", ProcessEnvironment -> <|"GREETING" -> "hi"|>]
Out[5]= "hi\n"
```

There is no shell, so nothing is expanded

```mathematica
In[6]:= RunProcess[{"echo", "*", "~"}, "StandardOutput"]
Out[6]= "* ~\n"
```

The program is killed at the deadline

```mathematica
In[7]:= TimeConstrained[RunProcess[{"sleep", "10"}], 1/10]
Out[7]= $Aborted
```

## Algorithm

process.c -- Run and RunProcess (see process.h).

Run is ISO C system(): the command shares Mathilda's terminal, and the value is the status system() returns, undecoded (256 for exit code 1 on a POSIX host), as in the reference.

RunProcess (POSIX) is fork + execve with three pipes and a poll() loop that feeds the child's input and drains both of its outputs at once, so no amount

```text
of data on any of the three can deadlock.  Points worth knowing:

  - Everything the child needs (argv, environment, the PATH candidates) is
    built before the fork: Mathilda has threads, so between fork and execve
    only async-signal-safe calls are allowed.
  - A failed chdir / execve reports its stage and errno through a fourth,
    close-on-exec pipe, which is how "no such program" is told apart from a
    program that ran and exited with 127.
  - The loop wakes every POLL_MS to look at Ctrl-C and at the TimeConstrained
    deadline; either one kills the child, and the evaluator's next poll raises
    the abort.  An AbortProtect defers both, as everywhere.
  - tc_async_defer_push/pop keep TimeConstrained's SIGPROF backstop from
    jumping out of the loop, which would leak the child and the descriptors.
```

Native Windows has no fork: RunProcess::nosup and $Failed there.

## Implementation notes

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

- `Protected`. The reference also has `ReadProtected`, which no Mathilda builtin carries.
- The program is started directly, **not through a shell**: `*`, `~`, `|`, `>` and
  `$VAR` are ordinary characters, and arguments need no quoting. For shell syntax
  run the shell itself: `RunProcess[{"sh", "-c", "ls *.m | wc -l"}]`.
- Arguments go in the list. `RunProcess["echo hi"]` looks for a program called
  `echo hi`, emits `RunProcess::pnfds` and gives `$Failed`.
- `ProcessEnvironment` replaces the environment outright, `PATH` included, and the
  program is searched on the new `PATH`. Give a full path, or a `"PATH"` entry.
- A program killed by signal `n` has exit code `128 + n`.
- Output is returned as is, final newline included; `StringTrim` removes it.
- Failures give `$Failed` and a message: `RunProcess::pnfd` (no such program, or
  not executable), `RunProcess::nodir` (no such directory), `RunProcess::invldenv`
  (bad environment), `RunProcess::invsys1` (the first list element is not a name).
  A program that runs and fails is not a failure: look at `"ExitCode"`.
- `TimeConstrained` and Ctrl-C kill the program. Processes that it started itself
  are not tracked.
- Not available on Windows: `RunProcess::nosup` and `$Failed`.
- **Differences from the reference** (Wolfram 16.0). Without `input`, the program
  reads an empty standard input; there the input stays open, and
  `RunProcess["cat"]` never returns. An unknown property name leaves the call
  unevaluated (after the same `optvp` message) instead of giving `Null`, and an
  unknown option does too. Output is read as UTF-8, not as Latin-1.

**Attributes:** `Protected`.

## References

**See also:** [All](../../expression-information/All/), [ProcessDirectory](../../file-io/ProcessDirectory/), [ProcessEnvironment](../../file-io/ProcessEnvironment/), [Protected](../../expression-information/Protected/), [ReadProtected](../../expression-information/ReadProtected/), [$Failed](../../control-flow/$Failed/), [StringTrim](../../string-operations/StringTrim/), [TimeConstrained](../../time-and-date/TimeConstrained/)

- Source: [`src/io/process.c`](https://github.com/stblake/mathilda/blob/main/src/io/process.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_lean_verify.c`](https://github.com/stblake/mathilda/blob/main/tests/test_lean_verify.c)
- Tests: [`tests/test_process.c`](https://github.com/stblake/mathilda/blob/main/tests/test_process.c)

## Notes & additional examples

### Notes

- Put arguments in the list: `RunProcess["echo hi"]` looks for a program named `echo hi`.
- `ProcessEnvironment` replaces the whole environment, `PATH` included; give the program's full path with it.
- A program that cannot be started gives `$Failed` and a message; one that runs and fails has a nonzero `"ExitCode"`.
- Not available on Windows.
- Attributes: `Protected`.
