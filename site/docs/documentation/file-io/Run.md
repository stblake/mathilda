# Run

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Run["command"]`**

runs command in the operating system's shell and returns its exit status, 0 for success.

**`Run[e1, e2, ...]`**

runs the OutputForm of the ei, separated by spaces.

<details>
<summary>Notes</summary>

The command shares Mathilda's terminal: its output is displayed, not returned. The status is the one the system reports, so exit code n is 256 n on Unix and n on Windows. Use RunProcess to capture output or to pass arguments without a shell.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

0 means success

```mathematica
In[1]:= Run["exit 0"]
Out[1]= 0
```

The raw status: 256 times the exit code on Unix

```mathematica
In[2]:= Run["exit 1"]
Out[2]= 256
```

Recover the exit code

```mathematica
In[3]:= Quotient[Run["exit 3"], 256]
Out[3]= 3
```

Shell syntax works

```mathematica
In[4]:= Run["test -d /tmp && test -r /tmp"]
Out[4]= 0
```

Send the output to a file to read it

```mathematica
In[5]:= Run["echo hello > /tmp/mathilda_run.txt"]; ReadString["/tmp/mathilda_run.txt"]
Out[5]= "hello\n"
```

Several arguments are joined with spaces

```mathematica
In[6]:= Run["echo", 1/2, x^2, ">> /tmp/mathilda_run.txt"]; ReadList["/tmp/mathilda_run.txt", String]
Out[6]= {"hello", "1/2 x^2"}
```

Use the status as a test

```mathematica
In[7]:= If[Run["test -e /tmp/mathilda_run_missing"] === 0, "found", "missing"]
Out[7]= "missing"
```

Build a command from values

```mathematica
In[8]:= n = 3; Run["test " <> ToString[n] <> " -gt 2"]
Out[8]= 0
```

The function to use when the output is wanted

```mathematica
In[9]:= RunProcess[{"echo", "hello"}, "StandardOutput"]
Out[9]= "hello\n"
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

- `Protected`.
- The command shares Mathilda's terminal: what it prints is displayed, not
  returned, and it can read from the terminal. Use `RunProcess` to capture output.
- The status is the one the system call reports, as in the reference. On Linux
  and macOS exit code `n` is `256 n`, so `Run["exit 1"]` is `256`; a command that
  the shell cannot find is `32512` (`256*127`); a shell killed by signal `n`
  gives `n`. On Windows it is the exit code itself.
- Shell syntax works: pipes, redirection, `*`, `$VAR`. Text pasted into a command
  is therefore interpreted too; pass untrusted text to `RunProcess` as an argument.
- Under a front end (the pipe protocol) the command reads an empty standard input.
- `Run` waits for the command. `TimeConstrained` does not interrupt it (nor does
  it in the reference); it does interrupt `RunProcess`.
- No argument at all emits `Run::argm`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [RunProcess](../../file-io/RunProcess/), [TimeConstrained](../../time-and-date/TimeConstrained/)

- Source: [`src/io/process.c`](https://github.com/stblake/mathilda/blob/main/src/io/process.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_integrate_kummer.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_kummer.c)
- Tests: [`tests/test_integrate_polylog.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_polylog.c)
- Tests: [`tests/test_integrate_wallis.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_wallis.c)
- Tests: [`tests/test_process.c`](https://github.com/stblake/mathilda/blob/main/tests/test_process.c)

## Notes & additional examples

### Notes

- What the command prints goes to the terminal. To get it as a string, use `RunProcess`.
- The command is interpreted by the shell, so never build one from text you do not trust;
  `RunProcess` passes arguments without interpreting them.
- On Windows the status is the exit code itself, not 256 times it.
- `TimeConstrained` does not interrupt `Run`; it does interrupt `RunProcess`.
