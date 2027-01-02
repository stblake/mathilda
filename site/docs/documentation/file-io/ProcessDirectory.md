# ProcessDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`ProcessDirectory`**

is an option for RunProcess that gives the program's working directory. The default, Inherited, is Directory\[\].

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The default is the current directory

```mathematica
In[1]:= Options[RunProcess, ProcessDirectory]
Out[1]= {ProcessDirectory -> Inherited}
```

A relative program name is looked up in the new directory

```mathematica
In[2]:= RunProcess[{"./echo", "hi"}, "StandardOutput", ProcessDirectory -> "/bin"]
Out[2]= "hi\n"
```

File wrappers are accepted

```mathematica
In[3]:= RunProcess[{"echo", "hi"}, "ExitCode", ProcessDirectory -> File["/tmp"]]
Out[3]= 0
```

Mathilda's own directory does not change

```mathematica
In[4]:= RunProcess[{"echo", "hi"}, "ExitCode", ProcessDirectory -> "/tmp"]; Directory[] === $InitialDirectory
Out[4]= True
```

The directory must exist

```mathematica
In[5]:= Quiet[RunProcess[{"echo", "hi"}, "ExitCode", ProcessDirectory -> "/tmp/mathilda_no_such_directory"]]
Out[5]= $Failed
```

## Implementation notes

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

**Attributes:** none registered.

## References

- Source: [`src/io/process.c`](https://github.com/stblake/mathilda/blob/main/src/io/process.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`ProcessDirectory` is an option of `RunProcess`. It sets the working directory in which the
program runs, so relative file names among its arguments refer to that directory.

| Value | Meaning |
|---|---|
| `Inherited` (default) | the current directory, `Directory[]` |
| `"dir"` or `File["dir"]` | that directory; a leading `~` is the home directory |

A directory that does not exist gives `RunProcess::nodir` and `$Failed`, and the program is not
started. `SetOptions[RunProcess, ProcessDirectory -> "dir"]` changes the default. `Run` has no
such option; begin its command with `cd dir &&`.
