### Worked examples

```mathematica
In[1]:= Options[RunProcess, ProcessDirectory]  (* the default is the current directory *)
In[2]:= RunProcess[{"./echo", "hi"}, "StandardOutput", ProcessDirectory -> "/bin"]  (* a relative program name is looked up in the new directory *)
In[3]:= RunProcess[{"echo", "hi"}, "ExitCode", ProcessDirectory -> File["/tmp"]]  (* File wrappers are accepted *)
In[4]:= RunProcess[{"echo", "hi"}, "ExitCode", ProcessDirectory -> "/tmp"]; Directory[] === $InitialDirectory  (* Mathilda's own directory does not change *)
In[5]:= Quiet[RunProcess[{"echo", "hi"}, "ExitCode", ProcessDirectory -> "/tmp/mathilda_no_such_directory"]]  (* the directory must exist *)
```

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
