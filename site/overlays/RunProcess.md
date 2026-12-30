### Worked examples

```mathematica
In[1]:= RunProcess[{"echo", "hello"}]  (* everything about the run *)
```

```mathematica
In[1]:= RunProcess[{"sh", "-c", "exit 3"}, "ExitCode"]  (* one property *)
```

```mathematica
In[1]:= RunProcess[{"tr", "a-z", "A-Z"}, "StandardOutput", "shout"]  (* the third argument is the standard input *)
```

```mathematica
In[1]:= RunProcess["pwd", "StandardOutput", ProcessDirectory -> "/"]  (* choose the working directory *)
```

```mathematica
In[1]:= RunProcess[{"/bin/sh", "-c", "echo $GREETING"}, "StandardOutput", ProcessEnvironment -> <|"GREETING" -> "hi"|>]  (* and the environment *)
```

```mathematica
In[1]:= RunProcess[{"echo", "*", "~"}, "StandardOutput"]  (* there is no shell, so nothing is expanded *)
```

```mathematica
In[1]:= TimeConstrained[RunProcess[{"sleep", "10"}], 1/10]  (* the program is killed at the deadline *)
```

### Notes

- Put arguments in the list: `RunProcess["echo hi"]` looks for a program named `echo hi`.
- `ProcessEnvironment` replaces the whole environment, `PATH` included; give the program's full path with it.
- A program that cannot be started gives `$Failed` and a message; one that runs and fails has a nonzero `"ExitCode"`.
- Not available on Windows.
- Attributes: `Protected` (the reference also has `ReadProtected`, which no Mathilda builtin carries).
