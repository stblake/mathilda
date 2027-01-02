# ProcessEnvironment

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`ProcessEnvironment`**

is an option for RunProcess that gives the program's environment variables, as an association or list of rules between strings. They replace the inherited environment. The default is Inherited.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The default is Mathilda's own environment

```mathematica
In[1]:= Options[RunProcess, ProcessEnvironment]
Out[1]= {ProcessEnvironment -> Inherited}
```

An association from names to values

```mathematica
In[2]:= RunProcess[{"echo", "hi"}, "StandardOutput", ProcessEnvironment -> <|"PATH" -> "/bin", "LANG" -> "C"|>]
Out[2]= "hi\n"
```

A list of rules does the same

```mathematica
In[3]:= RunProcess[{"echo", "hi"}, "StandardOutput", ProcessEnvironment -> {"PATH" -> "/bin"}]
Out[3]= "hi\n"
```

Without PATH the program is not found

```mathematica
In[4]:= Quiet[RunProcess[{"echo", "hi"}, "StandardOutput", ProcessEnvironment -> <|"LANG" -> "C"|>]]
Out[4]= $Failed
```

Its full name works even in an empty environment

```mathematica
In[5]:= RunProcess[{"/bin/echo", "hi"}, "StandardOutput", ProcessEnvironment -> <||>]
Out[5]= "hi\n"
```

Keep PATH and add a variable

```mathematica
In[6]:= RunProcess[{"echo", "hi"}, "ExitCode", ProcessEnvironment -> <|"PATH" -> Environment["PATH"], "MODE" -> "test"|>]
Out[6]= 0
```

Names and values must be strings

```mathematica
In[7]:= Quiet[RunProcess[{"/bin/echo"}, "ExitCode", ProcessEnvironment -> <|"N" -> 5|>]]
Out[7]= $Failed
```

## Implementation notes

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

**Attributes:** none registered.

## References

- Source: [`src/io/process.c`](https://github.com/stblake/mathilda/blob/main/src/io/process.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`ProcessEnvironment` is an option of `RunProcess`. It gives the environment variables that the
program sees.

| Value | Meaning |
|---|---|
| `Inherited` (default) | the environment of Mathilda |
| an association from names to values | exactly these variables and no others |
| a list of rules from names to values | the same; of two rules for one name the last counts |

The value replaces the environment, it does not add to it. The program is searched for in the
new `PATH`, so give `PATH` too or the full name of the program. An invalid value gives
`RunProcess::invldenv` and `$Failed`.
