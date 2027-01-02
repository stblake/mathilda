# $InitialDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$InitialDirectory`**

gives the working directory at the time Mathilda was started, as a string.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

A full directory name, as a string

```mathematica
In[1]:= StringQ[$InitialDirectory]
Out[1]= True
```

At the start the two agree

```mathematica
In[2]:= $InitialDirectory === Directory[]
Out[2]= True
```

SetDirectory moves Directory[] only

```mathematica
In[3]:= SetDirectory["/tmp"]; $InitialDirectory === Directory[]
Out[3]= False
```

Go back to where the session began

```mathematica
In[4]:= SetDirectory[$InitialDirectory]; $InitialDirectory === Directory[]
Out[4]= True
```

```mathematica
In[5]:= Attributes[$InitialDirectory]
Out[5]= {Protected}
```

## Implementation notes

**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$InitialDirectory", cwd_dup())`.

**How the value is found.** `cwd_dup` asks the operating system for the current working
directory of the process, so the name is absolute. `files_init` runs inside `core_init`, before
any user code, a script or `init.m` can call `SetDirectory`. If the system cannot report a
working directory the variable is left without a value.

**Who reads it.** Nothing in the C sources reads the symbol. `SetDirectory` and
`ResetDirectory` keep their own stack (`DirectoryStack[]`) and never touch it.

**Attributes:** `Protected`.

## References

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$InitialDirectory` is the working directory Mathilda had when it started. It does not change
when `SetDirectory` changes the working directory, so a script can always find files next to
the place it was started from. `ResetDirectory[]` undoes only the most recent `SetDirectory`;
`SetDirectory[$InitialDirectory]` returns in one step.

For the directory of the program itself see `$LaunchDirectory`.
