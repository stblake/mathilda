# $LaunchDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$LaunchDirectory`**

gives the directory containing the Mathilda executable that is running, as a string.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

A full directory name, as a string

```mathematica
In[1]:= StringQ[$LaunchDirectory]
Out[1]= True
```

The directory exists: the running program is in it

```mathematica
In[2]:= DirectoryQ[$LaunchDirectory]
Out[2]= True
```

Independent of the working directory

```mathematica
In[3]:= SetDirectory["/tmp"]; d = $LaunchDirectory; ResetDirectory[]; d === $LaunchDirectory
Out[3]= True
```

```mathematica
In[4]:= Attributes[$LaunchDirectory]
Out[4]= {Protected}
```

## Implementation notes

**What it is.** A `Protected` variable holding a string, set once in `loadmodule_init`.

**How the value is found.** `lm_exe_dir` asks the operating system for the path of the running
executable and keeps its directory part. `loadmodule_init` strips trailing separators, except
for a lone `/`, and stores the rest. If the path of the executable cannot be found, the
variable is left without a value but is still `Protected`.

**Who reads it.** Nothing reads the symbol itself. The same C function, `lm_exe_dir`, is used
when the module loader looks for `src/internal` beside the program or in
`../share/mathilda/internal`, which is why a Mathilda binary finds its library files from any
working directory.

**Attributes:** `Protected`.

## References

- Source: [`src/loadmodule.c`](https://github.com/stblake/mathilda/blob/main/src/loadmodule.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$LaunchDirectory` is the directory that holds the Mathilda executable now running. It is not
the directory you started it from; that is `$InitialDirectory`. Nor is it always the directory
with the library files: for an installed copy the program is in `bin`, while
`$InstallationDirectory` is the prefix above it. For a program run from its own source tree
the two are the same.

Use it to start another copy of the same program from a script.
