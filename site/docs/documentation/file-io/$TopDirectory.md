# $TopDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$TopDirectory`**

gives the top-level directory of your Mathilda installation; the same as $InstallationDirectory.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

A full directory name, as a string

```mathematica
In[1]:= StringQ[$TopDirectory]
Out[1]= True
```

The older name of the same directory

```mathematica
In[2]:= $TopDirectory === $InstallationDirectory
Out[2]= True
```

The installation exists

```mathematica
In[3]:= DirectoryQ[$TopDirectory]
Out[3]= True
```

The variable is protected, so the assignment has no effect

```mathematica
In[4]:= $TopDirectory = "/tmp"; $TopDirectory === $InstallationDirectory
Out[4]= True
```

## Implementation notes

**What it is.** A `Protected` variable holding a string. `loadmodule_init` computes one
directory with `mathilda_installation_directory` and stores the same string under both
`$InstallationDirectory` and `$TopDirectory`.

**How the value is found.** The function looks up which directory actually serves the
bootstrap files (`src/internal/...` in a source tree, `share/mathilda/internal/...` in an
installed copy) and strips that known suffix. What is left is the top of the tree the running
program uses, so the value agrees with the files that were loaded. If no such directory is
found, neither variable gets a value.

**Who reads it.** No C code reads the symbol. It is set once and does not follow
`SetDirectory`.

**Attributes:** `Protected`.

## References

- Source: [`src/loadmodule.c`](https://github.com/stblake/mathilda/blob/main/src/loadmodule.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$TopDirectory` is the top directory of the Mathilda installation in use. It is the older name
of `$InstallationDirectory`, and new code should use that one. For a program run from its
source tree it is the root of the tree; for an installed copy it is the prefix that contains
`share/mathilda`.
