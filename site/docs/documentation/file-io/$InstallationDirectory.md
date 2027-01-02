# $InstallationDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$InstallationDirectory`**

gives the top-level directory in which your Mathilda installation resides, as the full name of the directory as a string: the source-tree root for a binary run from its tree, or the install prefix (containing share/mathilda) for an installed build.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

A string

```mathematica
In[1]:= StringQ[$InstallationDirectory]
Out[1]= True
```

Naming an existing directory

```mathematica
In[2]:= DirectoryQ[$InstallationDirectory]
Out[2]= True
```

Already absolute and canonical

```mathematica
In[3]:= AbsoluteFileName[$InstallationDirectory] === $InstallationDirectory
Out[3]= True
```

No trailing separator

```mathematica
In[4]:= StringEndsQ[$InstallationDirectory, $PathnameSeparator]
Out[4]= False
```

The variable is Protected

```mathematica
In[5]:= Attributes[$InstallationDirectory]
Out[5]= {Protected}
```

## Implementation notes

**Algorithm.** Not a builtin: a Protected system variable set in `loadmodule_init` from `mathilda_installation_directory`. That function asks `mathilda_resolve_internal` which base serves the bootstrap `init.m` and strips the known suffix `src/internal/`, `share/mathilda/internal/` or `internal/` from it; with nothing resolvable it uses the executable's directory (`lm_exe_dir`). The result is canonicalised with `realpath` and trailing separators removed.

**Data structures.** One string OwnValue. `realpath` is called with a `NULL` buffer so the library allocates the result (a fixed buffer smaller than glibc's `PATH_MAX` crashed fortified builds, issue #129).

**Complexity / limits.** Computed once at startup; it always names the tree the running process loaded its bootstrap files from, whatever the working directory. Left unset when nothing resolves.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/loadmodule.c`](https://github.com/stblake/mathilda/blob/main/src/loadmodule.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- For a binary run from its source tree it is the tree root; for an installed build it is the prefix that contains `share/mathilda`.
- It is read off the directory that actually serves the bootstrap `init.m`, so changing the working directory does not affect it.
- The value is absolute, symlink-free, and has no trailing separator.
- Attributes: `Protected`.
