# $HomeDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$HomeDirectory`**

gives your "home" directory, as the full name of the directory as a string. On multi-user operating systems it gives the main directory for the current user (read from HOME; on Windows USERPROFILE, or HOMEDRIVE + HOMEPATH).

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The value is a plain string

```mathematica
In[1]:= StringQ[$HomeDirectory]
Out[1]= True
```

And it names an existing directory

```mathematica
In[2]:= DirectoryQ[$HomeDirectory]
Out[2]= True
```

Read from HOME at startup on Unix and macOS

```mathematica
In[3]:= Environment["HOME"] === $HomeDirectory
Out[3]= True
```

A directory, as FileType reports it

```mathematica
In[4]:= FileType[$HomeDirectory]
Out[4]= Directory
```

The per-user base directory lives under it

```mathematica
In[5]:= StringStartsQ[$UserBaseDirectory, $HomeDirectory]
Out[5]= True
```

The variable is Protected

```mathematica
In[6]:= Attributes[$HomeDirectory]
Out[6]= {Protected}
```

## Implementation notes

**Algorithm.** Not a builtin: a Protected system variable. `files_init` calls `home_from_env`, which reads `HOME`, else (Windows) `USERPROFILE`, else `HOMEDRIVE` + `HOMEPATH`, and installs the string as the symbol's OwnValue with `symtab_add_own_value`. With none of these set the symbol is left without a value.

**Data structures.** One string OwnValue. The same environment lookup backs the `~` expansion that `file_arg_path` applies to `String` and `File["s"]` arguments, and `SetDirectory[]` reads the current OwnValue through `home_directory`.

**Complexity / limits.** Computed once at startup, so changing `HOME` later in the session does not move it. No trailing-separator normalisation is applied; the value is exactly what the environment holds.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- `$HomeDirectory` is set once at startup from `HOME`; on Windows from `USERPROFILE`, or else `HOMEDRIVE` + `HOMEPATH`.
- A leading `~` in a file argument (`FileType["~"]`, `SetDirectory["~/x"]`) expands to the same home directory.
- `SetDirectory[]` with no argument changes to `$HomeDirectory`.
- Attributes: `Protected`.
