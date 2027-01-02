# $BaseDirectory

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$BaseDirectory`**

gives the base directory in which system-wide files to be loaded by Mathilda are conventionally placed (configuration files, packages, kernel init files), as a string: /Library/Mathilda on macOS, /usr/share/Mathilda on Unix, %PROGRAMDATA%\Mathilda on Windows. The MATHILDA\_BASE environment variable overrides it. Its folders Applications, Autoload and Kernel are created at startup when permitted, and Kernel/init.m is evaluated each time Mathilda starts.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

A string

```mathematica
In[1]:= StringQ[$BaseDirectory]
Out[1]= True
```

Its last component is the product directory

```mathematica
In[2]:= FileNameTake[$BaseDirectory]
Out[2]= "Mathilda"
```

No trailing separator

```mathematica
In[3]:= StringEndsQ[$BaseDirectory, $PathnameSeparator]
Out[3]= False
```

The system-wide and per-user directories are distinct

```mathematica
In[4]:= $BaseDirectory === $UserBaseDirectory
Out[4]= False
```

The variable is Protected

```mathematica
In[5]:= Attributes[$BaseDirectory]
Out[5]= {Protected}
```

## Implementation notes

**Algorithm.** Not a builtin: a Protected system variable. `files_init` passes `basedir_from_env()` to `set_dir_variable`. `MATHILDA_BASE` wins when set; otherwise the value is `/Library/Mathilda` on macOS, `%PROGRAMDATA%\Mathilda` on Windows (`C:\ProgramData` when unset), and `/usr/share/Mathilda` elsewhere.

**Data structures.** One string OwnValue. `dir_join` builds the path with the host separator and trims trailing separators.

**Complexity / limits.** Computed once at startup. The directory is a convention: it need not exist.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- The system-wide directory for configuration files, packages and init files: `/Library/Mathilda` (macOS), `/usr/share/Mathilda` (Linux and Unix), `%PROGRAMDATA%\Mathilda` (Windows).
- The `MATHILDA_BASE` environment variable replaces it; a trailing separator is dropped.
- The directory need not exist; `DirectoryQ[$BaseDirectory]` may be `False`.
- Attributes: `Protected`.
