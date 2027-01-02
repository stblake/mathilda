# Directory

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Directory[]`**

gives the current working directory.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The working directory, as a string

```mathematica
In[1]:= StringQ[Directory[]]
Out[1]= True
```

It is absolute and canonical

```mathematica
In[2]:= Directory[] === AbsoluteFileName["."]
Out[2]= True
```

SetDirectory changes it

```mathematica
In[3]:= old = Directory[]; SetDirectory[$TemporaryDirectory] === Directory[]
Out[3]= True
```

And ResetDirectory returns to the old one

```mathematica
In[4]:= ResetDirectory[] === old
Out[4]= True
```

Back where the session started

```mathematica
In[5]:= Directory[] === old
Out[5]= True
```

## Options & behaviour

**Wave 4 G8.** `SetDirectory[File["dir"]]` is accepted.

## Implementation notes

**Algorithm.** `builtin_directory` takes no arguments (`Directory::argx` otherwise) and returns `cwd_expr()`, which calls `cwd_dup`: `getcwd` into a buffer that starts at 256 bytes and doubles until the path fits (POSIX leaves `getcwd(NULL, 0)` unspecified, so it is not used).

**Data structures.** No state of its own. The directory stack that `SetDirectory` and `ResetDirectory` maintain is the file-static `g_dir_stack` in the same file.

**Complexity / limits.** One `getcwd` call. `$Failed` is returned if the working directory cannot be read.

- All `Protected`.
- Relative paths everywhere (`FileNames`, `Get`, `OpenRead`, ...) resolve
  against the current directory.
- If `dir` is missing or is not a directory, `SetDirectory::cdir` is emitted and
  the result is `$Failed`. A non-string argument emits `SetDirectory::badfile`
  and leaves the call unevaluated. In both cases the stack is unchanged.
- `ResetDirectory[]` on an empty stack emits `ResetDirectory::dtop` and returns
  the current directory.
- `getcwd`/`chdir` (`_getcwd`/`_chdir` on Windows).

**Attributes:** `Protected`.

## References

**See also:** [SetDirectory](../../file-io/SetDirectory/), [ResetDirectory](../../file-io/ResetDirectory/), [DirectoryStack](../../file-io/DirectoryStack/), [$HomeDirectory](../../file-io/$HomeDirectory/), [Protected](../../expression-information/Protected/), [FileNames](../../file-io/FileNames/), [Get](../../file-io/Get/), [OpenRead](../../file-io/OpenRead/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_process.c`](https://github.com/stblake/mathilda/blob/main/tests/test_process.c)
- Tests: [`tests/test_trager_completeness_torsion.c`](https://github.com/stblake/mathilda/blob/main/tests/test_trager_completeness_torsion.c)

## Notes & additional examples

### Notes

- `Directory[]` gives the current working directory as an absolute path.
- Relative file names in every file builtin are resolved against it.
- Change it with `SetDirectory` and restore it with `ResetDirectory`.
- Attributes: `Protected`.
