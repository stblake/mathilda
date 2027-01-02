# ResetDirectory

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ResetDirectory[]`**

returns to the directory before the most recent SetDirectory, popping it from DirectoryStack\[\].

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Two changes push two entries

```mathematica
In[1]:= old = Directory[]; SetDirectory[$TemporaryDirectory]; SetDirectory[$HomeDirectory]; Length[DirectoryStack[]]
Out[1]= 2
```

The first pop returns to the temporary directory

```mathematica
In[2]:= ResetDirectory[] === AbsoluteFileName[$TemporaryDirectory]
Out[2]= True
```

The second returns to the start

```mathematica
In[3]:= ResetDirectory[] === old
Out[3]= True
```

The stack is empty again

```mathematica
In[4]:= DirectoryStack[]
Out[4]= {}
```

On an empty stack it stays put (ResetDirectory::dtop)

```mathematica
In[5]:= Quiet[ResetDirectory[]] === old
Out[5]= True
```

## Options & behaviour

**Wave 4 G8.** `SetDirectory[File["dir"]]` is accepted.

## Implementation notes

**Algorithm.** `builtin_resetdirectory` pops the last entry of `g_dir_stack`, calls `chdir` on it, frees it, and returns the working directory from `cwd_expr`. On an empty stack it emits `ResetDirectory::dtop` and returns the current directory unchanged.

**Data structures.** The file-static `g_dir_stack` (`char**`, most recent last) shared with `SetDirectory` and `DirectoryStack`.

**Complexity / limits.** O(1) plus one `chdir`. If the popped directory no longer exists, `ResetDirectory::cdir` is emitted and the entry is still popped.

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

**See also:** [Directory](../../file-io/Directory/), [SetDirectory](../../file-io/SetDirectory/), [DirectoryStack](../../file-io/DirectoryStack/), [$HomeDirectory](../../file-io/$HomeDirectory/), [Protected](../../expression-information/Protected/), [FileNames](../../file-io/FileNames/), [Get](../../file-io/Get/), [OpenRead](../../file-io/OpenRead/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_process.c`](https://github.com/stblake/mathilda/blob/main/tests/test_process.c)

## Notes & additional examples

### Notes

- `ResetDirectory[]` returns to the directory the most recent `SetDirectory` left, and returns that directory.
- On an empty stack it emits `ResetDirectory::dtop` and returns the current directory.
- Pair every `SetDirectory` with a `ResetDirectory`, so a script leaves the working directory as it found it.
- Attributes: `Protected`.
