# SetDirectory

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SetDirectory["dir"]`**

sets the current working directory to dir, pushing the previous one onto DirectoryStack\[\], and returns the new directory.

**`SetDirectory[]`**

sets it to $HomeDirectory. A directory that cannot be entered gives SetDirectory::cdir and $Failed.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Remember where we are

```mathematica
In[1]:= old = Directory[];
```

Returns the new directory, canonicalised

```mathematica
In[2]:= SetDirectory[$TemporaryDirectory] === AbsoluteFileName[$TemporaryDirectory]
Out[2]= True
```

The old directory was pushed

```mathematica
In[3]:= DirectoryStack[] === {old}
Out[3]= True
```

An unusable directory gives $Failed (with SetDirectory::cdir)

```mathematica
In[4]:= Quiet[SetDirectory["/no/such/dir/mthdoc"]]
Out[4]= $Failed
```

The stack is unchanged by the failure

```mathematica
In[5]:= Length[DirectoryStack[]]
Out[5]= 1
```

Restore the starting directory

```mathematica
In[6]:= ResetDirectory[] === old
Out[6]= True
```

With no argument, go home

```mathematica
In[7]:= SetDirectory[] === AbsoluteFileName[$HomeDirectory]
Out[7]= True
```

And back again

```mathematica
In[8]:= ResetDirectory[] === old
Out[8]= True
```

## Options & behaviour

**Wave 4 G8.** `SetDirectory[File["dir"]]` is accepted.

## Implementation notes

**Algorithm.** `builtin_setdirectory` resolves the target: with no argument, `$HomeDirectory` (via `home_directory`); otherwise `file_arg_path` of a `String` or `File["s"]` (a leading `~` expanded). It records the old working directory with `cwd_dup`, calls `chdir`, and on success pushes the old directory onto `g_dir_stack` and returns the new working directory from `cwd_expr`.

**Data structures.** `g_dir_stack` is a growable `char**` array (initial capacity 8, doubled on demand) holding the directories left behind, most recent last, reachable until exit.

**Complexity / limits.** One `getcwd` and one `chdir`. A failed `chdir` emits `SetDirectory::cdir` and returns `$Failed` without touching the stack. The result is the canonical path, so a symlinked target comes back resolved.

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

**See also:** [Directory](../../file-io/Directory/), [ResetDirectory](../../file-io/ResetDirectory/), [DirectoryStack](../../file-io/DirectoryStack/), [$HomeDirectory](../../file-io/$HomeDirectory/), [Protected](../../expression-information/Protected/), [FileNames](../../file-io/FileNames/), [Get](../../file-io/Get/), [OpenRead](../../file-io/OpenRead/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_process.c`](https://github.com/stblake/mathilda/blob/main/tests/test_process.c)

## Notes & additional examples

### Notes

- `SetDirectory["dir"]` makes `dir` the working directory and pushes the old one onto `DirectoryStack[]`; `SetDirectory[]` goes to `$HomeDirectory`.
- The return value is the new working directory as a canonical absolute path.
- An unusable directory emits `SetDirectory::cdir`, returns `$Failed`, and leaves the stack alone.
- `File["dir"]` and a leading `~` are accepted. Attributes: `Protected`.
