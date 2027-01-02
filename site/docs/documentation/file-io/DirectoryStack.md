# DirectoryStack

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DirectoryStack[]`**

gives the directories SetDirectory has left, most recent first.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Empty at the start of a session

```mathematica
In[1]:= DirectoryStack[]
Out[1]= {}
```

One entry per SetDirectory

```mathematica
In[2]:= old = Directory[]; SetDirectory[$TemporaryDirectory]; SetDirectory[$HomeDirectory]; Length[DirectoryStack[]]
Out[2]= 2
```

The most recent entry comes first

```mathematica
In[3]:= DirectoryStack[] === {AbsoluteFileName[$TemporaryDirectory], old}
Out[3]= True
```

Two pops empty it again

```mathematica
In[4]:= ResetDirectory[]; ResetDirectory[]; DirectoryStack[]
Out[4]= {}
```

And the session is back where it started

```mathematica
In[5]:= Directory[] === old
Out[5]= True
```

## Options & behaviour

**Wave 4 G8.** `SetDirectory[File["dir"]]` is accepted.

## Implementation notes

**Algorithm.** `builtin_directorystack` copies `g_dir_stack` into a `List` of strings in reverse order, so the most recent entry comes first. Arguments are ignored.

**Data structures.** The file-static `g_dir_stack` (`char**` with count `g_dir_count`), pushed by `SetDirectory` and popped by `ResetDirectory`.

**Complexity / limits.** O(depth) to build the list. It is a read-only view; nothing but `SetDirectory` and `ResetDirectory` changes the stack.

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

**See also:** [Directory](../../file-io/Directory/), [SetDirectory](../../file-io/SetDirectory/), [ResetDirectory](../../file-io/ResetDirectory/), [$HomeDirectory](../../file-io/$HomeDirectory/), [Protected](../../expression-information/Protected/), [FileNames](../../file-io/FileNames/), [Get](../../file-io/Get/), [OpenRead](../../file-io/OpenRead/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

- `DirectoryStack[]` lists the directories `SetDirectory` left behind, most recent first.
- `ResetDirectory[]` returns to the first entry and removes it.
- Arguments are ignored, so `DirectoryStack[1]` is the stack too.
- Attributes: `Protected`.
