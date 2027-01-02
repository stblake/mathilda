# DeleteFile

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DeleteFile["file"]`**

deletes a file.

**`DeleteFile[{"file1", ...}]`**

deletes several.  Returns Null, or $Failed with a message if a

<details>
<summary>Notes</summary>

file is missing or is a directory.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Create a file

```mathematica
In[1]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_del_b5.txt"}]; WriteString[f, "x"]; Close[f]; FileExistsQ[f]
Out[1]= True
```

Null on success

```mathematica
In[2]:= DeleteFile[f]
```

The file is gone

```mathematica
In[3]:= FileExistsQ[f]
Out[3]= False
```

Deleting it again gives $Failed (with DeleteFile::fdnfnd)

```mathematica
In[4]:= Quiet[DeleteFile[f]]
Out[4]= $Failed
```

A directory is refused (DeleteFile::fdir)

```mathematica
In[5]:= Quiet[DeleteFile[$TemporaryDirectory]]
Out[5]= $Failed
```

A list deletes every file

```mathematica
In[6]:= gs = FileNameJoin[{$TemporaryDirectory, #}] & /@ {"mthdoc_del_b5a.txt", "mthdoc_del_b5b.txt"}; Scan[(WriteString[#, "y"]; Close[#]) &, gs]; DeleteFile[gs]
```

Both are gone

```mathematica
In[7]:= FileExistsQ /@ gs
Out[7]= {False, False}
```

## Implementation notes

**Algorithm.** `builtin_deletefile` first validates every argument with `file_arg_path` (a non-file argument emits `DeleteFile::badfile` and leaves the call unevaluated), then calls `delete_one` on each path. `delete_one` uses `lstat` to reject a missing path (`DeleteFile::fdnfnd`) or a directory (`DeleteFile::fdir`), then `remove`; a failed `remove` emits `DeleteFile::nffil`.

**Data structures.** No state. A list is handled in two passes over its elements: validate all, then delete each. A failure does not stop the rest of the list.

**Complexity / limits.** One `lstat` and one `remove` per file. Directories are never deleted. Because `lstat` is used, a symbolic link is removed rather than its target.

**Attributes:** `Protected`.

## References

**See also:** [Null](../../control-flow/Null/), [$Failed](../../control-flow/$Failed/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)

## Notes & additional examples

### Notes

- `DeleteFile["file"]` or `DeleteFile[{"file1", ...}]` returns `Null` on success and `$Failed` if any file is missing, is a directory, or cannot be removed.
- In a list, the remaining files are still deleted after a failure.
- A directory is never deleted (`DeleteFile::fdir`).
- `File["name"]` and a leading `~` are accepted. Attributes: `Protected`.
