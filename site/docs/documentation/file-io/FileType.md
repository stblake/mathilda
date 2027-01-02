# FileType

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FileType["name"]`**

gives File, Directory, or None if nothing exists at name.  Symbolic links are followed.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

An existing directory

```mathematica
In[1]:= FileType[$TemporaryDirectory]
Out[1]= Directory
```

A regular file

```mathematica
In[2]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_ft_b5.txt"}]; WriteString[f, "x"]; Close[f]; FileType[f]
Out[2]= File
```

File objects are accepted

```mathematica
In[3]:= FileType[File[f]]
Out[3]= File
```

Nothing there: None

```mathematica
In[4]:= DeleteFile[f]; FileType[f]
Out[4]= None
```

A leading ~ is the home directory

```mathematica
In[5]:= FileType["~"]
Out[5]= Directory
```

## Implementation notes

**Algorithm.** `builtin_filetype` decodes the argument with `file_arg_path` (a `String` or `File["s"]`, `~` expanded) and calls `stat`. A failure gives `None`; otherwise `S_ISDIR` selects `Directory` or `File`. A non-file argument emits `FileType::badfile` and the call stays unevaluated.

**Data structures.** No state; one temporary path string.

**Complexity / limits.** One `stat` call, which follows symbolic links, so a link reports the type of its target and a dangling link reports `None`.

**Attributes:** `Protected`.

## References

**See also:** [File](../../file-io/File/), [Directory](../../file-io/Directory/), [None](../../expression-information/None/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

- `FileType["name"]` is `File`, `Directory`, or `None` when nothing exists there.
- Symbolic links are followed.
- A non-file argument emits `FileType::badfile` and the call stays unevaluated.
- Attributes: `Protected`.
