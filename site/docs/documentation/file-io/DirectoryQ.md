# DirectoryQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DirectoryQ["name"]`**

gives True if the directory name exists ("~" and File\["name"\] accepted), and False otherwise.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

An existing directory

```mathematica
In[1]:= DirectoryQ[$TemporaryDirectory]
Out[1]= True
```

A regular file is not a directory

```mathematica
In[2]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_dq_b5.txt"}]; WriteString[f, "x"]; Close[f]; DirectoryQ[f]
Out[2]= False
```

Nor is a missing path

```mathematica
In[3]:= DeleteFile[f]; DirectoryQ[f]
Out[3]= False
```

A leading ~ expands to the home directory

```mathematica
In[4]:= DirectoryQ["~"]
Out[4]= True
```

Any non-file argument, a list included, is False

```mathematica
In[5]:= {DirectoryQ[42], DirectoryQ[{"/"}]}
Out[5]= {False, False}
```

## Implementation notes

**Algorithm.** `builtin_directoryq` decodes the argument with `file_arg_path` (a `String` or `File["s"]`, `~` expanded) and returns `True` exactly when `stat` succeeds and `S_ISDIR` holds. Any other argument, an empty string, or a missing path gives `False`.

**Data structures.** No state; one temporary path string.

**Complexity / limits.** One `stat` call, which follows symbolic links. It never emits a message and never stays unevaluated (except for a wrong argument count).

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

- `DirectoryQ["name"]` is `True` only for an existing directory; symbolic links are followed.
- Any other argument, including a number or a list, gives `False` rather than staying unevaluated.
- `File["name"]` and a leading `~` are accepted.
- Attributes: `Protected`.
