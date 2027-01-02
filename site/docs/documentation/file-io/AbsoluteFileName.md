# AbsoluteFileName

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbsoluteFileName["name"]`**

gives the absolute, canonical path of an existing file or directory, or $Failed with AbsoluteFileName::fdnfnd if it does not exist.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The working directory, canonical

```mathematica
In[1]:= AbsoluteFileName["."] === Directory[]
Out[1]= True
```

Dot-dot components are resolved

```mathematica
In[2]:= AbsoluteFileName["/usr/bin/../bin"]
Out[2]= "/usr/bin"
```

Create a file

```mathematica
In[3]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_abs_b5.txt"}]; WriteString[f, "x"]; Close[f];
```

The result is a fixed point

```mathematica
In[4]:= AbsoluteFileName[f] === AbsoluteFileName[AbsoluteFileName[f]]
Out[4]= True
```

The leaf name is kept

```mathematica
In[5]:= FileNameTake[AbsoluteFileName[f]]
Out[5]= "mthdoc_abs_b5.txt"
```

A missing path gives $Failed (with AbsoluteFileName::fdnfnd)

```mathematica
In[6]:= DeleteFile[f]; Quiet[AbsoluteFileName[f]]
Out[6]= $Failed
```

## Implementation notes

**Algorithm.** `builtin_absolutefilename` decodes its argument with `file_arg_path` (a `String` or `File["s"]`, with a leading `~` expanded) and canonicalises it with `abs_existing`, which is `realpath` (`_fullpath` on Windows). A path that does not exist emits `AbsoluteFileName::fdnfnd` and returns `$Failed`; a non-file argument emits `AbsoluteFileName::badfile` and stays unevaluated.

**Data structures.** No state: one temporary string from `file_arg_path` and the `malloc`'d result of `realpath`, both freed before return.

**Complexity / limits.** One `realpath` system call; cost is proportional to the path depth. Only existing paths can be made absolute, and symbolic links and `..` are resolved, so the result can differ textually from the input even for an absolute path.

**Attributes:** `Protected`.

## References

**See also:** [$Failed](../../control-flow/$Failed/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

- The argument must name an existing file or directory; otherwise the result is `$Failed` with `AbsoluteFileName::fdnfnd`.
- Symbolic links and `..` are resolved, so the result is canonical and can differ from a path that was already absolute.
- `File["name"]` and a leading `~` are accepted.
- Attributes: `Protected`.
