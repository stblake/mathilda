# FileExistsQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FileExistsQ["name"]`**

gives True if the file with the specified name exists, and gives False otherwise.

<details>
<summary>Notes</summary>

In FileExistsQ\["name"\], name is interpreted relative to your current directory. FileExistsQ does not search $Path. FileExistsQ tests for files, directories, or any other filesystem objects.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The file was just written

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_fileexistsq.m"]; FileExistsQ["/tmp/mathilda_fileexistsq.m"]
Out[1]= True
```

Nothing of that name

```mathematica
In[2]:= FileExistsQ["/tmp/mathilda_fileexistsq_missing.m"]
Out[2]= False
```

A directory counts as well

```mathematica
In[3]:= FileExistsQ["/tmp"]
Out[3]= True
```

DirectoryQ and FileType tell the kinds apart

```mathematica
In[4]:= {FileExistsQ["/tmp"], DirectoryQ["/tmp"], FileType["/tmp"]}
Out[4]= {True, True, Directory}
```

A leading ~ stands for the home directory

```mathematica
In[5]:= FileExistsQ["~"]
Out[5]= True
```

File wrappers are accepted

```mathematica
In[6]:= FileExistsQ[File["/tmp/mathilda_fileexistsq.m"]]
Out[6]= True
```

A relative name is looked up in the current directory

```mathematica
In[7]:= SetDirectory["/tmp"]; r = FileExistsQ["mathilda_fileexistsq.m"]; ResetDirectory[]; r
Out[7]= True
```

Read a file only if it is there

```mathematica
In[8]:= If[FileExistsQ["/tmp/mathilda_fileexistsq.m"], Get["/tmp/mathilda_fileexistsq.m"], "no cache"]
Out[8]= 1 + x^2
```

Gone after DeleteFile

```mathematica
In[9]:= DeleteFile["/tmp/mathilda_fileexistsq.m"]; FileExistsQ["/tmp/mathilda_fileexistsq.m"]
Out[9]= False
```

## Implementation notes

**Algorithm.** `builtin_fileexistsq` gets the path from a string or `File["name"]` with
`file_arg_path`, which also replaces a leading `~` by the home directory. It then makes one
`lstat` call and returns `True` when that succeeds. `lstat` looks at the name itself and does
not follow a symbolic link, so a link whose target is gone still counts as existing. The
kind of object is not examined.

**Data structures.** One `struct stat`, whose contents are not used.

**Complexity / limits.** One system call. Any failure gives `False`, including a directory on
the way that may not be searched, so `False` means "not visible to this process". A relative
name is resolved by the operating system against the current directory; `$Path` is not used.
An argument of another type leaves the call unevaluated. `Protected`, not `Listable`.

- `Protected`.
- `"name"` is interpreted relative to the current working directory. `$Path` is not searched.
- Implemented with `lstat()`, so dangling symlinks count as existing.
- Leaves the call unevaluated when given the wrong arity, a symbolic argument, or any non-string atom.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/), [$Path](../../file-io/$Path/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_mixed_numericalize.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mixed_numericalize.c)

## Notes & additional examples

### Notes

`FileExistsQ["name"]` is `True` when anything has that name: a file, a directory, or a
symbolic link, even one whose target is missing. It says nothing about permission to read.

The name is taken relative to `Directory[]`. `$Path` is not searched, so a package that
`Get` can find may still give `False`. An argument that is not a string or `File["name"]`
leaves the call unevaluated; use `Map` for a list of names.
