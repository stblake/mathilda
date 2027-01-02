# File

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`File["name"]`**

is a symbolic wrapper for a file name, accepted wherever Read, ReadList, OpenRead, OpenWrite, OpenAppend, and Close take a file.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A wrapper around a name; it stays as it is

```mathematica
In[1]:= Export["/tmp/mathilda_file.txt", "alpha beta\ngamma delta"]; f = File["/tmp/mathilda_file.txt"]
Out[1]= File["/tmp/mathilda_file.txt"]
```

The name is its only part

```mathematica
In[2]:= {Head[f], First[f]}
Out[2]= {File, "/tmp/mathilda_file.txt"}
```

The reading functions take it in place of a string

```mathematica
In[3]:= ReadList[f, Word]
Out[3]= {"alpha", "beta", "gamma", "delta"}
```

With the same result

```mathematica
In[4]:= ReadList[f, Word] === ReadList["/tmp/mathilda_file.txt", Word]
Out[4]= True
```

And so do the functions that ask about a file

```mathematica
In[5]:= {FileExistsQ[f], FileSize[f]}
Out[5]= {True, 23}
```

Name functions accept it too

```mathematica
In[6]:= {FileBaseName[f], FileExtension[f]}
Out[6]= {"mathilda_file", "txt"}
```

Writing and loading

```mathematica
In[7]:= Put[x^2 + 1, File["/tmp/mathilda_file.m"]]; Get[File["/tmp/mathilda_file.m"]]
Out[7]= 1 + x^2
```

Wrapping a name does not create or test the file

```mathematica
In[8]:= FileExistsQ[File["/tmp/mathilda_file_missing"]]
Out[8]= False
```

A pattern can tell a file from an ordinary string

```mathematica
In[9]:= Cases[{1, "a string", f}, File[n_] :> FileNameTake[n]]
Out[9]= {"mathilda_file.txt"}
```

## Implementation notes

**What it is.** An inert, `Protected` head with no builtin and no rules. `streams_init` sets the
attribute; the docstring is in `src/info.c`. `File["name"]` is an ordinary function
expression with one string argument and evaluates to itself.

**Who reads it.** Each group of file functions unwraps it with its own small helper, which
accepts a string or a one-argument `File` of a string:

- `stream_filename_arg` in `src/io/streams.c`, for the stream and reading functions;
- `file_arg_path` and `file_arg_name` in `src/files.c`, for `FileExistsQ`, `FileSize`,
  `FileBaseName` and the other functions on names. `file_arg_path` also expands a leading `~`;
- `rw_file_arg` in `src/readwrite.c`, for `Get`, `Put` and `PutAppend`;
- `program_name` in `src/io/process.c`, for the program of `RunProcess`;
- similar helpers for `Import`, `Export` and `DumpSave`.

**Limits.** Any other form, such as `File[x]` with a symbol or `File["a", "b"]`, is not
unwrapped, and the calling function treats it as an invalid file name.

**Attributes:** `Protected`.

## References

- Source: [`src/io/streams.c`](https://github.com/stblake/mathilda/blob/main/src/io/streams.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_process.c`](https://github.com/stblake/mathilda/blob/main/tests/test_process.c)
- Tests: [`tests/test_sciio.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sciio.c)

## Notes & additional examples

### Notes

`File["name"]` marks a string as a file name. It is an inert head: it holds no open stream,
does not check that the file exists, and evaluates to itself. The file functions take the
name out of it, so `File["name"]` and `"name"` mean the same to them. Its use is in your own
code, where a pattern such as `File[_]` separates file names from other text.

An open file is a different object, an `InputStream` or `OutputStream`.
