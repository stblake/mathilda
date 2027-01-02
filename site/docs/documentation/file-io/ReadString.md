# ReadString

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ReadString["file"]`**

reads the complete contents of a file and returns them as a string.

**`ReadString[stream]`**

reads from the stream's current point to the end.

**`ReadString[src, term]`**

reads up to, but not including, the first occurrence of the string

<details>
<summary>Notes</summary>

term (or any of a list of strings), which is left unread.  The bytes are returned exactly as they are (CRLF line ends stay "\r\n").  At end of file the result is EndOfFile.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A stream over a string

```mathematica
In[1]:= s = StringToStream["header;body;tail"];
```

Read up to the terminator, which stays unread

```mathematica
In[2]:= ReadString[s, ";"]
Out[2]= "header"
```

The next character is the terminator itself

```mathematica
In[3]:= Read[s, Character]
Out[3]= ";"
```

A list of terminators: the first that occurs wins

```mathematica
In[4]:= ReadString[s, {";", "!"}]
Out[4]= "body"
```

The rest of the stream

```mathematica
In[5]:= Skip[s, Character]; ReadString[s]
Out[5]= "tail"
```

At the end: EndOfFile

```mathematica
In[6]:= ReadString[s]
Out[6]= EndOfFile
```

A file read whole, CRLF bytes intact

```mathematica
In[7]:= Close[s]; f = FileNameJoin[{$TemporaryDirectory, "mthdoc_rs_b5.txt"}]; WriteString[f, "one\r\ntwo\n"]; Close[f]; ToCharacterCode[ReadString[f]]
Out[7]= {111, 110, 101, 13, 10, 116, 119, 111, 10}
```

A file name is read from the start each time

```mathematica
In[8]:= {ReadString[f, "\r\n"], DeleteFile[f]}
Out[8]= {"one", Null}
```

## Algorithm

read.c — the shared file-reading engine and the Read[] builtin.

```text
Read[stream]                 read one Expression from a stream
Read[stream, type]           read one object of the given type
Read[stream, {t1, t2, ...}]  read one object of each type into a list
Read[stream, structure]      any nested type-structure (Hold[...], f[...],
                             {{Number,Number},...}); filled depth-first

`stream` is an InputStream[...] object (from OpenRead), a bare "file" string,
or File["file"].  A filename that is not already open is opened and left open,
```

so successive Read calls advance the same current point (Close finishes it).

Read returns EndOfFile once past end of file, and $Failed for a malformed

```text
numeric token or a stream that is not open.  The per-type readers and the
```

separator handling are shared with ReadList (readlist.c), which loops read_structure() to end of file.

ANSI C99 only (fopen/fread via streams.c, strtod via the parser); no POSIX symbols, so no feature-test guards are needed (SPEC.md §10).

## Implementation notes

**Algorithm.** `builtin_readstring` validates an optional terminator (a string or a list of strings). For a stream handle it reads from the input stream's buffer: `EndOfFile` at the end, otherwise `rs_chunk` copies from the current position up to `rs_find`'s first terminator match (or the end) and advances the position to the terminator, leaving it unread. For a file name it calls `files_slurp_raw` to read the whole file and returns the same slice from position 0, without registering a stream.

**Data structures.** Input streams are the in-memory `Stream` buffers of the registry in `src/io/streams.c` (`buf`, `len`, `pos`). `rs_find` scans for each terminator with `memcmp`, keeping the earliest hit.

**Complexity / limits.** O(bytes scanned × terminators) for the search, O(bytes returned) for the copy. Bytes are returned untouched (CRLF stays `\r\n`, no decoding). A file that cannot be opened emits `OpenRead::noopen` and gives `$Failed`; an empty file gives `EndOfFile`.

- `Protected`.
- The bytes are returned exactly as they are; CRLF line ends stay `"\r\n"`.
- At end of file the result is `EndOfFile`.
- A file that cannot be opened emits `OpenRead::noopen` and gives `$Failed`.
- Implemented in `src/io/read.c`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [EndOfFile](../../file-io/EndOfFile/), [$Failed](../../control-flow/$Failed/)

- Source: [`src/io/read.c`](https://github.com/stblake/mathilda/blob/main/src/io/read.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

- `ReadString["file"]` reads a whole file without opening a stream; `ReadString[stream]` reads from the current point and advances it.
- With a terminator (a string or a list), reading stops before the first occurrence, which is left unread.
- The bytes are returned exactly as they are, CRLF line ends included. At the end the result is `EndOfFile`.
- A file that cannot be opened emits `OpenRead::noopen` and gives `$Failed`. Attributes: `Protected`.
