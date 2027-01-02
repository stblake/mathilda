# OutputStream

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`OutputStream["name", n]`**

is an object representing an open output stream, as returned by OpenWrite or OpenAppend. The integer n is an internal handle into the stream registry.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

OpenWrite gives an OutputStream that names its file

```mathematica
In[1]:= out = OpenWrite["/tmp/mathilda_outputstream.txt"]; {Head[out], First[out]}
Out[1]= {OutputStream, "/tmp/mathilda_outputstream.txt"}
```

Close returns the name of the file

```mathematica
In[2]:= WriteString[out, "x = ", 5, "\n"]; Write[out, {a, b}]; Close[out]
Out[2]= "/tmp/mathilda_outputstream.txt"
```

WriteString writes text, Write an expression and a newline

```mathematica
In[3]:= ReadList["/tmp/mathilda_outputstream.txt", String]
Out[3]= {"x = 5", "{a, b}"}
```

OpenAppend gives one that adds at the end

```mathematica
In[4]:= out = OpenAppend["/tmp/mathilda_outputstream.txt"]; Head[out]
Out[4]= OutputStream
```

Put accepts an open stream and does not close it

```mathematica
In[5]:= Put[c^2, out]; Close[out]; Last[ReadList["/tmp/mathilda_outputstream.txt", String]]
Out[5]= "c^2"
```

The terminal is open from the start as two output streams

```mathematica
In[6]:= First /@ Streams[]
Out[6]= {"stdout", "stderr"}
```

After Close the object no longer stands for a stream

```mathematica
In[7]:= Quiet[Check[WriteString[out, "late"]; "written", "closed"]]
Out[7]= "closed"
```

## Implementation notes

**What it is.** The head of the expression that stands for an open output stream. It is inert:
`streams_init` makes it `Protected`, and it has no builtin and no rules.

**Representation.** `src/io/streams.c` keeps a registry of open streams, each with a name, a
direction, an integer id and its file. The expression handed to the user is
`OutputStream[name, id]`, with a string and an integer. `stream_handle` recognises the head and
reads the id, and `stream_by_handle` finds the registry entry; `Write`, `WriteString`, `Close`
and, in `src/readwrite.c`, `Put` and `PutAppend` go through these two functions. The ids 1
and 2 are the standard output and the standard error stream.

**Limits.** `Close` removes the entry, and every copy of the expression then stands for
nothing. Writing to one gives a message. The expression has no meaning in another session.

**Attributes:** `Protected`.

## References

- Source: [`src/io/streams.c`](https://github.com/stblake/mathilda/blob/main/src/io/streams.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)

## Notes & additional examples

### Notes

`OutputStream["name", n]` stands for a file that is open for writing; `n` identifies the stream.
Make one with `OpenWrite`, which starts an empty file, or `OpenAppend`, which adds to an
existing one. Pass it to `Write`, `WriteString` or `Put`, and end with `Close`. Writing
`OutputStream["file", 7]` yourself opens nothing.

Text may stay in a buffer until the stream is closed, so close it before reading the file.
`OutputStream["stdout", 1]` and `OutputStream["stderr", 2]` are the terminal. The counterpart
for reading is `InputStream`.
