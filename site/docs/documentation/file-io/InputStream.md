# InputStream

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InputStream["name", n]`**

is an object representing an open input stream, as returned by OpenRead. The integer n is an internal handle into the stream registry.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

```mathematica
In[1]:= Export["/tmp/mathilda_inputstream.txt", "10 20 30\nforty fifty"]; in = OpenRead["/tmp/mathilda_inputstream.txt"];
```

OpenRead gives an InputStream that names its file

```mathematica
In[2]:= {Head[in], First[in]}
Out[2]= {InputStream, "/tmp/mathilda_inputstream.txt"}
```

The second part is a number that identifies the open stream

```mathematica
In[3]:= IntegerQ[Last[in]]
Out[3]= True
```

Each Read goes on from where the last one ended

```mathematica
In[4]:= Read[in, Number]
Out[4]= 10
```

```mathematica
In[5]:= Read[in, {Number, Number}]
Out[5]= {20, 30}
```

The position in the file, in bytes

```mathematica
In[6]:= StreamPosition[in]
Out[6]= 9
```

Everything that is left

```mathematica
In[7]:= ReadList[in, Word]
Out[7]= {"forty", "fifty"}
```

At the end of the file

```mathematica
In[8]:= Read[in, Word]
Out[8]= EndOfFile
```

Go back to the start and read a line

```mathematica
In[9]:= SetStreamPosition[in, 0]; Read[in, String]
Out[9]= "10 20 30"
```

After Close the object no longer stands for a stream

```mathematica
In[10]:= Close[in]; Quiet[Read[in, String]]
Out[10]= $Failed
```

## Implementation notes

**What it is.** The head of the expression that stands for an open input stream. It is inert:
`streams_init` makes it `Protected`, and it has no builtin and no rules.

**Representation.** `src/io/streams.c` keeps a registry of open streams, each with a name, a
direction, an integer id and its file. The expression handed to the user is
`InputStream[name, id]`, an ordinary function expression with a string and an integer. The
id is the key. When `Read`, `ReadList`, `Skip`, `StreamPosition`, `SetStreamPosition` or
`Close` gets such an expression, `stream_handle` checks the head and reads the id, and
`stream_by_handle` finds the registry entry.

**Limits.** `Close` removes the entry, and every copy of the expression then stands for
nothing; reading from one gives a message and `$Failed`. The expression has no meaning in
another session. Copying it does not copy the position: two copies share one stream.

**Attributes:** `Protected`.

## References

- Source: [`src/io/streams.c`](https://github.com/stblake/mathilda/blob/main/src/io/streams.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_streams.c`](https://github.com/stblake/mathilda/blob/main/tests/test_streams.c)

## Notes & additional examples

### Notes

`InputStream["name", n]` stands for a file that is open for reading. Make one with `OpenRead`,
pass it to `Read`, `ReadList`, `Skip`, `StreamPosition` or `SetStreamPosition`, and
end with `Close`. Writing `InputStream["file", 7]` yourself opens nothing.

`Read["file", type]` with a bare name also opens a stream and leaves it open, so that the next
`Read` of that name continues; `Close["file"]` ends it. `ReadList["file", ...]` opens the file,
reads it and closes it again.

`Streams[]` lists the streams that are open. The counterpart for writing is `OutputStream`.
