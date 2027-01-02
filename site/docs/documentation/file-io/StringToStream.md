# StringToStream

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StringToStream["string"]`**

opens an input stream for reading from a string, as InputStream\["String", id\].

<details>
<summary>Notes</summary>

Read, ReadList, ReadString, Skip, StreamPosition and Close work on it as on a file stream.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

An input stream over a string

```mathematica
In[1]:= s = StringToStream["x + 1\n2 y\n3"];
```

An InputStream named "String"

```mathematica
In[2]:= {Head[s], First[s]}
Out[2]= {InputStream, "String"}
```

Read one expression

```mathematica
In[3]:= Read[s]
Out[3]= 1 + x
```

The remaining expressions

```mathematica
In[4]:= ReadList[s]
Out[4]= {2 y, 3}
```

Close returns the stream name

```mathematica
In[5]:= Close[s]
Out[5]= "String"
```

Typed reads work as on a file

```mathematica
In[6]:= t = StringToStream["3.5 7 abc"]; {Read[t, Number], Read[t, Number], Read[t, Word]}
Out[6]= {3.5, 7, "abc"}
```

A non-string gives $Failed (with StringToStream::string)

```mathematica
In[7]:= Close[t]; Quiet[StringToStream[42]]
Out[7]= $Failed
```

## Implementation notes

**Algorithm.** `builtin_stringtostream` copies the string into a fresh `malloc`'d buffer, takes a registry slot with `alloc_slot`, and fills it as an input stream named `"String"` with position 0 and the next id from `g_next_id`. It returns the handle `InputStream["String", id]` from `stream_make_object`. A non-string argument emits `StringToStream::string` and returns `$Failed`.

**Data structures.** The stream is an ordinary `Stream` registry entry. Input streams are in-memory buffers whether they came from a file or a string, so every reader works on it unchanged. Entries are freed by `Close`, or by the `streams_shutdown` atexit hook.

**Complexity / limits.** O(length) to copy the string; reads then cost the same as on a file stream. Each call allocates a new id, so the handle's second element changes from call to call.

**Attributes:** `Protected`.

## References

**See also:** [Read](../../file-io/Read/), [ReadList](../../file-io/ReadList/), [ReadString](../../file-io/ReadString/), [Skip](../../file-io/Skip/), [StreamPosition](../../file-io/StreamPosition/), [SetStreamPosition](../../file-io/SetStreamPosition/), [Close](../../file-io/Close/), [$Failed](../../control-flow/$Failed/)

- Source: [`src/io/streams.c`](https://github.com/stblake/mathilda/blob/main/src/io/streams.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_streams.c`](https://github.com/stblake/mathilda/blob/main/tests/test_streams.c)

## Notes & additional examples

### Notes

- `StringToStream["string"]` opens an input stream over a copy of the string, as `InputStream["String", id]`.
- `Read`, `ReadList`, `ReadString`, `Skip`, `StreamPosition`, `SetStreamPosition` and `Close` work on it exactly as on a file stream; `Close` returns `"String"`.
- The id differs per call, so compare streams by handle, not by printed form.
- A non-string argument emits `StringToStream::string` and gives `$Failed`. Attributes: `Protected`.
