# Skip

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Skip[stream, type]`**

skips one object of the given type (as Read would read it) in an input stream.

**`Skip[stream, type, n]`**

skips n objects.  Returns Null, or EndOfFile if the stream ends first.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

A stream of numbers

```mathematica
In[1]:= s = StringToStream["10 20 30 40 50"];
```

Read one

```mathematica
In[2]:= Read[s, Number]
Out[2]= 10
```

Skip the next; Null on success

```mathematica
In[3]:= Skip[s, Number]
```

So the next read sees the third

```mathematica
In[4]:= Read[s, Number]
Out[4]= 30
```

Skipping past the end gives EndOfFile

```mathematica
In[5]:= Skip[s, Number, 5]
Out[5]= EndOfFile
```

Skip a whole record

```mathematica
In[6]:= Close[s]; t = StringToStream["line1\nline2\nline3"]; Skip[t, Record]; Read[t, Record]
Out[6]= "line2"
```

Close the stream

```mathematica
In[7]:= Close[t]
Out[7]= "String"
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

**Algorithm.** `builtin_skip` builds a `Read[src, type, opts...]` call from its arguments (any trailing options pass through) and calls `builtin_read` on it up to `n` times (default 1), discarding each result. It stops early and returns `EndOfFile` or `$Failed` when `Read` does; otherwise it returns `Null`. A bignum count reads until the end; a negative count, or a call `Read` rejects, leaves `Skip` unevaluated.

**Data structures.** No state of its own: it advances the same `Stream` read position that `Read` uses.

**Complexity / limits.** n reads, each the cost of one `Read` of that type. Because it delegates to `Read`, it accepts every type `Read` does (`Number`, `Word`, `Record`, `Character`, `String`, `Expression`, ...) and the same separator options.

**Attributes:** `Protected`.

## References

**See also:** [Read](../../file-io/Read/), [Null](../../control-flow/Null/), [EndOfFile](../../file-io/EndOfFile/), [Protected](../../expression-information/Protected/)

- Source: [`src/io/read.c`](https://github.com/stblake/mathilda/blob/main/src/io/read.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_streams.c`](https://github.com/stblake/mathilda/blob/main/tests/test_streams.c)

## Notes & additional examples

### Notes

- `Skip[stream, type]` reads and discards one object exactly as `Read` would read it; `Skip[stream, type, n]` skips `n`.
- It returns `Null`, or `EndOfFile` if the stream ends first.
- Options such as `RecordSeparators` and `WordSeparators` are passed through to `Read`.
- Attributes: `Protected`.
