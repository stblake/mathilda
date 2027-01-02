# PutAppend

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PutAppend[expr, "filename"]`**

or expr \>\>\> "filename" appends expr to the end of the file, creating the file if it does not exist.

**`PutAppend[expr1, expr2, ..., "filename"]`**

appends a sequence of expressions, one per line.

<details>
<summary>Notes</summary>

PutAppend works the same as Put, except that it preserves any existing contents of the file rather than truncating them. expr \>\>\> filename is equivalent to expr \>\>\> "filename". Returns Null on success and $Failed if the file cannot be opened.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The second expression goes on a new line

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_putappend.m"]; PutAppend[y, "/tmp/mathilda_putappend.m"]; ReadList["/tmp/mathilda_putappend.m", String]
Out[1]= {"1 + x^2", "y"}
```

The operator form

```mathematica
In[2]:= Sin[z] >>> "/tmp/mathilda_putappend.m"; ReadList["/tmp/mathilda_putappend.m", Expression]
Out[2]= {1 + x^2, y, Sin[z]}
```

Get evaluates every line and returns the last value

```mathematica
In[3]:= Get["/tmp/mathilda_putappend.m"]
Out[3]= Sin[z]
```

Several expressions in one call

```mathematica
In[4]:= PutAppend[1, 2, 3, "/tmp/mathilda_putappend.m"]; Length[ReadList["/tmp/mathilda_putappend.m", String]]
Out[4]= 6
```

Keep a log of results in a loop

```mathematica
In[5]:= Put["/tmp/mathilda_putappend_log.m"]; Do[PutAppend[{k, k!}, "/tmp/mathilda_putappend_log.m"], {k, 4}]; ReadList["/tmp/mathilda_putappend_log.m"]
Out[5]= {{1, 1}, {2, 2}, {3, 6}, {4, 24}}
```

With only a name, nothing is added and nothing is lost

```mathematica
In[6]:= PutAppend["/tmp/mathilda_putappend_log.m"]; Length[ReadList["/tmp/mathilda_putappend_log.m"]]
Out[6]= 4
```

A missing file is created

```mathematica
In[7]:= DeleteFile["/tmp/mathilda_putappend_log.m"]; PutAppend[first, "/tmp/mathilda_putappend_log.m"]; Get["/tmp/mathilda_putappend_log.m"]
Out[7]= first
```

A file that cannot be written

```mathematica
In[8]:= Quiet[PutAppend[1, "/tmp/mathilda_no_such_directory/log.m"]]
Out[8]= $Failed
```

## Algorithm

readwrite.c - File I/O builtins (Get, Put).

Get reads Mathilda source from a file and evaluates each expression, returning the last value (used by the REPL bootstrap to load

```text
the internal .m initialization files).  Its argument is either a file
```

name or a context name ("Pkg`", "A`B`"); both are searched for along $Path (see readwrite_resolve), which Needs relies on.

Put writes one or more expressions to a file in InputForm so the

```text
output can be read back with Get.  The parser also recognises the
```

infix shorthand `expr >> "file"` and lowers it to `Put[expr, "file"]`.

## Implementation notes

**Algorithm.** `builtin_putappend` calls `put_common`, the function behind `Put`, with the `fopen`
mode `"a"`. The operating system then places every write at the end of the file, and a missing
file is created. The last argument is the destination; each argument before it is wrapped in
`InputForm`, printed with `expr_to_string` and followed by a newline. The parser turns
`expr >>> file` into the same call.

For an open `OutputStream` the text goes to that stream at its present position, exactly as with
`Put`, and the stream stays open.

**Data structures.** One string for each expression, freed after it is written.

**Complexity / limits.** The cost depends on the text added, not on the size of the file. If the
file does not end in a newline, the first expression continues its last line. The result is
`Null`; a file that cannot be opened gives `PutAppend::noopen` and `$Failed`. `Protected`.

- `Protected`.
- Creates the file if it does not exist; otherwise preserves prior contents and appends new lines.
- Returns `Null` on success and `$Failed` on I/O error.

**Attributes:** `Protected`.

## References

**See also:** [Put](../../file-io/Put/), [Protected](../../expression-information/Protected/), [Null](../../control-flow/Null/), [$Failed](../../control-flow/$Failed/)

- Source: [`src/readwrite.c`](https://github.com/stblake/mathilda/blob/main/src/readwrite.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)
- Tests: [`tests/test_readwrite.c`](https://github.com/stblake/mathilda/blob/main/tests/test_readwrite.c)

## Notes & additional examples

### Notes

`PutAppend[expr, "file"]`, or `expr >>> "file"`, writes `expr` as input text on a new line at the
end of the file, which is created if it does not exist. What is already there is kept; `Put`
replaces it.

The file is opened and closed on each call, so every result is on disk when the call ends. For
many small writes open the file once with `OpenAppend` and use `Write`.
