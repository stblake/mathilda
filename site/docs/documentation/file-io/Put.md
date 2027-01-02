# Put

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Put[expr, "filename"]`**

or expr \>\> "filename" writes expr to the file, replacing any prior contents.

**`Put[expr1, expr2, ..., "filename"]`**

writes a sequence of expressions to the file, each followed by a newline.

**`Put["filename"]`**

creates an empty file with the specified name (or truncates an existing one).

<details>
<summary>Notes</summary>

expr \>\> "filename" is equivalent to Put\[expr, "filename"\]; the bare-word form expr \>\> filename is equivalent to expr \>\> "filename". Returns Null on success and $Failed if the file cannot be opened.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Write an expression and read it back

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_put.m"]; Get["/tmp/mathilda_put.m"]
Out[1]= 1 + x^2
```

The operator form; the old contents are gone

```mathematica
In[2]:= {a, "text", 1/3} >> "/tmp/mathilda_put.m"; ReadString["/tmp/mathilda_put.m"]
Out[2]= "{a, \"text\", 1/3}\n"
```

Several expressions, one on each line

```mathematica
In[3]:= Put[a + b, Sin[c], {1, 2}, "/tmp/mathilda_put.m"]; ReadList["/tmp/mathilda_put.m", String]
Out[3]= {"a + b", "Sin[c]", "{1, 2}"}
```

Read all of them; Get would return only the last

```mathematica
In[4]:= ReadList["/tmp/mathilda_put.m", Expression]
Out[4]= {a + b, Sin[c], {1, 2}}
```

The value is written, not the input

```mathematica
In[5]:= n = 10; Put[n!, "/tmp/mathilda_put.m"]; ReadString["/tmp/mathilda_put.m"]
Out[5]= "3628800\n"
```

Hold keeps an expression unevaluated

```mathematica
In[6]:= Put[Hold[n!], "/tmp/mathilda_put.m"]; ReadString["/tmp/mathilda_put.m"]
Out[6]= "Hold[Factorial[n]]\n"
```

With only a name, an empty file is made

```mathematica
In[7]:= Put["/tmp/mathilda_put.m"]; FileSize["/tmp/mathilda_put.m"]
Out[7]= 0
```

An open stream is written to and stays open

```mathematica
In[8]:= out = OpenWrite["/tmp/mathilda_put.m"]; Put[a, out]; Put[b, out]; Close[out]; ReadList["/tmp/mathilda_put.m", String]
Out[8]= {"a", "b"}
```

File wrappers are accepted

```mathematica
In[9]:= Put[1, File["/tmp/mathilda_put.m"]]; Get["/tmp/mathilda_put.m"]
Out[9]= 1
```

A file that cannot be written

```mathematica
In[10]:= Quiet[Put[1, "/tmp/mathilda_no_such_directory/put.m"]]
Out[10]= $Failed
```

## Options & behaviour

### Parser notes

- `>>` has a low precedence (`30`) — below `Set`/`SetDelayed` (`40`) and above `CompoundExpression` (`10`). `a + b >> "f"` therefore parses as `Put[a + b, "f"]`.
- The bare-word filename accepts identifier characters plus `.`, `/`, `\`, `-`, `_`, `~`, and `$`.

**Wave 4 G8.** `Put[e, File["f"]]` and `PutAppend[e, File["f"]]` are accepted, and `::noopen` goes through the message funnel (Quiet silences it, Check sees it).

**Wave 5 G8.** The destination may be an open `OutputStream`: `Put[1 + x, s]` writes `1 + x` and a newline to the stream, which stays open. A closed stream is `Put::openx` and `$Failed`.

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

**Algorithm.** `builtin_put` and `builtin_putappend` share `put_common`; they differ in the mode
given to `fopen`, `"w"` or `"a"`. The last argument is the destination, a string or
`File["name"]`. Every argument before it is wrapped in `InputForm`, printed with
`expr_to_string`, and written with a newline. With no other argument the loop does nothing and an
empty file is left. The parser turns `expr >> file` into the same call.

When the destination is an `OutputStream`, `stream_by_handle` finds the open file. The text is
written there and flushed, and the stream stays open. In that case `Put` and `PutAppend` do
the same.

**Data structures.** One string for each expression, freed after it is written.

**Complexity / limits.** Linear in the size of the output. The result is `Null`. A file that cannot
be opened gives `Put::noopen`, a closed stream `Put::openx`, both with the value `$Failed`. The
file is written in place, so an interruption can leave part of it. `Protected`.

- `Protected`.
- The last argument must be a string; it is interpreted as a filename.
- Each `expr_i` is rendered with the standard printer (the same form used at the REPL) and followed by a single `\n`.
- Truncates the file before writing — preserves nothing from a prior `Put`/`PutAppend`.
- Returns `Null` on success and `$Failed` on I/O error.

**Attributes:** `Protected`.

## References

**See also:** [Get](../../file-io/Get/), [Protected](../../expression-information/Protected/), [PutAppend](../../file-io/PutAppend/), [Null](../../control-flow/Null/), [$Failed](../../control-flow/$Failed/), [Set](../../assignment-and-rules/Set/), [SetDelayed](../../assignment-and-rules/SetDelayed/), [CompoundExpression](../../assignment-and-rules/CompoundExpression/)

- Source: [`src/readwrite.c`](https://github.com/stblake/mathilda/blob/main/src/readwrite.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

`Put[expr, "file"]`, or `expr >> "file"`, writes `expr` as input text, replacing what was in the
file. The directory must exist. `PutAppend`, or `>>>`, adds to the file instead.

The text form is readable and can be edited, and `Get` reads it back. For large data or exact
machine numbers use `Export["file.mx", expr]`. To save the definitions of a function use
`DumpSave`, since `Put[f, "file"]` writes only the name `f`. To write plain text without
quotes use `WriteString` or `Export`.
