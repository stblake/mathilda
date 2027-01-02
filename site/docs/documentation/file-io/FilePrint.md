# FilePrint

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FilePrint["file"]`**

prints out the raw textual contents of file.

**`FilePrint["file", n]`**

prints out the first n raw textual lines of file.

**`FilePrint["file", -n]`**

prints out the last n raw textual lines of file.

**`FilePrint["file", m;;n]`**

prints out lines m through n of file.

**`FilePrint["file", m;;n;;s]`**

prints out lines m through n of file in steps of s; s may be negative to walk the range backwards.

<details>
<summary>Notes</summary>

FilePrint returns Null on success and $Failed if the file cannot be opened. Negative indices inside the Span count from the end of the file (-1 is the last line).

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

```mathematica
In[1]:= Export["/tmp/mathilda_fileprint.txt", "one\ntwo\nthree\nfour"];
```

Prints all four lines and returns Null

```mathematica
In[2]:= FilePrint["/tmp/mathilda_fileprint.txt"]
```

Prints the first two lines: one, two

```mathematica
In[3]:= FilePrint["/tmp/mathilda_fileprint.txt", 2]
```

Prints the last line: four

```mathematica
In[4]:= FilePrint["/tmp/mathilda_fileprint.txt", -1]
```

Prints lines 2 to 3: two, three

```mathematica
In[5]:= FilePrint["/tmp/mathilda_fileprint.txt", 2 ;; 3]
```

Prints the lines in reverse order

```mathematica
In[6]:= FilePrint["/tmp/mathilda_fileprint.txt", -1 ;; 1 ;; -1]
```

The text is printed, not returned

```mathematica
In[7]:= FilePrint["/tmp/mathilda_fileprint.txt", 2] === Null
Out[7]= True
```

To get the lines as strings, use ReadList

```mathematica
In[8]:= ReadList["/tmp/mathilda_fileprint.txt", String, 2]
Out[8]= {"one", "two"}
```

See exactly what Put wrote, quotes included

```mathematica
In[9]:= Put[{x^2, "text"}, "/tmp/mathilda_fileprint.m"]; FilePrint["/tmp/mathilda_fileprint.m"]
```

A file that cannot be opened

```mathematica
In[10]:= Quiet[FilePrint["/tmp/mathilda_fileprint_missing.txt"]]
Out[10]= $Failed
```

## Implementation notes

**Algorithm.** `builtin_fileprint` gets the path with `file_arg_path` (a string or `File["name"]`,
a leading `~` expanded) and reads the whole file into one buffer with `fileprint_slurp`. A file
that cannot be opened gives `FilePrint::noopen` and `$Failed`. `fileprint_split_lines` records
the start and length of each line. `fileprint_decode_selector` turns the second argument into
a start, an end and a step: `n` is the first `n` lines, `-n` the last `n`, and a `Span` a range,
in which negative positions count from the end and `All` means the natural end point.
`fileprint_emit` then writes the chosen lines with `fwrite`.

**Data structures.** The file buffer and an array of `LineSpan {start, len}`; no line is copied.

**Complexity / limits.** Linear in the size of the file, all of which is read even to print one
line. Bytes pass through unchanged, including zero bytes and text that is not UTF-8. A newline
is added when the last line printed has none. A selector of another type, or a zero step,
leaves the call unevaluated. `Protected`.

- `Protected`.
- Bytes pass through verbatim via `fwrite`, including embedded NULs and non-UTF-8 sequences.
- Lines are 1-indexed; negative indices inside the `Span` count from the end (`-1` is the last line).
- `All` may appear in any `Span` slot (`All;;-1`, `1;;All;;2`, ...) and resolves to that slot's natural endpoint.
- A positive integer larger than the file's line count clamps to "print everything"; the same applies to `-n`.
- When the file's final line lacks a trailing `\n` and the selection actually emits it, `FilePrint` adds one so the next REPL prompt isn't appended to the file content.
- Bad selectors (zero step, wrong types, wrong arity) leave the call unevaluated rather than producing partial output.
- Returns `Null` on success and `$Failed` (with a `FilePrint::noopen` diagnostic, through the message funnel, so `Quiet` silences it and `Check` sees it) when the file cannot be opened.
- `File["file"]` (and a leading `~`) is accepted; a bignum count `n` prints every line.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Span](../../structural-manipulation/Span/), [All](../../expression-information/All/), [Null](../../control-flow/Null/), [$Failed](../../control-flow/$Failed/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

`FilePrint` copies the text of a file to the terminal. Nothing is parsed or evaluated. Since
the value is `Null`, the printed text does not appear as an output above; the notes say what
is printed.

- A count larger than the number of lines prints the whole file.
- In `m ;; n ;; s`, negative positions count from the end and a negative step goes backwards.
- To use the contents in a computation: `ReadString` for the whole text, `ReadList` with
  `String` for the lines, `Get` to evaluate them.
