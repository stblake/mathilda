# Get

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Get["filename"]`**

reads expressions from a file, evaluates them in order, and returns the last result.

**`Get["context`"]`**

reads the file holding the package context\`: "A\`B\`" is looked for as A/B.m, A/B.wl, A/B/init.m, A/B/init.wl, A/B/Kernel/init.m, A/B/Kernel/init.wl under each directory of $Path in turn. A relative file name that does not open as given is also searched for along $Path.

<details>
<summary>Notes</summary>

Expressions are separated by a newline or a semicolon; a trailing ; is not required. A line break inside (), \[\], {} or \<||\> is insignificant, so one expression may span lines. Returns $Failed (with Get::noopen) if the file cannot be opened. It is conventional to use names ending in .m for files containing Mathilda input.

</details>

## Examples (2)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (2)

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_demo.m"]

In[2]:= Get["/tmp/mathilda_demo.m"]
Out[2]= 1 + x^2
```

## Options & behaviour

**Wave 4 G8.** A file is read one statement per line, as the reference reads it: a top-level line break after a complete expression ends the statement, so the lines `5` and `-3` are two statements (Get gives -3), not `5 - 3`. An incomplete line (open bracket, trailing operator) continues onto the next. `Get[File["f"]]` is accepted, and a directory is `Get::noopen` and `$Failed` (it used to read as an empty file).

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

**Algorithm.** `builtin_get` reads a Mathilda source file and evaluates it expression by expression, returning the last value. It opens the file (`Get::noopen` + `$Failed` on failure), slurps the entire contents into a `malloc`'d buffer, then walks the buffer with the parser's `parse_next_expression(&ptr)` — the same Pratt parser used by the REPL — `evaluate`ing each parsed expression and keeping the last non-`NULL` result (defaulting to `Null` for an empty file). Parsing stops when `parse_next_expression` returns `NULL` at end-of-input. This is the mechanism `init.m` uses to load the internal `.m` bootstrap files. `ATTR_PROTECTED`.

- `Protected`.
- **`$Path` search.** A relative file name that does not open as given is
  looked for under each directory of `$Path` in turn. A context name ``"A`B`"``
  is tried as `A/B.m`, `A/B.wl`, `A/B/init.m`, `A/B/init.wl`,
  `A/B/Kernel/init.m`, `A/B/Kernel/init.wl` under each `$Path` directory.
  Absolute paths are used as given.
- `$Path` is an ordinary assignable list of directory strings, default `{"."}`
  (`AppendTo[$Path, "dir"]`). Non-string and empty entries are skipped.
- Returns `$Failed`, with `Get::noopen` (Quiet/Check-aware), if the file cannot
  be found or opened.
- **Syntax errors.** At a syntax error `Get` emits `Syntax::sntx` (with the
  offending text and its line number), stops reading, and returns `Null`.
  The statements before the error keep their effect. The message goes through
  the funnel, so `Quiet` and `Check` see it, and the parser's own diagnostics
  are not printed as well. The statement-splitting rules, including
  `lhs := rhs;/; cond` on one line, are in `docs/spec/operators.md`.
- Used by the REPL bootstrap to load `src/internal/init.m` (and the rules it pulls in).
- Files conventionally end with `.m`.

**Attributes:** `Protected`.

## References

**See also:** [Needs](../../expression-information/Needs/), [$Path](../../file-io/$Path/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/)

- Source: [`src/readwrite.c`](https://github.com/stblake/mathilda/blob/main/src/readwrite.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_crc_corpus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_crc_corpus.c)
- Tests: [`tests/test_expand_internal_overflow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_expand_internal_overflow.c)

## Notes & additional examples

### Notes

`Get["file"]` reads the expressions in a file, evaluates them in order, and returns the last result.
