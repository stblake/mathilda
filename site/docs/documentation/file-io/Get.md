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

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Read an expression back

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_get.m"]; Get["/tmp/mathilda_get.m"]
Out[1]= 1 + x^2
```

The short form

```mathematica
In[2]:= << "/tmp/mathilda_get.m"
Out[2]= 1 + x^2
```

```mathematica
In[3]:= s = OpenWrite["/tmp/mathilda_get2.m"]; WriteString[s, "sq[n_] := n^2\ncube[n_] := n^3\nsq[2] + cube[2]\n"]; Close[s];
```

Every expression is evaluated; the last value is returned

```mathematica
In[4]:= Get["/tmp/mathilda_get2.m"]
Out[4]= 12
```

The definitions stay

```mathematica
In[5]:= {sq[5], cube[5]}
Out[5]= {25, 125}
```

The file is evaluated now, so present values are used

```mathematica
In[6]:= x = 3; Get["/tmp/mathilda_get.m"]
Out[6]= 10
```

File wrappers are accepted

```mathematica
In[7]:= Get[File["/tmp/mathilda_get2.m"]]
Out[7]= 12
```

A relative name is searched for along $Path

```mathematica
In[8]:= AppendTo[$Path, "/tmp"]; Get["mathilda_get2.m"]
Out[8]= 12
```

A binary file of definitions

```mathematica
In[9]:= DumpSave["/tmp/mathilda_get.mx", sq]; ClearAll[sq]; Get["/tmp/mathilda_get.mx"]; sq[7]
Out[9]= 49
```

An empty file gives Null

```mathematica
In[10]:= Put["/tmp/mathilda_get3.m"]; Get["/tmp/mathilda_get3.m"] === Null
Out[10]= True
```

A file that cannot be found

```mathematica
In[11]:= Quiet[Get["/tmp/mathilda_get_missing.m"]]
Out[11]= $Failed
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

**Algorithm.** `builtin_get` takes a string or `File["name"]` and calls `readwrite_get`.
`readwrite_resolve` finds the file. A name that ends in a backquote is a context: its
backquotes become `/`, and the endings `.m`, `/init.m` and `/Kernel/init.m` are tried in that
order (each followed by its second package extension), every one in all directories of `$Path`. Any other name
is tried as it stands and then, when it is relative, along `$Path`.

A file that starts with the MX signature goes to `mx_get`. Otherwise
`mathilda_run_file_as` (`src/loadmodule.c`) reads the whole file and alternates between
parsing one statement and evaluating it, so a definition is in force for the statements that
follow. It keeps the last value. While it runs, `$Input` and `$InputFileName` name the file. An
abort, a `Throw` or `Quit[]` ends the reading; after an abort or `Throw` the context state is
put back as it was.

**Data structures.** One buffer for the text and one expression for the last value.

**Complexity / limits.** Linear in the size of the file, apart from the evaluation itself. A
syntax error gives a message and the value `Null`. `Protected`.

- `Protected`.
- **`$Path` search.** A relative file name that does not open as given is
  looked for under each directory of `$Path` in turn. A context name ``"A`B`"``
  is tried as `A/B.m`, `A/B.wl`, `A/B/init.m`, `A/B/init.wl`,
  `A/B/Kernel/init.m`, `A/B/Kernel/init.wl` under each `$Path` directory.
  Absolute paths are used as given.
- `$Path` is an ordinary assignable list of directory strings, default
  `{".", $UserBaseDirectory, $BaseDirectory}`, each base directory followed by
  its `Applications` folder (`AppendTo[$Path, "dir"]`). Non-string and empty entries are skipped.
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

**See also:** [Needs](../../expression-information/Needs/), [Protected](../../expression-information/Protected/), [$Path](../../file-io/$Path/), [$Failed](../../control-flow/$Failed/), [Null](../../control-flow/Null/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/)

- Source: [`src/readwrite.c`](https://github.com/stblake/mathilda/blob/main/src/readwrite.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_alg_curves_nf.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_nf.c)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`Get["file"]` reads the expressions in a file, evaluates them in order, and returns the last
value. Each statement can take several lines; a statement ends with its line once its brackets
are closed.

- **Where it looks.** The name as given first, then, for a relative name, each directory of
  `$Path`. A context name such as `` "MyPackage`" `` is turned into a file name:
  `MyPackage.m`, `MyPackage/init.m` or `MyPackage/Kernel/init.m`. `Needs` does the same but
  loads a package only once.
- **Binary files.** MX files are recognised by their first bytes, whatever the extension. One
  made by `DumpSave` restores definitions; one made by `Export` gives the expression.
- **Errors.** A syntax error is reported and stops the reading; what came before has been
  evaluated. A missing file gives `Get::noopen` and `$Failed`.

Code in the file is run, so load only files you trust. To read data without evaluating it use
`Import`, `ReadString` or `ReadList` with a type such as `String`.
