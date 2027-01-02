# DumpSave

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DumpSave["file.mx", symbol]`**

saves the definitions of symbol -- values, attributes, options, messages -- in the binary MX format; Get\["file.mx"\] restores them.

**`DumpSave["file.mx", "context`"]`**

saves those of every symbol in a context.

**`DumpSave["file.mx", {spec1, spec2, ...}]`**

saves those of several symbols and contexts.

**`DumpSave["file.mx"]`**

saves those of every symbol defined in the session. Options: CompressionMethod -\> None | "ZLIB" | "ZSTD", CompressionLevel.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= f[x_] := x^2; f[1] = 3; DumpSave["/tmp/mathilda_f.mx", f]
Out[1]= {f}

In[2]:= ClearAll[f]; Get["/tmp/mathilda_f.mx"]; {f[1], f[5]}
Out[2]= {3, 25}
```

### Applications (10)

```mathematica
In[3]:= area[r_] := Pi r^2; area[w_, h_] := w h; area::usage = "area[r] or area[w, h]";
```

Gives the list of what was saved

```mathematica
In[4]:= DumpSave["/tmp/mathilda_dumpsave.mx", area]
Out[4]= {area}
```

The definitions are gone

```mathematica
In[5]:= ClearAll[area]; area[2]
Out[5]= area[2]
```

Rules and messages are back

```mathematica
In[6]:= Get["/tmp/mathilda_dumpsave.mx"]; {area[2], area[2, 5], area::usage}
Out[6]= {4 Pi, 10, "area[r] or area[w, h]"}
```

```mathematica
In[7]:= fib[n_] := fib[n] = fib[n - 1] + fib[n - 2]; fib[1] = fib[2] = 1; fib[100]
Out[7]= 354224848179261915075
```

Several symbols in one file

```mathematica
In[8]:= DumpSave["/tmp/mathilda_dumpsave2.mx", {area, fib}]
Out[8]= {area, fib}
```

Remembered values are definitions, so they are kept

```mathematica
In[9]:= ClearAll[fib]; Get["/tmp/mathilda_dumpsave2.mx"]; Length[DownValues[fib]]
Out[9]= 101
```

```mathematica
In[10]:= m[1] = "saved"; DumpSave["/tmp/mathilda_dumpsave3.mx", m]; ClearAll[m];
```

Loading adds to the definitions that are there

```mathematica
In[11]:= m[1] = "new"; m[2] = "kept"; Get["/tmp/mathilda_dumpsave3.mx"]; {m[1], m[2]}
Out[11]= {"saved", "kept"}
```

A smaller file

```mathematica
In[12]:= DumpSave["/tmp/mathilda_dumpsave4.mx", fib, CompressionMethod -> "ZLIB"]
Out[12]= {fib}
```

## Algorithm

mx_defs.c -- DumpSave, and installing what it saved.

A definitions file is an ordinary MX stream of one expression

```text
    List[List["ctx`", ...], record, record, ...]
    record = List[symbol, attributes, options, docstring, numericq,
                  own, down, sub, up, format, n, messages, defaults]
    each of the last eight = List[List[pattern, replacement, flags], ...]
```

with the contexts the user asked for by name, and the rules as the symbol table holds them rather than as DownValues lists them: whether a rule was made by := and which of its conditions stood on the right are kept in

```text
`flags` (1 delayed, 2 * the number of such conditions).
```

Loading adds to what is there, as reading the definitions in from source would: a rule replaces one with the same left-hand side and leaves others, attributes are added, options and messages are replaced. Protection does not stop it; Locked does. The whole file is checked before the first change.

Rules the kernel's own .m files installed (Rule.library) are never saved: the kernel that loads the file has its own.

## Implementation notes

**Algorithm.** `builtin_dump_save` turns each requested symbol into a *record*, an ordinary expression `{symbol, attributes, options, docstring, numeric flag, own, down, sub, up, format, N values, messages, defaults}`, and hands the list of records to the MX encoder that `Export` uses. Rules are taken as the symbol table holds them, `{pattern, replacement, flags}`, where the flags record whether `:=` made the rule and how many of its conditions stood on the right-hand side; `Definition` therefore prints the same text after a round trip. Messages and default values are stored by the system as rules of `MessageName` and `Default`, and the ones that belong to the symbol are picked out of those lists. A context is one pass over the symbol table. Rules that Mathilda's own library files installed are never saved.

`Get` recognises the file by its first eight bytes. The whole file is decoded and the shape of every record checked before the first definition changes. When a symbol has no rules of a kind yet, the saved ones are appended in their saved order (`symtab_restore_list_begin`) instead of being placed one by one. That keeps two patterns that cover each other from changing places, and makes loading linear in the number of rules: 4000 pattern rules take 3 ms, where placing each took 2.6 s.

**Data structures.** Records are plain expressions that share the symbol table's own pattern and replacement nodes by reference count, so nothing is copied to save it. The file is described in `docs/design/mx_format.md`: a 64-byte header, a table of symbol names, a postfix stream of nodes, and large numeric buffers in sections of their own, in checksummed blocks of at most 4 MiB.

**Complexity / limits.** Saving and loading are linear in the size of the definitions. Loading onto a symbol that already has different rules places each rule by generality as usual. Streams and loaded foreign functions mean nothing in another process. A loaded name such as `x$12` moves `$ModuleNumber` past 12, so a later `Module` cannot make the same symbol. `HoldRest`, `Protected`.

- `HoldRest`, `Protected`.
- Restoring adds to existing definitions: a rule replaces one with the same
  left-hand side and leaves others. Clear the symbol first for an exact copy.
- A `Protected` symbol is restored; a `Locked` one is left alone with
  `Get::locked`.
- Restoring a context puts it on `$Packages` and `$ContextPath`. A package's
  private context is saved only when it is named too.
- Definitions the system itself made are not saved.

**Attributes:** `HoldRest`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [Null](../../control-flow/Null/), [HoldRest](../../expression-information/HoldRest/), [Protected](../../expression-information/Protected/), [Locked](../../expression-information/Locked/), [$Packages](../../expression-information/$Packages/), [$ContextPath](../../scoping-constructs/$ContextPath/)

- Y. Collet, *xxHash: fast digest algorithm*, XXH64 specification (the block checksum).
- Source: [`src/sciio/mx_defs.c`](https://github.com/stblake/mathilda/blob/main/src/sciio/mx_defs.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_mx.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mx.c)

## Notes & additional examples

### Notes

`DumpSave["file.mx", symbol]` saves everything a symbol means: its values of every
kind, attributes, options, default values, messages and usage. The second argument
can also be a context such as `` "MyPackage`" ``, or a list of symbols and contexts;
without it, every symbol defined in the session is saved and the result is `True`.
Restore the definitions with `Get`.

**Loading adds.** A restored rule replaces one with the same left-hand side and
leaves the others; attributes are added; options and messages are replaced. Use
`ClearAll` first for an exact copy. A `Protected` symbol is restored all the same, a
`Locked` one is left alone with `Get::locked`.

**Packages.** A package's private context is saved only when it is named too:
`` DumpSave["p.mx", {"MyPackage`", "MyPackage`Private`"}] ``. Loading the file puts the
named contexts on `$Packages` and `$ContextPath`.

To save a *value* rather than definitions, use `Export["file.mx", expr]`. Loading a
definitions file installs code, so load only files you trust. The tutorial *Saving
expressions and definitions* goes through all of this.
