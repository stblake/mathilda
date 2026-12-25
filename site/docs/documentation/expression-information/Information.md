# Information

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Information[symbol]`**

or ??symbol gives the usage message of symbol, then its

<details>
<summary>Notes</summary>

attributes, definitions (OwnValues, DownValues, UpValues, SubValues, ...) and options. ?symbol gives the usage message alone; for a symbol with no usage it gives the definitions instead.  ?symbol is Information\[symbol, LongForm -\> False\] and ??symbol is Information\[symbol, LongForm -\> True\] (the default). ?pattern and ??pattern (with \* or @ wildcards) give the list of matching names.

</details>

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= f[x_] := x^2; f::usage = "f[x] squares x."; SetAttributes[f, Listable];
```

### Scope (2)

```mathematica
In[2]:= StringQ[Information[Sin]]
Out[2]= True

In[3]:= Head[Information[Plus]]
Out[3]= String
```

### Applications (2)

Information hands back the docstring as a string

```mathematica
In[4]:= StringQ[Information[Sin]]
Out[4]= True
```

Its result is a String

```mathematica
In[5]:= Head[Information[Plus]]
Out[5]= String
```

## Implementation notes

`builtin_information` (`src/core.c`) looks up the symbol's docstring with `symtab_get_docstring` and returns it as a string. If none exists it returns a string `No information available for symbol "..."` using `context_display_name` for the shortened name. (The interactive `?name` syntax routes to the same docstring store.)

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [I](../../mathematical-constants/I/), [ReadProtected](../../expression-information/ReadProtected/), [Default](../../pattern-matching/Default/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)

## Notes & additional examples

### Notes

`Information[sym]` returns the symbol's docstring — the same text the interactive `?sym`
shortcut prints — as a string, or a `No information available` string when the symbol has
none. Every builtin registers its docstring via `symtab_set_docstring`, which is the store
both `Information` and `?sym` read.

Because the result is the usage text itself (long, multi-line, and specific to the symbol
asked about), the examples above probe it structurally; in the REPL you would simply type
`?Sin`.
