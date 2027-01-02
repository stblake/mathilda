# SymbolName

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SymbolName[symbol]`**

gives the name of symbol as a string, with any context prefix removed.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= {SymbolName[Global`foo], SymbolName[System`Plus]}
Out[1]= {"foo", "Plus"}
```

### Applications (9)

The name as a string

```mathematica
In[2]:= SymbolName[xyz]
Out[2]= "xyz"
```

A builtin symbol

```mathematica
In[3]:= SymbolName[Sin]
Out[3]= "Sin"
```

The context is not part of the name

```mathematica
In[4]:= SymbolName[Global`foo]
Out[4]= "foo"
```

Context gives the other part

```mathematica
In[5]:= {Context[Sin], SymbolName[Sin]}
Out[5]= {"System`", "Sin"}
```

The name of a variable that has a value

```mathematica
In[6]:= x = 5; SymbolName[Unevaluated[x]]
Out[6]= "x"
```

Derive one symbol from another

```mathematica
In[7]:= Symbol[SymbolName[abc] <> "2"]
Out[7]= abc2
```

Print a variable together with its name

```mathematica
In[8]:= SetAttributes[show, HoldFirst]; show[v_] := SymbolName[Unevaluated[v]] <> " = " <> ToString[v]; rate = 3/2; show[rate]
Out[8]= "rate = 3/2"
```

Sort symbols without regard to case

```mathematica
In[9]:= SortBy[{beta, Alpha, gamma}, ToLowerCase @* SymbolName]
Out[9]= {Alpha, beta, gamma}
```

Only symbols have a name

```mathematica
In[10]:= Check[SymbolName[a + b], "not a symbol"]
Out[10]= "not a symbol"
```

## Implementation notes

**Algorithm.** `builtin_symbolname` takes one argument. If it is a symbol, the function finds the last backquote in the
symbol's full name with `strrchr` and returns the text after it as a string. Names without a backquote, as the symbols of the `System` and
`Global` contexts are stored, are returned whole.

An argument that is not a symbol gives the message `SymbolName::sym` and the call stays unevaluated. A wrong number of arguments is
reported by `builtin_arg_error`.

**Data structures.** Symbol names are interned strings in the symbol table. The result is a new string.

**Complexity / limits.** Linear in the length of the name. The argument is evaluated in the normal way, because the function has no hold
attribute. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_groebner_logpart.c`](https://github.com/stblake/mathilda/blob/main/tests/test_groebner_logpart.c)

## Notes & additional examples

### Notes

`SymbolName[s]` gives the name of the symbol `s` as a string, without its context. The argument is evaluated first, so
a symbol with a value must be protected with `Unevaluated`. `ToString[s]` may include the context when the
symbol is not visible on `$ContextPath`; `SymbolName` never does.
