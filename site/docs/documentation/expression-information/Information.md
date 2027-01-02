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

## Examples (11)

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

### Applications (8)

The usage message, then the definitions

```mathematica
In[4]:= square[x_] := x^2; square::usage = "square[x] gives the square of x."; StringSplit[Information[square], "\n"]
Out[4]= {"square[x] gives the square of x.", "square[x_] := x^2"}
```

The usage message alone

```mathematica
In[5]:= StringJoin[Information[square, LongForm -> False], ""]
Out[5]= "square[x] gives the square of x."
```

The result is a string

```mathematica
In[6]:= Head[Information[Sin]]
Out[6]= String
```

The start of the text for a builtin function

```mathematica
In[7]:= StringTake[Information[EvenQ, LongForm -> False], 11]
Out[7]= "EvenQ[n] gi"
```

A pattern gives the list of matching names

```mathematica
In[8]:= Take[Information["Bessel*"], 3]
Out[8]= {"BesselFilterModel", "BesselI", "BesselJ"}
```

How many names end in Integrate?

```mathematica
In[9]:= Length[Information["*Integrate"]]
Out[9]= 2
```

Without a usage message the definitions are shown

```mathematica
In[10]:= cube[x_] := x^3; StringJoin[Information[cube], ""]
Out[10]= "cube[x_] := x^3"
```

Nothing is known about this symbol

```mathematica
In[11]:= StringContainsQ[Information[noSuchName], "No information"]
Out[11]= True
```

## Implementation notes

**Algorithm.** `builtin_information` takes a symbol or a string.

- If the name contains `*` or `@`, the call is passed to `Names`, and the list of matches is returned. No
  match gives the message `Information::nomatch`.
- Otherwise the documentation string is looked up with `symtab_get_docstring`. In the long form, the text of
  `render_definitions` follows: attributes, rules and options. In the short form the definitions
  are used only if there is no documentation string.
- If both are missing, the result is a sentence saying that no information is available.

A name in the context of a library package that is loaded on demand causes the package to be loaded first
(`mathilda_lazy_context_touch`). Internal values of system constants are not shown as definitions.

**Complexity / limits.** One hash lookup, or a scan of all names for a pattern. The input `?name` uses the same function. Attributes
are `HoldAll` and `Protected`, so a symbol with a value can be asked about directly.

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

### Options

| option | default | meaning |
|---|---|---|
| `LongForm` | `True` | `True`: usage, attributes, definitions and options; `False`: the usage message, or the definitions if there is none |

### Notes

In an interactive session type `?name` for the short form and `??name` for the long form.
`?Bessel*` lists the names that match; `*` stands for any characters and `@` for lowercase
letters. The long form ends with the same text that `Definition[name]` shows.

Set the description of your own function with `f::usage = "..."`. The string functions in the examples
are there only to show the text as an ordinary string.
