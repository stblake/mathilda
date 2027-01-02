# Symbol

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Symbol["name"]`**

refers to the symbol with the specified name, creating it in $Context if none yet exists.

<details>
<summary>Notes</summary>

All symbols, whether explicitly entered using Symbol or not, have head Symbol; x\_Symbol matches any symbol. The name string may contain letters, letter-like forms, or digits but must not start with a digit. A backtick (\`) separates context prefixes; a leading backtick makes the name relative to the current context $Context. Attributes: Protected.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= Symbol["x"]
Out[1]= x

In[2]:= Head[%]
Out[2]= Out

In[3]:= {f[x], f["x"], f[2]} /. f[s_Symbol] :> g[s]
Out[3]= {g[x], f["x"], f[2]}

In[4]:= Symbol["a`x"]
Out[4]= a`x
```

### Applications (9)

The symbol with a given name

```mathematica
In[5]:= Symbol["x"]
Out[5]= x
```

Make a series of variables

```mathematica
In[6]:= Table[Symbol["a" <> ToString[i]], {i, 4}]
Out[6]= {a1, a2, a3, a4}
```

The symbol evaluates as usual

```mathematica
In[7]:= x1 = 10; Symbol["x1"] + 1
Out[7]= 11
```

The head of every symbol

```mathematica
In[8]:= Head[y]
Out[8]= Symbol
```

As a pattern: all symbols in an expression

```mathematica
In[9]:= Cases[a + 2 b + f[c], _Symbol, Infinity]
Out[9]= {a, b, c}
```

The variables of an expression, without repetition

```mathematica
In[10]:= Union[Cases[x^2 + y Sin[z] + x, _Symbol, Infinity]]
Out[10]= {x, y, z}
```

In a definition

```mathematica
In[11]:= kind[_Symbol] := "symbol"; kind[_] := "other"; {kind[t], kind[3], kind[t + 1]}
Out[11]= {"symbol", "other", "other"}
```

A name with a context

```mathematica
In[12]:= Symbol["geometry`area"]
Out[12]= geometry`area
```

A string that is not a valid name gives a message

```mathematica
In[13]:= Check[Symbol["2x"], "not a name"]
Out[13]= "not a name"
```

## Options & behaviour

- A name ending in a backtick is a context, not a symbol: `Symbol["`"]` issues `Symbol::symname` (audit Symbol#1).

## Implementation notes

**Algorithm.** `builtin_symbol` accepts one string. `symbol_name_is_valid` checks it: each part between backquotes
must start with a letter or `$` and continue with letters, digits or `$`. Characters outside ASCII count as
letters. A leading backquote makes the name relative to the current context, and a name that ends in a backquote is
rejected. An invalid name gives the message `Symbol::symname`.

A valid name is passed to `context_resolve_name`, which applies `$Context` and `$ContextPath` in the same way as the parser
does. The function returns a symbol node, and the evaluator then replaces it by its value if it has one.

**Head.** `Head` returns `Symbol` for every symbol node, and the matcher compares that head for the pattern `_Symbol`.

**Complexity / limits.** Linear in the length of the name, plus one table lookup for each context. Attributes:
`Locked`, `Protected`.

- `Protected`.
- Every expression's `Head` matches `Symbol` for symbols; `x_Symbol` patterns therefore match any symbol.
- The string must satisfy the standard symbol-name syntax: each segment (separated by backticks) starts with a letter or `$`, followed by letters, digits, or `$`.
- A leading backtick (`Symbol["\`x"]`) makes the name relative to the current `$Context`. An embedded backtick (`Symbol["a\`x"]`) is treated as an absolutely-qualified name. A bare name is resolved through the standard `$Context` / `$ContextPath` rules.
- Invalid names emit `Symbol::symname` to `stderr` and leave the call unevaluated; non-string arguments also leave the call unevaluated.

**Attributes:** `Locked`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Head](../../structural-manipulation/Head/), [$Context](../../scoping-constructs/$Context/), [$ContextPath](../../scoping-constructs/$ContextPath/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_findmin_dogleg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin_dogleg.c)
- Tests: [`tests/test_findmin_methods.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin_methods.c)

## Notes & additional examples

### Notes

`Symbol["name"]` gives the symbol with that name and creates it if necessary. A name consists of letters, digits
and `$` and does not start with a digit. Without a context, the name is looked up in `$Context` and
`$ContextPath`, as for typed input. `SymbolName` is the opposite conversion.

`Symbol` is also the head of all symbols, so `_Symbol` matches any symbol. For numbered variables,
indexed objects such as `a[1]` are usually simpler than generated names.
