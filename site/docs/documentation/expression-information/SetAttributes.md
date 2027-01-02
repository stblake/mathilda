# SetAttributes

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SetAttributes[s, attr]`**

sets the attributes for s.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The function now threads over lists

```mathematica
In[1]:= SetAttributes[f, Listable]; f[{1, 2, 3}]
Out[1]= {f[1], f[2], f[3]}
```

Arguments are sorted

```mathematica
In[2]:= SetAttributes[g, Orderless]; g[3, 1, 2]
Out[2]= g[1, 2, 3]
```

Several attributes at once

```mathematica
In[3]:= SetAttributes[h, {Flat, OneIdentity}]; h[a, h[b, c]]
Out[3]= h[a, b, c]
```

The attributes that are now set

```mathematica
In[4]:= Attributes[h]
Out[4]= {Flat, OneIdentity}
```

New attributes are added to the old ones

```mathematica
In[5]:= SetAttributes[h, Orderless]; Attributes[h]
Out[5]= {Flat, OneIdentity, Orderless}
```

Several symbols at once

```mathematica
In[6]:= SetAttributes[{p, q}, HoldAll]; {p[1 + 1], q[2 + 2]}
Out[6]= {p[1 + 1], q[2 + 2]}
```

Holding lets a function change the variables it is given

```mathematica
In[7]:= SetAttributes[swap, HoldAll]; swap[x_, y_] := ({x, y} = {y, x};); u = 1; v = 2; swap[u, v]; {u, v}
Out[7]= {2, 1}
```

The symbol can be given by its name

```mathematica
In[8]:= SetAttributes["r", NumericFunction]; NumericQ[r[2]]
Out[8]= True
```

## Implementation notes

**Algorithm.** `builtin_set_attributes` and `builtin_clear_attributes` share the driver
`attr_set_or_clear`. It first checks every target (a symbol or a string) and then every
attribute name (`attr_spec_valid`), so a call with one bad name changes nothing. The messages
are `SetAttributes::sym` and `SetAttributes::attnf`; the call then stays unevaluated. For each
target `set_attributes_for_symbol` refuses a `Locked` symbol with `Attributes::locked`, and
otherwise `add_single_attribute` sets the bits that are missing.

**Data structures.** Names are converted to bits by `string_to_attribute` and stored in the
attribute field of the symbol's `SymbolDef`. `HoldAll` is the pair of bits for `HoldFirst` and
`HoldRest`. A real change moves the rule epoch forward, so cached evaluations that used the
symbol are discarded.

**Complexity / limits.** Proportional to the number of symbols times the number of attributes.
Attributes: `HoldFirst`, `Protected`.

**Attributes:** `HoldFirst`, `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_assoc_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_ops.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_clearall_remove_protect.c`](https://github.com/stblake/mathilda/blob/main/tests/test_clearall_remove_protect.c)

## Notes & additional examples

### Notes

`SetAttributes[s, attr]` adds attributes to those that `s` has and returns `Null`. The first
argument is a symbol, a string or a list of them; the second is an attribute or a list. Use
`Attributes[s] = {...}` to replace the whole set, and `ClearAttributes` to remove some.

Set attributes before making definitions: `Flat`, `Orderless` and `Listable` affect how the
left-hand side of a definition is read, and the hold attributes decide what a definition
receives. An unknown name gives the message `SetAttributes::attnf` and nothing is changed. The
attributes of a `Locked` symbol cannot be changed.
