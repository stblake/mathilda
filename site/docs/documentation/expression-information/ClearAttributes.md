# ClearAttributes

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ClearAttributes[s, attr]`**

removes attr from the list of attributes of s.

**`ClearAttributes[s, {attr1, attr2, ...}]`**

removes several attributes at a time.

**`ClearAttributes[{s1, s2, ...}, attrs]`**

removes attributes from several symbols at a time.

## Examples (20)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (12)

```mathematica
In[1]:= SetAttributes[f, Listable]

In[2]:= f[{1, 2, 3}]
Out[2]= {f[1], f[2], f[3]}

In[3]:= ClearAttributes[f, Listable]

In[4]:= f[{1, 2, 3}]
Out[4]= f[{1, 2, 3}]

In[5]:= SetAttributes[f, {Flat, Orderless, OneIdentity}]

In[6]:= ClearAttributes[f, OneIdentity]

In[7]:= Attributes[f]
Out[7]= {Flat, Orderless}

In[8]:= ClearAttributes[f, {Flat, Orderless}]

In[9]:= Attributes[f]
Out[9]= {}

In[10]:= SetAttributes[{g, h}, Protected]

In[11]:= ClearAttributes[{g, h}, Protected]

In[12]:= Attributes[g]
Out[12]= {}
```

### Applications (8)

A head with two attributes

```mathematica
In[13]:= SetAttributes[g, {Orderless, Flat}]; g[3, g[1, 2]]
Out[13]= g[1, 2, 3]
```

Remove one of them

```mathematica
In[14]:= ClearAttributes[g, Orderless]; Attributes[g]
Out[14]= {Flat}
```

Still flattened, no longer sorted

```mathematica
In[15]:= g[3, g[1, 2]]
Out[15]= g[3, 1, 2]
```

A list; removing an attribute that is not set does nothing

```mathematica
In[16]:= ClearAttributes[g, {Flat, Listable}]; Attributes[g]
Out[16]= {}
```

Several symbols

```mathematica
In[17]:= SetAttributes[{p, q}, HoldAll]; ClearAttributes[{p, q}, HoldAll]; {p[1 + 1], q[2 + 2]}
Out[17]= {p[2], q[4]}
```

HoldAll is one attribute, so HoldFirst alone stays

```mathematica
In[18]:= SetAttributes[h, HoldFirst]; ClearAttributes[h, HoldAll]; Attributes[h]
Out[18]= {HoldFirst}
```

The same as Unprotect

```mathematica
In[19]:= k[x_] := x^2; Protect[k]; ClearAttributes[k, Protected]; k[x_] := x^3; k[2]
Out[19]= 8
```

The symbol can be given by its name

```mathematica
In[20]:= SetAttributes["r", Listable]; ClearAttributes["r", Listable]; r[{1, 2}]
Out[20]= r[{1, 2}]
```

## Implementation notes

**Algorithm.** `builtin_clear_attributes` uses the same driver as `SetAttributes`,
`attr_set_or_clear`: all targets and all attribute names are checked before anything changes.
`clear_attributes_for_symbol` looks the symbol up without creating it, refuses a `Locked` one
with `Attributes::locked`, and calls `remove_single_attribute` for each name.

`HoldAll` and `NHoldAll` are stored as two bits each but count as one attribute. Clearing
`HoldAll` needs both bits to be present, and clearing `HoldFirst` from a symbol that has
`HoldAll` changes nothing.

**Data structures.** Bits in the attribute field of the symbol's `SymbolDef`. Each real change
moves the rule epoch forward, which discards cached evaluations.

**Complexity / limits.** Proportional to the number of symbols times the number of attributes.
Unknown names give `ClearAttributes::attnf`. Attributes: `HoldFirst`, `Protected`.

- `HoldFirst`, `Protected`.
- `ClearAttributes` modifies `Attributes[s]`.
- Clearing an attribute that is not set is a no-op.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [HoldFirst](../../expression-information/HoldFirst/), [Protected](../../expression-information/Protected/)

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_clearall_remove_protect.c`](https://github.com/stblake/mathilda/blob/main/tests/test_clearall_remove_protect.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)
- Tests: [`tests/test_deriv.c`](https://github.com/stblake/mathilda/blob/main/tests/test_deriv.c)

## Notes & additional examples

### Notes

`ClearAttributes[s, attr]` removes attributes from `s` and returns `Null`. Values are not
affected; `ClearAll[s]` removes values and attributes together. Removing an attribute does not
undo its past effect: expressions that were already sorted or flattened stay as they are. The
attributes of a `Locked` symbol cannot be removed, and that includes `Locked` itself.
