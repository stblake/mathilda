# Attributes

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Attributes[s]`**

gives the list of attributes for s.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Attributes[Plus]
Out[1]= {Flat, Listable, NumericFunction, OneIdentity, Orderless, Protected}
```

### Applications (9)

The attributes of addition

```mathematica
In[2]:= Attributes[Plus]
Out[2]= {Flat, Listable, NumericFunction, OneIdentity, Orderless, Protected}
```

A numeric function that threads over lists

```mathematica
In[3]:= Attributes[Sin]
Out[3]= {Listable, NumericFunction, Protected}
```

A head that does not evaluate its arguments

```mathematica
In[4]:= Attributes[Hold]
Out[4]= {HoldAll, Protected}
```

The name can be given as a string

```mathematica
In[5]:= Attributes["Table"]
Out[5]= {HoldAll, Protected}
```

Several symbols at once

```mathematica
In[6]:= Attributes[{Sqrt, If}]
Out[6]= {{Listable, NumericFunction, Protected}, {HoldRest, Protected}}
```

A new symbol has none

```mathematica
In[7]:= Attributes[g]
Out[7]= {}
```

Assigning replaces the whole set; g is now associative and commutative

```mathematica
In[8]:= Attributes[g] = {Flat, Orderless}; g[c, g[a, b]]
Out[8]= g[a, b, c]
```

Without attributes nothing is rearranged

```mathematica
In[9]:= Attributes[g] = {}; g[c, g[a, b]]
Out[9]= g[c, g[a, b]]
```

Does a function thread over lists?

```mathematica
In[10]:= MemberQ[Attributes[#], Listable] & /@ {Abs, Length}
Out[10]= {True, False}
```

## Options & behaviour

- `Attributes[s] = {attr, ...}` sets exactly those attributes (audit Attributes#1, Set#2). `ClearAttributes` treats `HoldAll` as one attribute (audit ClearAttributes#1/#2).
- `Attributes[HoldPattern[s]]` is accepted; any other non-symbol argument gives `Attributes::ssle` and stays unevaluated.
- `SetAttributes` / `ClearAttributes` refuse (unevaluated) a non-symbol target (`::sym`) and an unknown attribute name (`::attnf`). `Stub` is accepted and not stored. `ClearAttributes["name", ...]` never creates the symbol.
- `ReadProtected` and `Locked` are stored and honoured (issue #170); see their own sections. The attribute list is sorted as the reference sorts it: `{Constant, Flat, HoldAll, HoldAllComplete, Listable, Locked, NHoldAll, NumericFunction, OneIdentity, Orderless, Protected, ReadProtected, SequenceHold, Temporary}`.
- On a `Locked` symbol, `SetAttributes`, `ClearAttributes` and `Attributes[s] = ...` change nothing and emit `Attributes::locked` ("Symbol s is locked."); setting `Locked` again is refused the same way. `Attributes[s] = spec` still returns `spec`. With a list of targets, `SetAttributes[{u, s, w}, Flat]` sets `u` and `w` and reports `s`.

## Implementation notes

**Algorithm.** `builtin_attributes` accepts a symbol, a string, `HoldPattern[s]` or a list of
these. `attributes_of` reads the flag word with `get_attributes` and builds the list of names by
testing the bits in alphabetical order. `HoldFirst` and `HoldRest` together are reported as
`HoldAll`, and the same is done for `NHoldAll`. An argument that names no symbol gives the
message `Attributes::ssle` and stays unevaluated.

The assignment `Attributes[s] = spec` is handled by `attr_assign`: it checks every name first,
then replaces the whole flag word.

**Data structures.** The attributes of a symbol are bits of a 32-bit field in its `SymbolDef`.
The table `builtin_attrs` seeds part of them at startup and the modules set the others. A
change moves the evaluator's rule epoch forward, so that cached results are discarded.

**Complexity / limits.** Constant time for a symbol. Attributes: `HoldAll`, `Listable`,
`Protected`.

- Common attributes include `Flat` (associativity), `Orderless` (commutativity), `Listable` (automatic threading over lists), `HoldFirst`, `HoldRest`, `HoldAll` (evaluation control), and `Protected`.

**Attributes:** `HoldAll`, `Listable`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [Orderless](../../expression-information/Orderless/), [Listable](../../expression-information/Listable/), [HoldFirst](../../expression-information/HoldFirst/), [HoldRest](../../expression-information/HoldRest/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [ClearAttributes](../../expression-information/ClearAttributes/)

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)

## Notes & additional examples

### Notes

`Attributes[s]` gives the list of attributes of the symbol `s` in alphabetical order. The symbol
is not evaluated first. The list decides how the evaluator treats `s[...]`:

| attributes | effect |
|---|---|
| `HoldFirst`, `HoldRest`, `HoldAll`, `HoldAllComplete` | which arguments are left unevaluated |
| `Flat`, `Orderless`, `OneIdentity` | associativity, commutativity, and how patterns see a single argument |
| `Listable` | the function is applied to each element of a list |
| `SequenceHold` | `Sequence` objects in the arguments are not spliced |
| `NHoldAll`, `NHoldFirst`, `NHoldRest` | arguments that `N` leaves alone |
| `NumericFunction`, `Constant` | the value is numeric for numeric arguments; the symbol is a constant |
| `Protected`, `Locked`, `ReadProtected` | protection of values, of attributes, and of the displayed definition |
| `Temporary` | a local symbol made by `Module` |

`Attributes[s] = {...}` replaces the set. `SetAttributes` adds to it and `ClearAttributes`
removes from it.
