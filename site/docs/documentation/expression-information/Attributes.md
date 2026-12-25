# Attributes

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Attributes[s]`**

gives the list of attributes for s.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Attributes[Plus]
Out[1]= {Flat, Listable, NumericFunction, OneIdentity, Orderless, Protected}
```

### Applications (3)

The full bundle an arithmetic head carries

```mathematica
In[2]:= Attributes[Plus]
Out[2]= {Flat, Listable, NumericFunction, OneIdentity, Orderless, Protected}
```

A listable numeric function

```mathematica
In[3]:= Attributes[Sin]
Out[3]= {Listable, NumericFunction, Protected}
```

HoldAll collapses the HoldFirst and HoldRest bits into one token

```mathematica
In[4]:= Attributes[Hold]
Out[4]= {HoldAll, Protected}
```

## Options & behaviour

- `Attributes[s] = {attr, ...}` sets exactly those attributes (audit Attributes#1, Set#2). `ClearAttributes` treats `HoldAll` as one attribute (audit ClearAttributes#1/#2).
- `Attributes[HoldPattern[s]]` is accepted; any other non-symbol argument gives `Attributes::ssle` and stays unevaluated.
- `SetAttributes` / `ClearAttributes` refuse (unevaluated) a non-symbol target (`::sym`) and an unknown attribute name (`::attnf`). `Stub` is accepted and not stored. `ClearAttributes["name", ...]` never creates the symbol.
- `ReadProtected` and `Locked` are stored and honoured (issue #170); see their own sections. The attribute list is sorted as the reference sorts it: `{Constant, Flat, HoldAll, HoldAllComplete, Listable, Locked, NHoldAll, NumericFunction, OneIdentity, Orderless, Protected, ReadProtected, SequenceHold, Temporary}`.
- On a `Locked` symbol, `SetAttributes`, `ClearAttributes` and `Attributes[s] = ...` change nothing and emit `Attributes::locked` ("Symbol s is locked."); setting `Locked` again is refused the same way. `Attributes[s] = spec` still returns `spec`. With a list of targets, `SetAttributes[{u, s, w}, Flat]` sets `u` and `w` and reports `s`.

## Implementation notes

`builtin_attributes` (`src/attr.c`) reads the symbol's attribute bitflags via `get_attributes(name)` and builds a `List` of attribute symbols from them, e.g. `ATTR_FLAT` -> `Flat`, the `HoldFirst|HoldRest` pair collapsing to `HoldAll`, `ATTR_LISTABLE` -> `Listable`, `ATTR_PROTECTED` -> `Protected`, etc. The symbol itself is held unevaluated (`Attributes` carries `ATTR_HOLDALL`).

- Common attributes include `Flat` (associativity), `Orderless` (commutativity), `Listable` (automatic threading over lists), `HoldFirst`, `HoldRest`, `HoldAll` (evaluation control), and `Protected`.

**Attributes:** `HoldAll`, `Listable`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [Orderless](../../expression-information/Orderless/), [HoldFirst](../../other-advanced/HoldFirst/), [HoldRest](../../other-advanced/HoldRest/), [HoldAll](../../expression-information/HoldAll/), [ClearAttributes](../../expression-information/ClearAttributes/), [SetAttributes](../../expression-information/SetAttributes/), [ReadProtected](../../expression-information/ReadProtected/)

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)

## Notes & additional examples

### Notes

`Attributes[sym]` returns the sorted list of attribute symbols set on `sym`, read from its
attribute bitflags. The `HoldFirst | HoldRest` pair is reported as the single token
`HoldAll`; `Protected` marks every builtin.

`Attributes` holds its argument (`HoldAll`), so the symbol is not evaluated first — you
get the attributes of `sym` itself, not of its value. Set and clear them with
`SetAttributes` and `ClearAttributes`.
