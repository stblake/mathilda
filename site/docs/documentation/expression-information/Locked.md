# Locked

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Locked`**

is an attribute that prevents the attributes of a symbol from being modified: SetAttributes, ClearAttributes, Attributes\[s\] = ..., Protect, Unprotect, ClearAll, Remove and Block all refuse a Locked symbol. Its values can still be assigned when it is not Protected.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= SetAttributes[f, {Listable, Locked}]; SetAttributes[f, Orderless] Attributes::locked: Symbol f is locked.

In[2]:= Attributes[f]
Out[2]= {Listable, Locked}

In[3]:= f[x_] := x + 1; f[2]
Out[3]= 3
```

### Applications (5)

Lock a symbol after giving it its attributes

```mathematica
In[4]:= SetAttributes[f, {Listable, Locked}]; Attributes[f]
Out[4]= {Listable, Locked}
```

A further change is refused with a message

```mathematica
In[5]:= SetAttributes[f, Orderless]; Attributes[f]
Out[5]= {Listable, Locked}
```

The lock cannot be removed

```mathematica
In[6]:= ClearAttributes[f, Locked]; Attributes[f]
Out[6]= {Listable, Locked}
```

Values can still be assigned, unless the symbol is also protected

```mathematica
In[7]:= f[x_] := x^2; f[{1, 2, 3}]
Out[7]= {1, 4, 9}
```

A builtin that is protected and locked; nothing is changed

```mathematica
In[8]:= Unprotect[True]
Out[8]= {}
```

## Implementation notes

**What it is.** An attribute name that `string_to_attribute` maps to the flag `ATTR_LOCKED`.

**Where it is read.** `attr_refuse_locked` in `src/attr.c` is called by `SetAttributes`,
`ClearAttributes` and the assignment to `Attributes[s]`; it emits `Attributes::locked` and the
change is dropped. In `src/core.c`, `core_protect_refuse_locked` does the same for `Protect` and
`Unprotect`, `core_clear_all_one` for `ClearAll` and `core_remove_one` for `Remove`. `Block`
checks the flag in `src/modular.c` before it gives a symbol a local value.

**Builtin symbols.** `attr_seed_locked` runs at the end of startup and locks a fixed list, among
them `True`, `False`, `I`, `List`, `Symbol`, `Remove`, `Locked` and `$Version`.

**Attributes:** `Locked`, `Protected`.

## References

**See also:** [SetAttributes](../../expression-information/SetAttributes/), [ClearAttributes](../../expression-information/ClearAttributes/), [Protect](../../assignment-and-rules/Protect/), [Protected](../../expression-information/Protected/), [Table](../../lists-and-iteration/Table/), [Module](../../scoping-constructs/Module/), [With](../../scoping-constructs/With/), [False](../../control-flow/False/)

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`Locked` is an attribute that fixes the attributes of a symbol for the rest of the session. After it
is set, `SetAttributes`, `ClearAttributes`, `Protect`, `Unprotect` and an assignment to
`Attributes[s]` are refused with a `locked` message. `ClearAll` and `Remove` are refused too, and
`Block` cannot localise the symbol. Values are not frozen by `Locked`; set `Protected` together
with it for that.

The builtin symbols that are locked include `True`, `False`, `List`, `I` and `Symbol`.
