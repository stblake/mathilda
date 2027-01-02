# DefaultValues

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DefaultValues[s]`**

gives the list of default values of s for optional arguments, defined by Default\[s\] = v, Default\[s, i\] = v or Default\[s, i, n\] = v, as {HoldPattern\[Default\[s, ...\]\] :\> v, ...}.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Default[dv] = 7; Default[dv, 2] = 3; DefaultValues[dv]
Out[1]= {HoldPattern[Default[dv]] :> 7, HoldPattern[Default[dv, 2]] :> 3}

In[2]:= dv[x_, y_.] := {x, y}; dv[1]
Out[2]= {1, 3}
```

### Applications (6)

Both the general and the positional default are listed

```mathematica
In[3]:= Default[dv] = 7; Default[dv, 2] = 3; DefaultValues[dv]
Out[3]= {HoldPattern[Default[dv]] :> 7, HoldPattern[Default[dv, 2]] :> 3}
```

The positional default fills the omitted second argument

```mathematica
In[4]:= dv[x_, y_.] := {x, y}; dv[1]
Out[4]= {1, 3}
```

The three-argument form is per position and argument count

```mathematica
In[5]:= Default[g3, 1, 2] = a1; Default[g3, 2, 2] = a2; DefaultValues[g3]
Out[5]= {HoldPattern[Default[g3, 1, 2]] :> a1, HoldPattern[Default[g3, 2, 2]] :> a2}
```

Both optional arguments take their own defaults

```mathematica
In[6]:= g3[x_., y_.] := {x, y}; g3[]
Out[6]= {a1, a2}
```

Built-in defaults are not listed, although Default[Plus] is 0

```mathematica
In[7]:= DefaultValues[Plus]
Out[7]= {}
```

Clearing the symbol removes them

```mathematica
In[8]:= ClearAll[dv]; DefaultValues[dv]
Out[8]= {}
```

## Implementation notes

**Algorithm.** `builtin_default_values` walks the DownValues of `Default` (`symtab_get_down_values(SYM_Default)`) and keeps the rules that `symtab_default_value_rule` identifies as belonging to the requested symbol, i.e. `Default[f]`, `Default[f, i]` and `Default[f, i, n]`. It builds a shallow view chain of those rules and passes it to `rules_to_list`, which produces the inert `HoldPattern[Default[f, ...]] :> v` listing. A non-symbol argument emits `DefaultValues::sym` through `values_sym_error`.

**Data structures.** Defaults are stored where the matcher reads them, as DownValues of `Default` keyed by the first argument; the listing uses temporary `Rule` structs copied by value and freed after the list is built.

**Complexity / limits.** O(number of `Default` rules in the system). Built-in defaults implemented in C (`Default[Plus]`) are not DownValues and so are not listed.

- Lists every rule set by `Default[f] = v`, `Default[f, i] = v` and
  `Default[f, i, n] = v`, in definition order. They are stored as DownValues of
  `Default` keyed by their first argument, and `builtin_default_values` selects
  the ones for `f`.
- Built-in defaults are not listed: `DefaultValues[Plus]` is `{}` although
  `Default[Plus]` is `0`.
- `ClearAll[f]` removes them, so `DefaultValues[f]` is then `{}`. A non-symbol
  argument gives `DefaultValues::sym` and stays unevaluated.
- Attributes `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Default](../../pattern-matching/Default/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_pattern_matching.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_pattern_matching.c)

## Notes & additional examples

### Notes

- `DefaultValues[f]` lists the defaults set by `Default[f] = v`, `Default[f, i] = v` and `Default[f, i, n] = v` as `HoldPattern[Default[f, ...]] :> v`, in definition order.
- The defaults are stored as DownValues of `Default` keyed by their first argument; built-in ones (`Default[Plus]` is `0`) are not listed.
- `ClearAll[f]` removes them. A non-symbol argument gives `DefaultValues::sym`.
- Attributes: `HoldAll`, `Protected`.
