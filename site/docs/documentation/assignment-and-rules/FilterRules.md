# FilterRules

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FilterRules[rules, spec]`**

gives the rules whose left-hand sides match spec, in order.  spec may be a name (symbol or string; "b" and b select the same rule), a list of specs, a list of rules such as Options\[f\] (selecting by their names), Except\[spec\], or any pattern.  rules may be nested lists; a non-rule element gives FilterRules::rep and leaves the call unevaluated.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

A list of names keeps the rules for any of them, in their original order

```mathematica
In[1]:= FilterRules[{a -> 1, b -> 2, c -> 3}, {a, c}]
Out[1]= {a -> 1, c -> 3}
```

Except inverts the selection

```mathematica
In[2]:= FilterRules[{a -> 1, b -> 2, c -> 3}, Except[{a, c}]]
Out[2]= {b -> 2}
```

Duplicates are kept, not merged

```mathematica
In[3]:= FilterRules[{a -> 1, b -> 2, a -> 3}, a]
Out[3]= {a -> 1, a -> 3}
```

A symbol name also selects a string-named option

```mathematica
In[4]:= FilterRules[{PlotRange -> All, Method -> "x", "Foo" -> 2}, Foo]
Out[4]= {"Foo" -> 2}
```

A list of rules selects by the names of those rules: here, the options FindRoot accepts

```mathematica
In[5]:= FilterRules[{Method -> Automatic, MaxIterations -> 5, Foo -> 1}, Options[FindRoot]]
Out[5]= {Method -> Automatic, MaxIterations -> 5}
```

Any other spec is a pattern matched against the option name

```mathematica
In[6]:= FilterRules[{x1 -> 1, y1 -> 2, x2 -> 3}, x1 | x2]
Out[6]= {x1 -> 1, x2 -> 3}
```

Delayed rules come back unevaluated

```mathematica
In[7]:= FilterRules[{a -> 1, b :> RandomReal[]}, b]
Out[7]= {b :> RandomReal[]}
```

## Implementation notes

**Algorithm.** `builtin_filterrules` flattens the first argument with `fr_collect`, which walks nested lists and gathers every `Rule`/`RuleDelayed` (any other element emits `FilterRules::rep` through `mth_message` and declines). Each rule's left-hand side is tested against the spec by `fr_spec_match`: a symbol or string compares by name with `opt_name_eq` (context-insensitive, so `Foo` selects `"Foo"`), a list is an `Or` over its members, a rule contributes its own left-hand side (so `Options[f]` filters by f's option names), `Except[c]` and `Except[c, p]` negate, and anything else is a pattern run through `match` with a fresh `MatchEnv`. Matching rules are copied, in order, into the result list.

**Data structures.** A borrowed `Expr**` array of the collected rules (grown by doubling), plus an output array of copies (refcount bumps via `expr_copy`) wrapped by `list_from`.

**Complexity / limits.** O(r x s) for r rules and a spec of s alternatives, plus the matcher's cost for a pattern spec. Duplicates are never merged; no option-name validation is done.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/options_builtin.c`](https://github.com/stblake/mathilda/blob/main/src/options_builtin.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_options.c)

## Notes & additional examples

### Notes

- `FilterRules[rules, spec]` keeps, in order and with duplicates, the rules whose left-hand side matches `spec`. `rules` may be one rule or nested lists of rules.
- The spec may be a name (symbol or string, compared without regard to context), a list of names, a rule or list of rules (selected by their names, so `Options[f]` works), `Except[...]`, or any pattern.
- An element of `rules` that is not a `Rule`/`RuleDelayed` gives `FilterRules::rep` and leaves the call unevaluated.
- Attributes: `Protected`.
