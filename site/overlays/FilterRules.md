### Worked examples

```mathematica
In[1]:= FilterRules[{a -> 1, b -> 2, c -> 3}, {a, c}]  (* a list of names keeps the rules for any of them, in their original order *)
```

```mathematica
In[1]:= FilterRules[{a -> 1, b -> 2, c -> 3}, Except[{a, c}]]  (* except inverts the selection *)
```

```mathematica
In[1]:= FilterRules[{a -> 1, b -> 2, a -> 3}, a]  (* duplicates are kept, not merged *)
```

```mathematica
In[1]:= FilterRules[{PlotRange -> All, Method -> "x", "Foo" -> 2}, Foo]  (* a symbol name also selects a string-named option *)
```

```mathematica
In[1]:= FilterRules[{Method -> Automatic, MaxIterations -> 5, Foo -> 1}, Options[FindRoot]]  (* a list of rules selects by the names of those rules: here, the options FindRoot accepts *)
```

```mathematica
In[1]:= FilterRules[{x1 -> 1, y1 -> 2, x2 -> 3}, x1 | x2]  (* any other spec is a pattern matched against the option name *)
```

```mathematica
In[1]:= FilterRules[{a -> 1, b :> RandomReal[]}, b]  (* delayed rules come back unevaluated *)
```

### Notes

- `FilterRules[rules, spec]` keeps, in order and with duplicates, the rules whose left-hand side matches `spec`. `rules` may be one rule or nested lists of rules.
- The spec may be a name (symbol or string, compared without regard to context), a list of names, a rule or list of rules (selected by their names, so `Options[f]` works), `Except[...]`, or any pattern.
- An element of `rules` that is not a `Rule`/`RuleDelayed` gives `FilterRules::rep` and leaves the call unevaluated.
- Attributes: `Protected`.
