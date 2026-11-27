### Worked examples

```mathematica
In[1]:= d = Dispatch[{a -> 1, b -> 2, f[x_] :> x^2}]; {a, b, c, f[3]} /. d  (* literal and pattern rules mixed in one table *)
```

```mathematica
In[1]:= tbl = Dispatch[Table[i -> i^2, {i, 1000}]]; Range[995, 1001] /. tbl  (* a large literal table is looked up by hash, not scanned *)
```

```mathematica
In[1]:= Replace[b, d]  (* Replace accepts a dispatch table as the rules *)
```

```mathematica
In[1]:= ReplaceList[a, Dispatch[{a -> 1, a -> 2, _ -> 3}]]  (* rule order is preserved, so every match is found in the original order *)
```

```mathematica
In[1]:= {x, y} //. Dispatch[{x -> y, y -> z}]  (* ReplaceRepeated also indexes the table *)
```

```mathematica
In[1]:= Dispatch[a -> 1]  (* a single rule is normalised to a one-element list *)
```

```mathematica
In[1]:= Normal[Dispatch[{a -> 1, b -> 2}]]  (* Normal recovers the rule list *)
```

### Notes

- `Dispatch[rules]` is a dispatch table. `ReplaceAll` and `ReplaceRepeated` hash its rules by what their left-hand side can match (a literal atom, a whole pattern-free expression, or a head), and try only the candidates at each node plus the wild-pattern rules.
- Candidates are merged in the original rule order, so the first matching rule is the same one a linear scan would find; `Replace`, `ReplaceList` and `ReplaceAt` accept the table as their rules.
- Normalisation only: `Dispatch[rule]` becomes `Dispatch[{rule}]` and `Dispatch[Dispatch[r]]` becomes `Dispatch[r]`; anything that is not rules stays unevaluated. `Normal` gives back the list.
- Attributes: `Protected`.
