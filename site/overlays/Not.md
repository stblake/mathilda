### Worked examples

```mathematica
In[1]:= !(x < 1)  (* a two-argument relation flips to its complement *)
```

```mathematica
In[1]:= {!(x == 0), !(x != 2), !!a}  (* Equal and Unequal swap; a double negation cancels *)
```

```mathematica
In[1]:= !Element[x, Reals]  (* a single element becomes NotElement *)
```

```mathematica
In[1]:= !(a && b)  (* a connective stays under Not *)
```

```mathematica
In[1]:= LogicalExpand[!(a && b)]  (* LogicalExpand applies De Morgan *)
```

```mathematica
In[1]:= FullForm[!(x < y < z)]  (* a relation chain is not flipped *)
```

```mathematica
In[1]:= Not /@ {True, False}  (* Not is not Listable, so map it over a list *)
```

```mathematica
In[1]:= Select[Range[10], !PrimeQ[#] &]  (* negating a predicate *)
```

### Notes

- `Not[True]` is `False` and `Not[False]` is `True`. Any other argument is rewritten only when the negation has a direct written form: `!!a` is `a`, `==`/`!=` swap, `<` becomes `>=`, `>` becomes `<=` (and back), and `!Element[x, d]` is `NotElement[x, d]`.
- A connective (`!(a && b)`), a relation chain (`!(x < y < z)`), and `!Element[{x, y}, d]` stay under `Not`. `LogicalExpand` distributes the negation.
- Attributes: `Protected` only. `Not` is not `Listable`, so `Not[{True, False}]` stays unevaluated; use `Not /@ list`.
- Inside `Compile[]`, `!` of a Boolean operand compiles (`CompileDiagnostics` reports `Compiled -> True`).
- See also: `And`, `Or`, `Xor`, `Implies`, `LogicalExpand`.
