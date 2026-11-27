### Worked examples

```mathematica
In[1]:= a || False || b  (* False arguments are dropped *)
```

```mathematica
In[1]:= x == 1 || True  (* any True argument makes the whole disjunction True *)
```

```mathematica
In[1]:= j = 0; (j++; True) || (j++; False); j  (* evaluation stops at the first True *)
```

```mathematica
In[1]:= {Or[], Or[a]}  (* the empty disjunction is False *)
```

```mathematica
In[1]:= Select[Range[20], # < 4 || Divisible[#, 5] &]  (* either condition selects *)
```

```mathematica
In[1]:= Or @@ (PrimeQ /@ {4, 6, 7})  (* is any element prime? *)
```

```mathematica
In[1]:= LogicalExpand[(a || b) && c]  (* the disjunctive normal form *)
```

```mathematica
In[1]:= Simplify[!a || a]  (* evaluation keeps a tautology as written; Simplify reduces it *)
```

### Notes

- `Or` is `HoldAll` and evaluates its arguments left to right, returning `True` at the first one that evaluates to `True` without evaluating the rest.
- Arguments that evaluate to `False` are dropped, and other values are kept evaluated. `Or[]` is `False`, and `Or[e]` is `e`.
- Only literal Booleans are folded: `a || b || a` keeps the repeat, and `!a || a` stays until `Simplify`.
- Attributes: `Flat`, `HoldAll`, `OneIdentity`, `Protected`. `Or` over Boolean operands compiles in `Compile[]`.
- See also: `And`, `Not`, `Xor`, `LogicalExpand`.
