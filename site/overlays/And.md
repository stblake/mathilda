### Worked examples

```mathematica
In[1]:= x > 0 && True && y  (* True arguments are dropped, the rest kept *)
```

```mathematica
In[1]:= 1 > 0 && 2 > 3 && Print["never printed"]  (* evaluation stops at the first False *)
```

```mathematica
In[1]:= i = 0; (i++; False) && (i++; True); i  (* the second operand never ran *)
```

```mathematica
In[1]:= {And[], And[a]}  (* the empty conjunction is True; one argument is returned bare *)
```

```mathematica
In[1]:= FullForm[a && (b && c)]  (* Flat: nested conjunctions merge *)
```

```mathematica
In[1]:= Select[Range[20], EvenQ[#] && # > 10 &]  (* a compound predicate *)
```

```mathematica
In[1]:= And @@ {True, True, False}  (* applying And to a list of truth values *)
```

```mathematica
In[1]:= inside = Compile[{{x, _Real}, {y, _Real}}, x^2 + y^2 < 1 && x > 0]; {inside[0.5, 0.5], inside[-0.5, 0.5]}  (* And compiles over Boolean operands *)
```

### Notes

- `And` is `HoldAll` and evaluates its arguments left to right, returning `False` at the first one that evaluates to `False`. Later arguments are never evaluated, so `&&` is safe as a guard.
- Arguments that evaluate to `True` are dropped, and other values are kept in evaluated form. `And[]` is `True`, and `And[e]` is `e`.
- Only literal `True`/`False` are folded: `a && a` and `a && !a` stay as they are. `Simplify` reduces them (to `a` and `False`).
- Attributes: `Flat`, `HoldAll`, `OneIdentity`, `Protected`. In `Compile[]` every operand is evaluated, with no short-circuit, which is harmless because compiled operands have no side effects.
- See also: `Or`, `Not`, `Xor`, `LogicalExpand`, `Boole`.
