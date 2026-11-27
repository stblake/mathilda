### Worked examples

```mathematica
In[1]:= Default[dv] = 7; Default[dv, 2] = 3; DefaultValues[dv]  (* both the general and the positional default are listed *)
```

```mathematica
In[1]:= dv[x_, y_.] := {x, y}; dv[1]  (* the positional default fills the omitted second argument *)
```

```mathematica
In[1]:= Default[g3, 1, 2] = a1; Default[g3, 2, 2] = a2; DefaultValues[g3]  (* the three-argument form is per position and argument count *)
```

```mathematica
In[1]:= g3[x_., y_.] := {x, y}; g3[]  (* both optional arguments take their own defaults *)
```

```mathematica
In[1]:= DefaultValues[Plus]  (* built-in defaults are not listed, although Default[Plus] is 0 *)
```

```mathematica
In[1]:= ClearAll[dv]; DefaultValues[dv]  (* clearing the symbol removes them *)
```

### Notes

- `DefaultValues[f]` lists the defaults set by `Default[f] = v`, `Default[f, i] = v` and `Default[f, i, n] = v` as `HoldPattern[Default[f, ...]] :> v`, in definition order.
- The defaults are stored as DownValues of `Default` keyed by their first argument; built-in ones (`Default[Plus]` is `0`) are not listed.
- `ClearAll[f]` removes them. A non-symbol argument gives `DefaultValues::sym`.
- Attributes: `HoldAll`, `Protected`.
