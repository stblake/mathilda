### Worked examples

```mathematica
In[1]:= N[c0] = 1.25; N[c0, p_] := N[5/4, p]; NValues[c0]  (* a one-argument N value is stored at machine precision *)
```

```mathematica
In[1]:= {N[c0], N[c0, 20]}  (* the precision-pattern rule answers at 20 digits *)
```

```mathematica
In[1]:= c0 + 1  (* only N consults the rules *)
```

```mathematica
In[1]:= N[nf[x_], p_] := x/2; NValues[nf]  (* a rule for calls of a symbol *)
```

```mathematica
In[1]:= N[nf[3]]  (* the rule fires through N *)
```

```mathematica
In[1]:= NValues[c0] = {HoldPattern[N[c0, {MachinePrecision, MachinePrecision}]] :> 9.}; N[c0 + 1]  (* assigning the list replaces the rules *)
```

```mathematica
In[1]:= Clear[c0]; NValues[c0]  (* clear removes them *)
```

### Notes

- `NValues[s]` lists the rules `N` uses for `s` or calls of `s`, set by `N[s] = v`, `s /: N[s] = v`, `N[s, p_] := v` or `N[s[...], p_] := v`.
- A one-argument `N[s] = v` is stored as `N[s, {MachinePrecision, MachinePrecision}]`, so it answers only at machine precision; give a precision-pattern rule to cover other precisions.
- `NValues[s] = {...}` replaces the list and `Clear[s]` removes it. Ordinary evaluation never consults them.
- Attributes: `HoldAll`, `Protected`.
