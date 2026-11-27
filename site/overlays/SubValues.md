### Worked examples

```mathematica
In[1]:= f[a_][b_] := a + b  (* a definition whose head is the compound f[a_] *)
```

```mathematica
In[1]:= SubValues[f]  (* the rule is stored under the innermost head symbol f *)
```

```mathematica
In[1]:= DownValues[f]  (* it is not a DownValue *)
```

```mathematica
In[1]:= f[1][2] = 7;  (* a specific value added alongside the general rule *)
```

```mathematica
In[1]:= SubValues[f]  (* the more specific rule is listed first *)
```

```mathematica
In[1]:= {f[1][2], f[2][3]}  (* the specific rule wins where it applies *)
```

```mathematica
In[1]:= g[x_][y_][z_] := x y z; SubValues[g]  (* any depth of compound head is keyed on the innermost symbol *)
```

```mathematica
In[1]:= SubValues["f"]  (* a string name is accepted too *)
```

### Notes

- `SubValues[f]` lists `HoldPattern[lhs] :> rhs` for every rule whose left side has a compound head with innermost symbol `f`, for example `f[x_][y_]` or `f[a][b][c]`.
- During evaluation, the head of a compound-head call is evaluated first, then the arguments' UpValues are tried, then the SubValues of the innermost symbol. A DownValue of `f[1]` therefore takes priority over a SubValue of `f[1][y]`.
- `Clear`, `ClearAll` and `Remove` delete them, and `Definition` shows them. `SubValues[f] = {...}` replaces the whole list.
- Attributes: `HoldAll`, `Protected`.
