### Worked examples

```mathematica
In[1]:= x = 5; x + 1
In[2]:= Clear[x]; x + 1  (* The value is gone, so x stands for itself again *)
In[3]:= f[x_] := x^2; f[0] = "zero"; {f[3], f[0]}
In[4]:= Clear[f]; {f[3], f[0], DownValues[f]}  (* All rules of f go at once *)
In[5]:= g[1] = 10; g[2] = 20; g[1] =.; {g[1], g[2]}  (* To remove one rule only, use Unset *)
In[6]:= SetAttributes[h, Listable]; h[x_] := x + 1; Clear[h]; {h[{1, 2}], Attributes[h]}  (* Attributes are kept: h still threads over the list *)
In[7]:= ClearAll[h]; {h[{1, 2}], Attributes[h]}  (* ClearAll removes the attributes too *)
In[8]:= a1 = 1; a2 = 2; b1 = 3; Clear["a*"]; {a1, a2, b1}  (* A string is a name pattern *)
In[9]:= Quiet[Check[Clear[Sin], "Sin is protected"]]  (* Clear::wrsym is issued and Sin keeps its definition *)
In[10]:= Attributes[Clear]  (* HoldAll, so Clear[x] sees the symbol and not its value *)
```

### Notes

- `Clear[s1, s2, ...]` removes the values of each symbol: OwnValues (`x = 5`), DownValues (`f[x_] := ...`), SubValues (`f[a][b] = ...`) and UpValues. The symbol, its attributes, options and messages stay.
- A string argument is a name pattern in which `*` stands for any characters. Protected symbols that match it are skipped without a message.
- A `Protected` symbol given by name issues `Clear::wrsym` and is left alone. An argument that is neither a symbol nor a string issues `Clear::ssym`.
- `x =.` removes a single rule, `ClearAll` also removes attributes, options and messages, and `Remove` removes the symbol itself.
- Attributes: `HoldAll`, `Protected`.
