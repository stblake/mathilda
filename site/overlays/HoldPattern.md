### Worked examples

```mathematica
In[1]:= HoldPattern[1 + 1]  (* The argument is not evaluated *)
In[2]:= Hold[1 + 1, 2] /. HoldPattern[1 + 1] -> x  (* So a pattern can describe an unevaluated expression *)
In[3]:= {_ + _, HoldPattern[_ + _]}  (* A pattern is an expression too: this one evaluates to 2 _ *)
In[4]:= {MatchQ[a + b, _ + _], MatchQ[a + b, HoldPattern[_ + _]]}  (* That is why only the held pattern matches a sum *)
In[5]:= {a + b, c + d} /. HoldPattern[u_ + v_] -> u*v
In[6]:= Integrate[f[x], x] /. HoldPattern[Integrate[e_, _]] :> e  (* Without HoldPattern the integral in the pattern would be evaluated *)
In[7]:= g[x_] := x^2; DownValues[g]  (* Definitions are stored with it *)
In[8]:= k = 7; {HoldPattern[k], ReleaseHold[HoldPattern[k]]}  (* ReleaseHold removes the wrapper *)
In[9]:= Cases[Hold[If[a, 1], If[b, 2]], HoldPattern[If[c_, _]] :> c]
In[10]:= Attributes[HoldPattern]
```

### Notes

- `HoldPattern[patt]` matches the same expressions as `patt`, and keeps `patt` from being evaluated.
- It is needed on the left-hand side of a rule when the pattern would change by evaluation: `_ + _`, a call of a function with a definition, or a symbol with a value.
- In a definition it is rarely needed: `f[_ + _] := ...` keeps the pattern as it is written.
- `Verbatim` also turns off the meaning of `_`; `HoldPattern` does not.
- Attributes: `HoldAll`, `Protected`.
