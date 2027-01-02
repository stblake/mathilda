### Worked examples

```mathematica
In[1]:= $IterationLimit
In[2]:= f[n_] := f[n + 1]; Quiet[f[0]]  (* This rule can always be used again; the result is the last form, held *)
In[3]:= Quiet[Check[f[0], "limit reached"]]  (* Detecting it: the message is $IterationLimit::itlim *)
In[4]:= a := b; b := a; Quiet[a]  (* Two definitions that lead to each other *)
In[5]:= g[n_ /; n < 3000] := g[n + 1]; g[0]  (* A chain shorter than the limit is no problem *)
In[6]:= h[n_ /; n < 5000] := h[n + 1]; Quiet[h[0]]  (* A longer chain stops too early *)
In[7]:= NestWhile[# + 1 &, 0, # < 5000 &]  (* A loop is not limited, because each step is a complete evaluation *)
```

### Notes

- The evaluator rewrites an expression until it no longer changes. `$IterationLimit` is the largest number of rewrites of one expression; then `$IterationLimit::itlim` is issued and the unfinished expression is returned inside `Hold`.
- The limit is fixed at 4096. Assigning another value to the symbol does not change it.
- `$RecursionLimit` is the limit for the depth of nested evaluations, which a definition such as `f[n_] := 1 + f[n - 1]` reaches.
