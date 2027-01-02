### Worked examples

```mathematica
In[1]:= Hold[1 + 1, Evaluate[1 + 1]]  (* Force one argument of a function that holds its arguments *)
In[2]:= Hold[f[Evaluate[1 + 1]]]  (* It must be the whole argument; deeper down it has no effect *)
In[3]:= Evaluate[1 + 1]  (* Outside a held position it does nothing *)
In[4]:= f[Evaluate[a, b]]  (* Several arguments are spliced in *)
In[5]:= x = 7; Hold[Evaluate[x], x]  (* The value of a variable *)
In[6]:= SetDelayed[p[t_], Evaluate[Expand[(1 + t)^2]]]; DownValues[p]  (* Compute the right-hand side when the definition is made *)
In[7]:= names = {a, b}; SetAttributes[Evaluate[names], Flat]; Attributes[{a, b}]  (* Pass a stored list of symbols to a function that holds its argument *)
In[8]:= Function[t, Evaluate[D[t^3, t]]]  (* Differentiate once, before the function is applied *)
In[9]:= HoldComplete[Evaluate[1 + 1]]  (* No effect under HoldAllComplete *)
```

### Notes

`Evaluate[expr]` makes `expr` evaluate in an argument position that would otherwise be held. It is
recognised only as the head of a whole argument. Functions with the attribute
`HoldAllComplete` ignore it. To insert a value deeper inside a held expression, use `With` or a
replacement rule.

The opposite, `Unevaluated`, keeps an argument from being evaluated by an ordinary function.
