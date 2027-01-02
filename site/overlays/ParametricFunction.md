### Worked examples

```mathematica
In[1]:= pf = ParametricNDSolveValue[{y'[t] == -k y[t], y[0] == 1}, y[1], {t, 0, 1}, {k}];
In[2]:= Head[pf]
In[3]:= pf[2]  (* A number starts the solver: the value is 1/E^2 *)
In[4]:= Head[Head[pf[q]]]  (* With a symbol the call stays as it is, since there is nothing to solve *)
In[5]:= pf'[2]  (* The derivative with respect to k is -1/E^2 *)
```

```mathematica
In[1]:= FindRoot[pf[k] == 1/2, {k, 1}]  (* The decay rate that halves the value in one time unit: Log[2] *)
```

### Notes

- A `ParametricFunction` is made by `ParametricNDSolveValue` and `ParametricNDSolve`. It is not written by hand.
- It needs as many numbers as there are parameters. Every call solves the equation again.
- `Derivative` works for first derivatives when the function gives a number such as `y[1]`. Mixed and higher derivatives stay unevaluated.
- It has no options of its own. The options of the call that made it are stored inside.
- See also `ParametricNDSolveValue`, `ParametricNDSolve`, `InterpolatingFunction`.
