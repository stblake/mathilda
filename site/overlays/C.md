### Worked examples

```mathematica
In[1]:= DSolve[y''[x] + y[x] == 0, y[x], x]  (* Constants of integration *)
In[2]:= DSolve[y'[x] == y[x], y[x], x] /. C[1] -> 3  (* Give a constant a value by replacement *)
In[3]:= DSolve[D[u[x, y], x] + D[u[x, y], y] == 0, u[x, y], {x, y}]  (* For a partial differential equation C[1] stands for an arbitrary function *)
In[4]:= Solve[E^x == 2, x]  (* An integer parameter numbers the solutions *)
In[5]:= Reduce[3 x + 5 y == 1, {x, y}, Integers]
In[6]:= DSolve[y'[x] == y[x], y[x], x, GeneratedParameters -> k]  (* Another name for the constants *)
In[7]:= Cases[DSolve[y''[x] == 0, y[x], x], _C, Infinity]  (* Collect the constants of a result *)
In[8]:= N[a C[1] + Pi C[2]]  (* The index is not turned into a real number *)
```

### Notes

- `C[1]`, `C[2]`, ... are the names given to constants and parameters that a result introduces. They have no value and mean something only inside the result they came from: the `C[1]` of two separate calls are unrelated, although they look the same.
- `C` is `Protected`, so it cannot be used as a variable of your own. Give a constant a value with a rule, `/. C[1] -> 3`, not with an assignment.
- Choose another head with `GeneratedParameters -> head` when the results of several calls are combined.
- See also `DSolve`, `RSolve`, `Solve`, `Reduce`, `GeneratedParameters`.
