### Worked examples

```mathematica
In[1]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1], {x, 0, 1}]  (* a number: E to machine precision *)
```

```mathematica
In[1]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, {y[1], y'[1]}, {x, 0, 1}]  (* any expression in the solution *)
```

```mathematica
In[1]:= f = NDSolveValue[{y''[t] == -y[t], y[0] == 1, y'[0] == 0}, y, {t, 0, 10}];  (* the bare function gives an InterpolatingFunction *)
```

```mathematica
In[1]:= Round[f[Pi], 0.00001]  (* the exact value is Cos[Pi] = -1 *)
```

```mathematica
In[1]:= Round[NDSolveValue[{y''[x] == -y[x], y[0] == 0, y[Pi/2] == 1}, y[Pi/4], {x, 0, Pi/2}], 0.00001]  (* a boundary-value problem: Sin[Pi/4] *)
```

```mathematica
In[1]:= NDSolveValue[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]}, y["Domain"], {t, 0, 5}]  (* an event ends the domain at Log[2] *)
```

```mathematica
In[1]:= Round[NDSolveValue[{D[u[t, x], t] == D[u[t, x], x, x], u[0, x] == Sin[Pi x], u[t, 0] == 0, u[t, 1] == 0}, u[0.1, 0.5], {t, 0, 0.1}, {x, 0, 1}], 0.0001]  (* the heat equation; the exact value is Exp[-Pi^2/10] *)
```

```mathematica
In[1]:= Round[NDSolveValue[{-Laplacian[u[x, y], {x, y}] == 1, DirichletCondition[u[x, y] == 0, True]}, u, {x, y} \[Element] Disk[]][0, 0], 0.0001]  (* a Poisson problem on the disk by finite elements; the exact value is 1/4 *)
```

### Notes

- The unknowns are found automatically, as every function the equations differentiate.
  The second argument can be the function itself or any expression in it.
- Every `NDSolve` form and option is accepted, and `Options[NDSolveValue]` is `Options[NDSolve]`.
- Equations with no derivative raise `NDSolveValue::dvnf`. When `NDSolve` stays
  unevaluated, so does `NDSolveValue`.
- Attributes: `Protected`. See also: `NDSolve`, `WhenEvent`, `DirichletCondition`.
