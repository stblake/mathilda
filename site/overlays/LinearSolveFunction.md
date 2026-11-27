### Worked examples

```mathematica
In[1]:= m = {{2, 1}, {1, 3}}; f = LinearSolve[m]; Head[f]  (* a one-argument LinearSolve returns the solver object *)
```

```mathematica
In[1]:= f[{1, 2}]  (* applying it solves m . x == b *)
```

```mathematica
In[1]:= f[{{1, 0}, {0, 1}}] == Inverse[m]  (* a matrix of right-hand sides solves column by column *)
```

```mathematica
In[1]:= f["MatrixDimensions"]  (* properties are queried with strings *)
```

```mathematica
In[1]:= f["Properties"]  (* the available properties *)
```

```mathematica
In[1]:= fn = LinearSolve[N[m]]; fn[{1., 2.}]  (* a machine matrix is factored once and reused *)
```

```mathematica
In[1]:= Round[fn["ConditionNumber"]]  (* a condition estimate taken from the factorization *)
```

```mathematica
In[1]:= fc = LinearSolve[{{1, I}, {0, 2}}]; fc[{1, 1}, "C"]  (* the mode "C" solves with the conjugate transpose *)
```

```mathematica
In[1]:= s = SparseArray[{Band[{1, 1}] -> 4., Band[{1, 2}] -> -1., Band[{2, 1}] -> -1.}, {5, 5}]; Norm[s . LinearSolve[s][ConstantArray[1., 5]] - ConstantArray[1., 5]] < 10^-12  (* a sparse banded matrix *)
```

### Notes

- `LinearSolve[m]` returns `LinearSolveFunction[{rows, cols}, {key, m, {opts}}]`. Applying it to `b` solves `m . x == b`. A square machine or arbitrary-precision matrix is factored once and the factor is reused.
- A second argument picks the system: `"N"` (default), `"T"` (transpose), `"C"` (conjugate transpose), `"J"` (conjugate).
- A wrong-length right-hand side gives `LinearSolveFunction::lslc`. Singular (`LinearSolve::sing1`) and rectangular (`LinearSolve::sqmat1`) matrices give an object that solves from scratch on each call.
- The `key` in the printed form is a session counter, so do not rely on it. `"ConditionNumber"` is available only for machine factors, otherwise it is `Missing["NotAvailable"]`. Attributes: `Protected`.
