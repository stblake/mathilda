### Worked examples

```mathematica
In[1]:= RSolve[a[n + 1] == 2 a[n], a[n], n]  (* The general solution has the constant C[1] *)
In[2]:= RSolve[{a[n + 1] == 2 a[n] + 1, a[0] == 0}, a[n], n]  (* With an initial condition *)
In[3]:= RSolve[a[n] == 3 a[n - 1], a, n]  (* Ask for a to get a pure function *)
```

```mathematica
In[1]:= RSolve[{f[n] == f[n - 1] + f[n - 2], f[0] == 0, f[1] == 1}, f[n], n]  (* The Fibonacci numbers *)
In[2]:= f[10] /. First[RSolve[{f[n] == f[n - 1] + f[n - 2], f[0] == 0, f[1] == 1}, f, n]] // Simplify
```

```mathematica
In[1]:= RSolve[a[n + 1] == (n + 1) a[n], a[n], n]  (* A variable coefficient *)
In[2]:= RSolve[(n + 2) a[n + 2] - (2 n + 3) a[n + 1] + (n + 1) a[n] == 0, a[n], n]  (* Second order with polynomial coefficients *)
In[3]:= RSolve[a[n + 1] == a[n]/(1 + a[n]), a[n], n]  (* A nonlinear equation of Riccati type *)
In[4]:= RSolve[{a[n + 1] == b[n], b[n + 1] == a[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]  (* A system *)
```

```mathematica
In[1]:= RSolve[a[n + 1] == 2 a[n], a[n], n, GeneratedParameters -> K]  (* Another name for the constants *)
In[2]:= RSolve[{a[n + 1] == 2 a[n], a[0] == 1, a[1] == 3}, a[n], n]  (* Contradictory conditions have no solution *)
```

```mathematica
In[1]:= RSolve[{b[n + 1] == (1 + r) b[n] - p, b[0] == L}, b[n], n]  (* The balance of a loan L with interest rate r and payment p *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `GeneratedParameters` | `C` | The head of the constants: with `K` they are `K[1]`, `K[2]`, ... It is accepted although `Options[RSolve]` is empty. |

There is no `Method` option. The method follows from the equation:

| Equation | Method |
|---|---|
| Linear, first order | A product for the homogeneous part and a sum for the rest. |
| Linear, constant coefficients | Roots of the characteristic polynomial, then undetermined coefficients or a convolution sum. |
| Two terms with any shift | A quotient of `Gamma` values. |
| Linear, order 2 to 5, polynomial coefficients | Petkovsek's algorithm Hyper, and reduction of order for the remaining solutions. |
| Linear system | Elimination to one equation by the determinant of the shift operators. |
| Nonlinear, first order | Power laws `c a[n]^k`, quadratic maps of Chebyshev type, and fractional linear maps. |

### Notes

- The result is a list of solutions, each a list of rules. Use `RSolveValue` to get the expression itself.
- Every solution is substituted back into the equations before it is returned. An equation with no solution found stays unevaluated.
- Inconsistent initial conditions give `{}`.
- Shifts must be numbers: equations in `a[2 n]` or `a[q n]` are not solved.
- See also `RSolveValue`, `DSolve`, `Sum`.
