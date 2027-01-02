### Worked examples

```mathematica
In[1]:= RSolveValue[{a[n + 1] == 3 a[n], a[0] == 2}, a[n], n]  (* The solution itself, without a rule *)
In[2]:= RSolveValue[a[n + 2] == a[n], a[n], n]  (* The general solution has two constants *)
In[3]:= RSolveValue[{a[n + 1] == a[n] + n, a[0] == 0}, a, n]  (* Ask for a to get a pure function *)
In[4]:= RSolveValue[{a[n + 1] == a[n] + n, a[0] == 0}, a, n][100]  (* It can be applied at once *)
```

```mathematica
In[1]:= RSolveValue[{a[n + 1] == a[n] + n^2, a[1] == 0}, a[n], n] // Factor  (* A sum of squares *)
In[2]:= RSolveValue[{a[n + 1] == a[n]^2, a[0] == 3}, a[n], n]  (* A nonlinear equation *)
In[3]:= RSolveValue[{a[n + 1] == a[n] + b[n], b[n + 1] == 2 b[n], a[0] == 0, b[0] == 1}, {a[n], b[n]}, n]  (* A system gives a list *)
In[4]:= RSolveValue[a[n + 1] == 5 a[n], a[n], n, GeneratedParameters -> K]
```

```mathematica
In[1]:= RSolveValue[{h[n + 1] == 2 h[n] + 1, h[0] == 0}, h, n][64]  (* Moves for 64 disks in the Tower of Hanoi *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `GeneratedParameters` | `C` | The head of the constants. It is accepted although `Options[RSolveValue]` is empty. |

The methods are those of `RSolve`, chosen from the form of the equation.

### Notes

- `RSolveValue` returns the value that `RSolve` puts on the right of its rule. Given `a[n]` it returns an expression, given `a` a pure function, and given a list a list.
- Only one solution is returned. Inconsistent initial conditions give `$Failed`.
- See also `RSolve`, `DSolve`.
