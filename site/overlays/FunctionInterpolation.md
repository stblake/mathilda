### Worked examples

```mathematica
In[1]:= s = FunctionInterpolation[Sin[x], {x, 0, 6}]  (* An approximating function for Sin on an interval *)
In[2]:= {s[1.], Sin[1.]}  (* Use it like any function *)
In[3]:= s'[1.]  (* It has derivatives *)
In[4]:= NIntegrate[s[x], {x, 0, 3}]  (* And can be integrated *)
```

```mathematica
In[1]:= h = FunctionInterpolation[NIntegrate[Exp[x y], {y, 0, 1}], {x, 0, 1}];
In[2]:= {h[0.3], (Exp[0.3] - 1)/0.3}  (* Useful when each value is expensive, as with this integral *)
```

```mathematica
In[1]:= m = FunctionInterpolation[x y, {x, 0, 1}, {y, 0, 2}]  (* Two variables *)
In[2]:= m[0.5, 1.5]
```

```mathematica
In[1]:= Length[FunctionInterpolation[Sin[x], {x, 0, 6}]["Grid"]]  (* The number of points in the table *)
In[2]:= Length[FunctionInterpolation[Sin[x], {x, 0, 6}, PrecisionGoal -> 3]["Grid"]]  (* A lower goal needs fewer *)
In[3]:= Length[FunctionInterpolation[Sin[x], {x, 0, 6}, MaxRecursion -> 0, InterpolationPoints -> 21]["Grid"]]  (* A fixed grid *)
```

```mathematica
In[1]:= k = FunctionInterpolation[Exp[x], {x, 0, 1}, InterpolationPrecision -> 30, PrecisionGoal -> 20, InterpolationOrder -> 8];
In[2]:= Abs[k[1/3] - Exp[1/3]] < 10^-20  (* High precision needs a higher order *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `AccuracyGoal` | `Automatic` | Digits of absolute accuracy. `Automatic` is `Infinity`: only the relative goal counts. |
| `InterpolationOrder` | `3` | The degree of the polynomial pieces, from 1 to 20. |
| `InterpolationPoints` | `11` | The number of points of the first grid: an integer, or a list with one for each variable. |
| `InterpolationPrecision` | `Automatic` | The precision of the stored values. `Automatic` and `MachinePrecision` store machine numbers. |
| `MaxRecursion` | `6` | How many times the grid can be refined. `0` keeps the first grid. |
| `PrecisionGoal` | `Automatic` | Digits of relative accuracy. `Automatic` is half of `InterpolationPrecision`. |

### Notes

- The expression is evaluated anew at every point, with numbers for the variables. So it can contain `NIntegrate`, `FindRoot` or `Module`.
- Every value must be a real number. Otherwise `FunctionInterpolation::nreal` is given and the input is returned.
- With `f[x]` near zero the relative goal is hard to meet. Set `AccuracyGoal` to save points.
- See also `Interpolation`, `InterpolatingFunction`, `ListInterpolation`, `NDSolve`.
