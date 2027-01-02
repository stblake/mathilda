# FunctionInterpolation

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FunctionInterpolation[expr, {x, xmin, xmax}]`**

evaluates expr at numeric x, refining the sample grid adaptively, and returns an InterpolatingFunction approximating expr on \[xmin, xmax\].

**`FunctionInterpolation[expr, {x, xmin, xmax}, {y, ymin, ymax}, ...]`**

interpolates on a tensor-product grid.

<details>
<summary>Notes</summary>

Options: InterpolationOrder (3), InterpolationPoints (11, initial points per dimension), InterpolationPrecision (Automatic = machine; the precision of the stored values), AccuracyGoal (Automatic = Infinity), PrecisionGoal (Automatic = half the InterpolationPrecision), MaxRecursion (6 refinement passes). An interval is bisected while its estimated error exceeds max(10^-AccuracyGoal, 10^-PrecisionGoal |f|).

</details>

## Examples (17)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= f = FunctionInterpolation[NIntegrate[Exp[x y], {y, 0, 1}], {x, 0, 1}];

In[2]:= {f[0.3], (Exp[0.3] - 1)/0.3}
Out[2]= {1.1662, 1.1662}

In[3]:= g = FunctionInterpolation[Exp[x], {x, 0, 1}, InterpolationPrecision -> 30, PrecisionGoal -> 25, InterpolationOrder -> 8];
```

~ 1e-29

```mathematica
In[4]:= g[1/3] - Exp[1/3]
Out[4]= 3.74512966608139206322522622754*^-29
```

### Applications (13)

An approximating function for Sin on an interval

```mathematica
In[5]:= s = FunctionInterpolation[Sin[x], {x, 0, 6}]
Out[5]= InterpolatingFunction[{{0.0, 6.0}}, <>]
```

Use it like any function

```mathematica
In[6]:= {s[1.], Sin[1.]}
Out[6]= {0.841471, 0.841471}
```

It has derivatives

```mathematica
In[7]:= s'[1.]
Out[7]= 0.540302
```

And can be integrated

```mathematica
In[8]:= NIntegrate[s[x], {x, 0, 3}]
Out[8]= 1.98999
```

```mathematica
In[9]:= h = FunctionInterpolation[NIntegrate[Exp[x y], {y, 0, 1}], {x, 0, 1}];
```

Useful when each value is expensive, as with this integral

```mathematica
In[10]:= {h[0.3], (Exp[0.3] - 1)/0.3}
Out[10]= {1.1662, 1.1662}
```

Two variables

```mathematica
In[11]:= m = FunctionInterpolation[x y, {x, 0, 1}, {y, 0, 2}]
Out[11]= InterpolatingFunction[{{0.0, 1.0}, {0.0, 2.0}}, <>]
```

```mathematica
In[12]:= m[0.5, 1.5]
Out[12]= 0.75
```

The number of points in the table

```mathematica
In[13]:= Length[FunctionInterpolation[Sin[x], {x, 0, 6}]["Grid"]]
Out[13]= 322
```

A lower goal needs fewer

```mathematica
In[14]:= Length[FunctionInterpolation[Sin[x], {x, 0, 6}, PrecisionGoal -> 3]["Grid"]]
Out[14]= 21
```

A fixed grid

```mathematica
In[15]:= Length[FunctionInterpolation[Sin[x], {x, 0, 6}, MaxRecursion -> 0, InterpolationPoints -> 21]["Grid"]]
Out[15]= 21
```

```mathematica
In[16]:= k = FunctionInterpolation[Exp[x], {x, 0, 1}, InterpolationPrecision -> 30, PrecisionGoal -> 20, InterpolationOrder -> 8];
```

High precision needs a higher order

```mathematica
In[17]:= Abs[k[1/3] - Exp[1/3]] < 10^-20
Out[17]= True
```

## Implementation notes

**Algorithm.** Each variable starts with an evenly spaced grid. The expression is evaluated at every grid point with the variables bound to numbers. A refinement pass then estimates the error in each interval without new evaluations: the divided difference of order `k + 1` over the nearest `k + 2` points, times the product of the distances from the middle of the interval to `k + 1` of them. An interval is halved if the estimate exceeds the larger of `10^-AccuracyGoal` and `10^-PrecisionGoal Abs[f]`. Passes repeat until every interval meets the goals or `MaxRecursion` is reached. The table is handed to `Interpolation` with `InterpolationOrder -> k`.

**Data structures.** A tensor-product grid of samples, as doubles or as MPFR numbers, and the resulting `InterpolatingFunction`.

**Complexity / limits.** A halved interval adds a whole grid line in several dimensions, so the number of points grows fast with the number of variables. Goals are estimates, not bounds. The attributes are `HoldAll` and `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [InterpolatingFunction](../../functional-programming/InterpolatingFunction/), [Module](../../scoping-constructs/Module/), [Automatic](../../expression-information/Automatic/), [MachinePrecision](../../mathematical-constants/MachinePrecision/), [AccuracyGoal](../../numerical-calculus/AccuracyGoal/), [Infinity](../../mathematical-constants/Infinity/), [PrecisionGoal](../../numerical-calculus/PrecisionGoal/)

- Source: [`src/numerical_calculus/funcinterp.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/funcinterp.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_funcinterp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_funcinterp.c)

## Notes & additional examples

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
