# Maximize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Maximize[f, x]`**

maximizes f exactly with respect to x.

**`Maximize[f, {x, y, ...}] / Maximize[{f, cons}, vars] / Maximize[..., dom]`**

as Minimize, for the global maximum.

<details>
<summary>Notes</summary>

Maximize (Protected, not HoldAll) shares Minimize's engine, scope, the TimeConstraint option (bounding the whole call), and constraint/domain handling; internally it maximises by minimising -f and negates the objective value in the result.  Returns {f\_max, {x -\> x\_max, ...}}, {Infinity, {x -\> Indeterminate, ...}} with Maximize::natt when f is unbounded above, or {-Infinity, ...} with Maximize::infeas when the constraints are infeasible.

</details>

## Examples (31)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (9)

```mathematica
In[1]:= Minimize[2 x^2 - 3 x + 5, x]
Out[1]= {31/8, {x -> 3/4}}

In[2]:= Minimize[Expand[(x - 1) (x - 2) (x - 4) (x - 7) (x - 9) (x - 10)], x]
Out[2]= {-35721/64, {x -> 11/2}}

In[3]:= Minimize[x^2 + y^2, {x, y}]
Out[3]= {0, {x -> 0, y -> 0}}

In[4]:= Minimize[{x + y, x^2 + y^2 <= 1}, {x, y}]
Out[4]= {-Sqrt[2], {x -> -1/Sqrt[2], y -> -1/Sqrt[2]}}

In[5]:= Minimize[{2 x + 3 y - z, 1 <= x + y + z <= 2 && 1 <= x - y + z <= 2 && x - y - z == 3}, {x, y, z}]
Out[5]= {3, {x -> 2, y -> -1/2, z -> -1/2}}

In[6]:= Minimize[{x + y, x^2 < -1}, {x, y}] Minimize::infeas: The constraints are infeasible; the feasible region is empty.

In[7]:= Maximize[-x^2, x]
Out[7]= {0, {x -> 0}}
```

Inexact input -> NMinimize

```mathematica
In[8]:= Minimize[2.5 x^2 - 3 x, x]
Out[8]= {-0.9, {x -> 0.6}}
```

Flat valley along x y == 3

```mathematica
In[9]:= Minimize[(x y - 3)^2 + 1, {x, y}]
Out[9]= {1, {x -> -1, y -> -3}}
```

### Worked examples (10)

```mathematica
In[10]:= Minimize[{x^2+y^2, (x-2)^2+(y-3)^2==1}, {x,y}]
Out[10]= {14 - 2 Sqrt[13], {x -> 2 - 2/Sqrt[13], y -> 3 - 3/Sqrt[13]}}

In[11]:= Power[g, p/q]
Out[11]= g^(p/q)

In[12]:= Minimize[{Sqrt[x+Sqrt[x]]+Sqrt[x-Sqrt[x]], x>=1}, x]
Out[12]= {Sqrt[2], {x -> 1}}

In[13]:= Minimize[Sum[Abs[x-i^2], {i,1,10}], x]
Out[13]= {275, {x -> 25}}

In[14]:= Minimize[x^2+Abs[x-2], x]
Out[14]= {7/4, {x -> 1/2}}

In[15]:= Minimize[{Abs[x-1]+Abs[x-2]+Abs[x-6], -20<=x<=20}, x]
Out[15]= {5, {x -> 2}}

In[16]:= Maximize[{Abs[x^2-4]+x, -3<=x<=3}, x]
Out[16]= {8, {x -> 3}}

In[17]:= Minimize[{Abs[x], x<=-2 || x>=1}, x]
Out[17]= {1, {x -> 1}}

In[18]:= Maximize[{Abs[x], x>=0}, x]
Out[18]= {Infinity, {x -> Indeterminate}}

In[19]:= Minimize[{x+y, x^2+y^2==25}, {x,y}, Integers]
Out[19]= {-7, {x -> -4, y -> -3}}
```

### Applications (12)

The largest product for a given sum

```mathematica
In[20]:= Maximize[{x y, x + y == 10}, {x, y}]
Out[20]= {25, {x -> 5, y -> 5}}
```

Two points tie, and one is reported

```mathematica
In[21]:= Maximize[-x^4 + 2 x^2 + 1, x]
Out[21]= {2, {x -> -1}}
```

A periodic function

```mathematica
In[22]:= Maximize[Sin[x], x]
Out[22]= {1, {x -> 1/2 Pi}}
```

A piecewise function

```mathematica
In[23]:= Maximize[Max[-x^2, -1], x]
Out[23]= {0, {x -> 0}}
```

A linear program

```mathematica
In[24]:= Maximize[{3 x + 2 y, x + y <= 4 && x + 3 y <= 6 && x >= 0 && y >= 0}, {x, y}]
Out[24]= {12, {x -> 4, y -> 0}}
```

An integer program

```mathematica
In[25]:= Maximize[{5 x + 4 y, 6 x + 4 y <= 24 && x + 2 y <= 6 && x >= 0 && y >= 0}, {x, y}, Integers]
Out[25]= {20, {x -> 4, y -> 0}}
```

A function with radicals

```mathematica
In[26]:= Maximize[{Sqrt[x] + Sqrt[1 - x], 0 <= x <= 1}, x]
Out[26]= {Sqrt[2], {x -> 1/2}}
```

The inequality of the arithmetic and geometric means

```mathematica
In[27]:= Maximize[{x y z, x + y + z == 3 && x >= 0 && y >= 0 && z >= 0}, {x, y, z}]
Out[27]= {1, {x -> 1, y -> 1, z -> 1}}
```

Unbounded above: a message and Infinity

```mathematica
In[28]:= Maximize[x^3 - x, x]
Out[28]= {Infinity, {x -> Indeterminate}}
```

Inexact numbers: the answer comes from NMaximize

```mathematica
In[29]:= Maximize[3. x - x^2, x]
Out[29]= {2.25, {x -> 1.5}}
```

Give up after 5 seconds

```mathematica
In[30]:= Maximize[x - x^2, x, TimeConstraint -> 5]
Out[30]= {1/4, {x -> 1/2}}
```

Relation to Minimize

```mathematica
In[31]:= First[Maximize[x - x^2, x]] == -First[Minimize[x^2 - x, x]]
Out[31]= True
```

## Implementation notes

**Algorithm.** `builtin_maximize` calls `mz_run` with its maximum flag set. The driver minimizes `-f` exactly as `Minimize` does and changes the sign of the value at the end with `mz_negate_value`. The stages are the same: radicals and quotients are made polynomial (`mz_rad_walk`, `mz_rational_solve`), then one-variable, separable, critical-point, Karush-Kuhn-Tucker and quantifier-elimination solvers run, or the integer engine `mz_integer_opt`. Inexact input goes to `NMaximize`. Messages carry the name `Maximize`.

**Data structures.** As for `Minimize`: exact candidate points from `Solve`, ordered by the exact sign test `rru_sign_compare`. Extra variables made for radicals and multipliers are removed from the result.

**Complexity / limits.** As for `Minimize`. Proofs by cylindrical decomposition limit the practical size to two or three variables of moderate degree, and there can be at most 6 inequalities. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Minimize](../../calculus/Minimize/), [ArgMin](../../calculus/ArgMin/), [ArgMax](../../calculus/ArgMax/), [Protected](../../expression-information/Protected/), [Plus](../../arithmetic/Plus/), [Times](../../arithmetic/Times/), [Exp](../../elementary-functions/Exp/), [Sin](../../elementary-functions/Sin/)

- H. W. Kuhn, A. W. Tucker, Nonlinear programming, Proc. Second Berkeley Symp. on Mathematical Statistics and Probability (1951) 481-492.
- G. E. Collins, Quantifier elimination for real closed fields by cylindrical algebraic decomposition, LNCS 33 (1975) 134-183.
- Source: [`src/calculus/minimize.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/minimize.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_lean_certify.c`](https://github.com/stblake/mathilda/blob/main/tests/test_lean_certify.c)
- Tests: [`tests/test_lean_exact.c`](https://github.com/stblake/mathilda/blob/main/tests/test_lean_exact.c)
- Tests: [`tests/test_lean_verify.c`](https://github.com/stblake/mathilda/blob/main/tests/test_lean_verify.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | Used only for inexact input, where it goes to `NMaximize`, with names such as `"NelderMead"` or `"DifferentialEvolution"`. Exact input ignores it. |
| `TimeConstraint` | `30` | CPU seconds for the whole call. When they are used up the input is returned. `Infinity` removes the limit. |
| `WorkingPrecision` | `MachinePrecision` | Used only for inexact input, where it goes to `NMaximize`. |

An exact problem is solved by minimizing the negative of the function. The table on the `Minimize` page lists the method for each kind of problem.

### Notes

- The result is `{fmax, {x -> x0, ...}}`. The argument forms and the domains are those of `Minimize`.
- An answer is given only when it is proved to be the global maximum. Otherwise the input is returned unevaluated.
- An unbounded problem gives `Infinity` with `Maximize::natt`. One without feasible points gives `-Infinity` with `Maximize::infeas`.
- See also `Minimize`, `MaxValue`, `ArgMax`, `NMaximize`, `FindMaximum`.
