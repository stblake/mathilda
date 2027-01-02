# Minimize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Minimize[f, x]`**

minimizes f exactly with respect to x.

**`Minimize[f, {x, y, ...}]`**

exact minimum with respect to several variables.

**`Minimize[{f, cons}, vars]`**

exact minimum of f subject to the constraints cons (a single constraint or an And of equalities (==), inequalities (\<, \<=, \>, \>=) and chained inequalities a \<= x \<= b; additional list elements {f, c1, c2, ...} are implicitly And-ed; Element\[{vars}, Integers\] over every variable selects the Integers domain).

**`Minimize[..., dom]`**

constrains the variables to the domain dom (Reals, the default, or Integers).

<details>
<summary>Notes</summary>

Minimize finds a GLOBAL minimum and returns {f\_min, {x -\> x\_min, ...}}.  Exact input yields an exact result (Integer / Rational / radical / Root\[\] values, radical answers in simplified form); with inexact (approximate) input it calls NMinimize.  Special return forms: {-Infinity, {x -\> Indeterminate, ...}} with the Minimize::natt message when f is unbounded below, and {Infinity, {x -\> Indeterminate, ...}} with Minimize::infeas when the constraints are infeasible. Scope over the Reals: univariate polynomial and piecewise (Abs) objectives; multivariate polynomials with isolated critical points, separable sums (minimised block by block, constant multiples included) and flat valleys (positive-dimensional minima, via quantifier elimination); polynomial objectives under polynomial constraints (KKT active-set enumeration, an extreme-value shortcut on compact regions, linear programs); rational objectives p/q whose denominator has a strict sign on the region (a pole on an open boundary is allowed); radical and fractional-power objectives.  Over the Integers: bounded regions (integer linear programs included) and Diophantine equality families.  Every result is backed by an exact decision procedure (Solve/Reduce over the reals, the exact real-algebraic sign oracle); a case that cannot be decided exactly, or an infimum that is not attained, is left unevaluated rather than guessed. Option TimeConstraint -\> t (default 30 seconds; Infinity for no limit) bounds the whole call; on expiry the expression is left unevaluated.  Minimize is Protected (not HoldAll).

</details>

## Examples (33)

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

### Applications (14)

The minimum value and a point where it is reached

```mathematica
In[20]:= Minimize[x^2 - 4 x + 1, x]
Out[20]= {-3, {x -> 2}}
```

With a constraint

```mathematica
In[21]:= Minimize[{x^2 + y^2, x + 2 y == 5}, {x, y}]
Out[21]= {5, {x -> 1, y -> 2}}
```

Nearest point of a disk to the origin, in exact form

```mathematica
In[22]:= Minimize[{x^2 + y^2, (x - 2)^2 + (y - 3)^2 <= 1}, {x, y}]
Out[22]= {14 - 2 Sqrt[13], {x -> 2 - 2/Sqrt[13], y -> 3 - 3/Sqrt[13]}}
```

Over the integers

```mathematica
In[23]:= Minimize[{x + y, x^2 + y^2 == 25}, {x, y}, Integers]
Out[23]= {-7, {x -> -4, y -> -3}}
```

The global minimum of a curve with two wells

```mathematica
In[24]:= N[Minimize[x^4 - 3 x^2 + x, x]]
Out[24]= {-3.51391, {x -> -1.30084}}
```

A sum of distances is smallest at the median

```mathematica
In[25]:= Minimize[Abs[x - 1] + Abs[x - 4] + Abs[x - 6], x]
Out[25]= {5, {x -> 4}}
```

A rational function

```mathematica
In[26]:= Minimize[{(x^2 + 1)/(x + 2), x >= 0}, x]
Out[26]= {-4 + 2 Sqrt[5], {x -> -2 + Sqrt[5]}}
```

A transcendental function of one variable

```mathematica
In[27]:= Minimize[Exp[x] + Exp[-x], x]
Out[27]= {2, {x -> 0}}
```

Unbounded below: a message and -Infinity

```mathematica
In[28]:= Minimize[x^3, x]
Out[28]= {-Infinity, {x -> Indeterminate}}
```

No point satisfies the constraint

```mathematica
In[29]:= Minimize[{x, x^2 + 1 <= 0}, x]
Out[29]= {Infinity, {x -> Indeterminate}}
```

The lower bound 0 is not reached: the input is returned

```mathematica
In[30]:= Minimize[{x, x > 0}, x]
Out[30]= Minimize[{x, x > 0}, x]
```

Inexact numbers: the answer comes from NMinimize

```mathematica
In[31]:= Minimize[2.5 x^2 - 3 x, x]
Out[31]= {-0.9, {x -> 0.6}}
```

Give up after 5 seconds

```mathematica
In[32]:= Minimize[x^2 + y^2 + x y - 3 x, {x, y}, TimeConstraint -> 5]
Out[32]= {-3, {x -> 2, y -> -1}}
```

Put the point back into the function

```mathematica
In[33]:= x^2 + y^2 /. Last[Minimize[{x^2 + y^2, x + 2 y == 5}, {x, y}]]
Out[33]= 5
```

## Implementation notes

**Algorithm.** `mz_run` splits the function from the constraints and reads variables, domain and time limit. Inexact input goes to `NMinimize` (`mz_numeric_fallback`). Over the reals, `mz_rad_walk` replaces radicals by new variables and `mz_rational_solve` turns a quotient into a polynomial problem. Without constraints `mz_unconstrained_min` tries one-variable pieces (`mz_univar_piecewise`), one-variable polynomials (`mz_univar_poly`), separable sums (`mz_separable_min`), isolated critical points (`mz_exact_poly`) and quantifier elimination (`mz_qe_infimum`). With constraints it eliminates variables fixed by equations, then solves the Karush-Kuhn-Tucker system for each set of active inequalities. The best candidate must be a proved lower bound, by `Reduce` or because the region is compact. `mz_integer_opt` handles the integers.

**Data structures.** Candidate points are rows of exact numbers from `Solve`. They are ordered by an exact sign test for algebraic numbers, `rru_sign_compare`. If it cannot decide, the call returns unevaluated.

**Complexity / limits.** Cylindrical decomposition is doubly exponential in the number of variables, so two or three variables of moderate degree are practical. At most 6 inequalities and 2 million integer points are examined. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Maximize](../../calculus/Maximize/), [ArgMin](../../calculus/ArgMin/), [ArgMax](../../calculus/ArgMax/), [Protected](../../expression-information/Protected/), [Plus](../../arithmetic/Plus/), [Times](../../arithmetic/Times/), [Exp](../../elementary-functions/Exp/), [Sin](../../elementary-functions/Sin/)

- H. W. Kuhn, A. W. Tucker, Nonlinear programming, Proc. Second Berkeley Symp. on Mathematical Statistics and Probability (1951) 481-492.
- F. John, Extremum problems with inequalities as subsidiary conditions, in Studies and Essays Presented to R. Courant (Interscience, 1948) 187-204.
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
| `Method` | `Automatic` | Used only for inexact input, where it goes to `NMinimize`: `"NelderMead"`, `"DifferentialEvolution"`, `"SimulatedAnnealing"`, `"RandomSearch"` and so on. Exact input ignores it: the method follows from the form of the problem. |
| `TimeConstraint` | `30` | CPU seconds for the whole call. When they are used up the input is returned. `Infinity` removes the limit. |
| `WorkingPrecision` | `MachinePrecision` | Used only for inexact input, where it goes to `NMinimize`. |

How an exact problem is solved:

| Problem | Method |
|---|---|
| Polynomial in one variable | The sign of the leading term, and the real roots of the derivative. |
| `Abs`, `Max`, `Min`, `Piecewise` in one variable | Each piece is solved on its own interval. |
| Sine, cosine, exponential and similar, one variable | The real zeros of the derivative, and the limits at infinity. |
| Sum of parts with no common variable | Each part on its own. |
| Polynomial in several variables | The points where the gradient vanishes, and a proof with `Reduce` that the least value found is a lower bound. |
| Polynomial constraints | The Karush-Kuhn-Tucker equations for every choice of active inequalities, at most 6 of them. |
| Radicals or a quotient | New variables turn the problem into a polynomial one. |
| `Integers` | `Solve` over the integers, or a search of a bounded box. |

### Notes

- The result is `{fmin, {x -> x0, ...}}`. Constraints can be joined with `&&` or listed after the function.
- An answer is given only when it is proved to be the global minimum. Otherwise the input is returned unevaluated.
- If several points reach the minimum, one of them is returned.
- An unbounded problem gives `-Infinity` with `Minimize::natt`. One without feasible points gives `Infinity` with `Minimize::infeas`. In both cases the variables are `Indeterminate`.
- The domain is `Reals` (default) or `Integers`. A mixture of integer and real variables is not supported. Neither are symbolic parameters.
- See also `Maximize`, `MinValue`, `ArgMin`, `NMinimize`, `FindMinimum`, `Reduce`.
