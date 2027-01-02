# FindMaximum

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FindMaximum[f, {x, x0}]`**

searches for a local maximum of f starting from x = x0.

**`FindMaximum[f, {x, x0, x1}]`**

derivative-free 1D search (Brent on -f) using x0 and x1 as the first two values of x; not bounds.

**`FindMaximum[f, {x, xstart, xmin, xmax}]`**

bracketed 1D Brent search on \[xmin, xmax\] starting from xstart.

**`FindMaximum[f, {{x, x0}, {y, y0}, ...}]`**

n-D local maximum from a user-supplied start.

**`FindMaximum[f, {x, y, ...}]`**

n-D local maximum auto-starting each variable at 0.

**`FindMaximum[{f, cons}, vars]`**

local maximum subject to box and Inequality constraints.

<details>
<summary>Notes</summary>

Methods (Method -\> ...):

```text
Automatic           picks Brent for 1D, QuasiNewton (BFGS) for n-D.
"Brent"             derivative-free golden-section + parabolic interpolation; 1D only; honours MPFR WorkingPrecision.
"QuasiNewton"       BFGS with cubic line search; uses analytic Gradient if given, otherwise central differences; default for n>=2; honours MPFR WorkingPrecision.
```

"ConjugateGradient" Polak-Ribiere CG with line search; lower memory than BFGS for large n; gradient-based.

```text
"Newton"            full Hessian step via modified Cholesky factorization; falls back to a steepest-descent step when the Hessian is not negative definite or unavailable.
"LBFGSB"            limited-memory BFGS (history 10) with box constraints via active-set projection; O(m*n) per step, so it scales to large n where QuasiNewton's dense Hessian is O(n^2); aliases "LBFGS", "LimitedMemoryBFGS" (a Mathilda extension).
"Powell"            derivative-free conjugate directions with Brent line search; no gradient, so it suits non-smooth or black-box objectives; supports box bounds (not general constraints); alias "PrincipalAxis".
"NelderMead"        derivative-free downhill simplex; no gradient; robust on smooth black-box objectives (weak on non-smooth -- prefer "Powell" there); supports box bounds (not general constraints).
"TNC"               Hessian-free truncated Newton: inner conjugate gradient solving the Newton system via Hessian-vector products (finite differences of the gradient), with active-set box bounds; O(n) memory, so it scales where "Newton" (full symbolic Hessian) cannot, using truer curvature than "LBFGSB"; general constraints via the penalty wrapper; alias "TruncatedNewton".
"SLSQP"             sequential least-squares QP (Han-Powell SQP) for smooth constrained problems: each step solves a QP (BFGS Lagrangian-Hessian, linearized constraints) accepted by an L1-penalty line search; handles equality, inequality AND box constraints DIRECTLY (not via the penalty wrapper), so it reaches the true constrained optimum with super-linear local convergence; reduces to damped-BFGS when unconstrained; alias "SequentialQuadraticProgramming".
"COBYLA"            Powell's derivative-free linear-approximation trust-region method: models f and every constraint by a linear approximation and solves a two-stage trust-region LP (feasibility then objective) with an L-infinity penalty merit; the only derivative-free method that accepts general (non-box) constraints, so it suits non-smooth / black-box CONSTRAINED objectives; equalities handled by splitting; machine precision only.
"COBYQA"            derivative-free trust-region SQP with QUADRATIC interpolation models (vs COBYLA's linear): captures curvature, so it converges tighter on smooth problems and navigates curved valleys (Rosenbrock) that COBYLA cannot; handles equality + inequality + bound constraints natively; machine precision only.
"NewtonCG"          line-search truncated Newton: inner CG solves the Newton system via Hessian-vector products with negative-curvature truncation, then a Wolfe line search; Hessian-free, scales to large n; UNCONSTRAINED (rejects constraints, ignores bounds); alias "Newton-CG".
"Dogleg"            trust-region Powell dogleg: blends the Cauchy and Newton points on the dense Hessian along the dogleg path; falls back to steepest-to-boundary when the model is not positive definite; UNCONSTRAINED; alias "dogleg".
"TrustNCG"          trust-region Steihaug-Toint truncated CG using Hessian-vector products only; Hessian-free; UNCONSTRAINED; aliases "trust-ncg", "TrustRegionNewtonCG".
"TrustExact"        trust-region with a near-exact More-Sorensen subproblem on the dense Hessian (Levenberg shift + hard-case branch); handles indefinite Hessians dogleg cannot; UNCONSTRAINED; alias "trust-exact".
"TrustKrylov"       trust-region GLTR: Lanczos-tridiagonalize the Hessian in the Krylov space of the gradient (Hessian-vector products), solve the tridiagonal subproblem exactly; Hessian-free, handles the indefinite/hard case; UNCONSTRAINED; alias "trust-krylov".
```

Options:

```text
Method              algorithm selector (see above).
WorkingPrecision    MachinePrecision (double) or a positive digit count (MPFR; honoured by Brent and BFGS).
MaxIterations       positive integer cap on outer iterations; default 500.
AccuracyGoal        Automatic | Infinity | digits; absolute tolerance on |f| (and |x| where applicable).
PrecisionGoal       Automatic | Infinity | digits; relative tolerance on step size.
Gradient            Automatic (finite differences) or an explicit list { dfdx1, dfdx2, ... } in the same order as vars.  The gradient is taken with respect to f, not -f.
StepMonitor         :> body run after each accepted step, with the variables locally bound to their current values.
EvaluationMonitor   :> body run on every function/gradient evaluation.
```

FindMaximum has HoldAll and effectively uses Block to localize the variables.  Internally maximises by minimising -f, then negates the objective value in the result.  Returns {fmax, {x -\> xmax, ...}}.

</details>

## Examples (17)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= FindMinimum[(x - 3)^2 + 1, {x, 0}]
Out[1]= {1.0, {x -> 3.0}}

In[2]:= FindMinimum[x Cos[x], {x, 2}]
Out[2]= {-3.28837, {x -> 3.42562}}

In[3]:= FindMinimum[x Cos[x], {x, 7, 1, 15}]
Out[3]= {-9.47729, {x -> 9.52933}}

In[4]:= FindMinimum[Sin[x] Sin[2 y], {{x, 2}, {y, 2}}]
Out[4]= {-1.0, {x -> 1.5708, y -> 2.35619}}

In[5]:= FindMinimum[(1-x)^2 + 100 (y-x^2)^2, {{x, 0}, {y, 0}}]
Out[5]= {2.00038*^-28, {x -> 1.0, y -> 1.0}}

In[6]:= FindMaximum[Cos[x], {x, 0}]
Out[6]= {1.0, {x -> -1.32388*^-14}}
```

### Options (1)

```mathematica
In[7]:= FindMinimum[(x - Pi)^2, {x, 0}, WorkingPrecision -> 50]
Out[7]= {0.*^-50, {x -> 3.1415926535897932384626433832795028841971693993751}}
```

### Worked examples (1)

```mathematica
In[8]:= FindMinimum[Sum[(v[i]-i)^2, {i,1,3}], Table[v[i], {i,1,3}]]
Out[8]= {0.0, {v[1] -> 1.0, v[2] -> 2.0, v[3] -> 3.0}}
```

### Applications (9)

The maximum value and its position

```mathematica
In[9]:= FindMaximum[x Exp[-x], {x, 0}]
Out[9]= {0.367879, {x -> 1.0}}
```

Two variables

```mathematica
In[10]:= FindMaximum[Sin[x] Sin[2 y], {{x, 1}, {y, 1}}]
Out[10]= {1.0, {x -> 1.5708, y -> 0.785398}}
```

With a constraint

```mathematica
In[11]:= FindMaximum[{x y, x + 2 y == 8}, {x, y}]
Out[11]= {8.0, {x -> 4.0, y -> 2.0}}
```

Start at 1 and stay between 0 and 3

```mathematica
In[12]:= FindMaximum[x (10 - x), {x, 1, 0, 3}]
Out[12]= {21.0, {x -> 3.0}}
```

Choose the method

```mathematica
In[13]:= FindMaximum[Exp[-(x - 1)^2 - (y - 2)^2], {{x, 0}, {y, 1}}, Method -> "ConjugateGradient"]
Out[13]= {1.0, {x -> 1.0, y -> 2.0}}
```

Twenty digits

```mathematica
In[14]:= FindMaximum[Sin[x], {x, 1}, WorkingPrecision -> 20]
Out[14]= {1.0000000000000000000, {x -> 1.5707963267948966192}}
```

Lower accuracy is enough

```mathematica
In[15]:= FindMaximum[x Exp[-x], {x, 0}, AccuracyGoal -> 5, PrecisionGoal -> 5]
Out[15]= {0.367879, {x -> 1.0}}
```

Relation to FindMinimum

```mathematica
In[16]:= First[FindMaximum[Sin[x], {x, 1}]] == -First[FindMinimum[-Sin[x], {x, 1}]]
Out[16]= True
```

Maximum likelihood for 7 successes in 10 trials: p = 0.7

```mathematica
In[17]:= FindMaximum[Log[p^7 (1 - p)^3], {p, 0.5}]
Out[17]= {-6.10864, {p -> 0.7}}
```

## Implementation notes

**Algorithm.** `findmax_driver_named` negates the function, runs the `FindMinimum` driver on it, and changes the sign of the reported value. For `{f, cons}` only `f` is negated. Method choice is that of `FindMinimum`: Brent's method for one free variable, BFGS with a strong-Wolfe line search for several, Levenberg-Marquardt when the negated function is a sum of squares, Powell's method for two starts for each variable, and sequential quadratic programming or an augmented Lagrangian for general constraints.

**Data structures.** As for `FindMinimum`: arrays of doubles or MPFR numbers, and compiled programs for the function, its gradient and the constraints.

**Complexity / limits.** As for `FindMinimum`. The search is local. Messages carry the name `FindMaximum`. The attributes are `HoldAll` and `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [FindMinimum](../../numerical-calculus/FindMinimum/), [Block](../../scoping-constructs/Block/), [FindRoot](../../calculus/FindRoot/), [NMinimize](../../numerical-calculus/NMinimize/), [And](../../control-flow/And/), [MachinePrecision](../../mathematical-constants/MachinePrecision/), [D](../../calculus/D/), [Abs](../../arithmetic/Abs/)

- J. Nocedal, S. J. Wright, *Numerical Optimization*, 2nd ed. (Springer, 2006).
- Source: [`src/numerical_calculus/findmin_driver.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/findmin_driver.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_findmin.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin.c)
- Tests: [`tests/test_findmin_cobyla.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin_cobyla.c)
- Tests: [`tests/test_findmin_cobyqa.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin_cobyqa.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `AccuracyGoal` | `Automatic` | Digits of absolute accuracy. `Automatic` is half the working precision, `Infinity` turns the test off. |
| `Compiled` | `Automatic` | `True` and `Automatic` compile the function when possible. `False` always uses the interpreter. |
| `EvaluationMonitor` | `None` | An expression, given with `:>`, evaluated at each evaluation of the function. |
| `Gradient` | `Automatic` | `Automatic`: derivatives from `D`, or difference quotients where that fails. Or the list of derivatives itself. |
| `MaxIterations` | `Automatic` | A positive integer, `Infinity`, or `Automatic` (500). |
| `Method` | `Automatic` | See below. |
| `PerformanceGoal` | `$PerformanceGoal` | `"Speed"`, `"Quality"` or `Automatic`. Accepted. It does not change the search. |
| `PrecisionGoal` | `Automatic` | Digits of relative accuracy. `Automatic` is half the working precision, `Infinity` turns the test off. |
| `StepMonitor` | `None` | An expression, given with `:>`, evaluated after each step. |
| `WorkingPrecision` | `MachinePrecision` | The number of digits used in the computation. |

Values of `Method`. Settings go in a list, such as `{"Newton", "StepControl" -> "TrustRegion"}`.

| Method | Algorithm and use |
|---|---|
| `Automatic` | `"Brent"` for one variable without constraints, `"LevenbergMarquardt"` for a sum of squares, `"PrincipalAxis"` if every variable has two starting values, `"QuasiNewton"` otherwise. Linear constraints use `"SLSQP"`. |
| `"Brent"` | Golden-section search with parabolic interpolation. One variable, no derivatives. |
| `"QuasiNewton"` | BFGS: builds an approximate second derivative from gradients. The general choice. `"StepMemory" -> m` keeps only `m` steps. |
| `"LBFGSB"`, `"LBFGS"`, `"LimitedMemoryBFGS"` | BFGS with a memory of 10 steps and bounds. For many variables. |
| `"Newton"` | Newton's method with exact second derivatives. Few variables, fast near the optimum. Settings `"Hessian"` and `"StepControl"` (`"LineSearch"` or `"TrustRegion"`). |
| `"ConjugateGradient"` | Polak-Ribiere conjugate gradients. Many variables, little memory. |
| `"Gradient"`, `"SteepestDescent"` | Steps along the gradient. Simple and slow. |
| `"LevenbergMarquardt"`, `"GaussNewton"` | For a sum of squares only. Other functions use `"QuasiNewton"`, with a message. |
| `"TNC"`, `"TruncatedNewton"` | Newton steps solved approximately by conjugate gradients, with bounds. Many variables. |
| `"NewtonCG"`, `"TrustNCG"`, `"TrustKrylov"` | The same idea without bounds, with a line search or a trust region. Only products with the second derivative are needed. |
| `"Dogleg"`, `"TrustExact"` | Trust-region methods with the full matrix of second derivatives. `"TrustExact"` copes with saddle points. |
| `"PrincipalAxis"`, `"Powell"` | Line searches along changing directions, without derivatives. No general constraints. |
| `"NelderMead"` | A moving simplex, without derivatives. For functions that are not smooth. No general constraints. |
| `"SLSQP"`, `"SequentialQuadraticProgramming"`, `"InteriorPoint"` | Sequential quadratic programming. For smooth problems with general constraints. |
| `"COBYLA"` | Linear models in a trust region, without derivatives. Accepts all constraints. |
| `"COBYQA"` | Quadratic models in a trust region, without derivatives. Accepts all constraints, and is more accurate than `"COBYLA"`. |

### Notes

- The result is `{fmax, {x -> x0, ...}}`. Only a local maximum is found, and which one depends on the start. Use `NMaximize` to search globally and `Maximize` for an exact answer.
- The variable forms are those of `FindMinimum`. Plain names start at 1.
- A function without a maximum gives `FindMaximum::cvmit` and a meaningless large point.
- See also `FindMinimum`, `FindArgMax`, `FindMaxValue`, `NMaximize`, `Maximize`.
