# FindMinimum

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FindMinimum[f, {x, x0}]`**

searches for a local minimum of f starting from x = x0.

**`FindMinimum[f, {x, x0, x1}]`**

derivative-free 1D search (Brent) using x0 and x1 as the first two values of x; they seed the bracket and are not bounds.

**`FindMinimum[f, {x, xstart, xmin, xmax}]`**

bracketed 1D Brent search on \[xmin, xmax\] starting from xstart.

**`FindMinimum[f, {{x, x0}, {y, y0}, ...}]`**

n-D local minimum from a user-supplied start.

**`FindMinimum[f, {x, y, ...}]`**

n-D local minimum auto-starting each variable at 1.

**`FindMinimum[{f, cons}, vars]`**

local minimum subject to box and Inequality constraints; {f, c1, c2, ...} And-s the trailing elements.

**`FindMinimum[f, Table[v[i], {i, 1, n}]]`**

indexed variables v\[k\] (also {v\[1\], v\[2\], ...}); reported over v\[k\].

<details>
<summary>Notes</summary>

Methods (Method -\> ...):

```text
Automatic           picks Brent for 1D, QuasiNewton (BFGS) for n-D.
"Brent"             derivative-free golden-section + parabolic interpolation; 1D only; honours MPFR WorkingPrecision.
"QuasiNewton"       BFGS with cubic line search; uses analytic Gradient if given, otherwise central differences; default for n>=2; honours MPFR WorkingPrecision.
```

"ConjugateGradient" Polak-Ribiere+ CG with a strong-Wolfe line search and Powell restarts; lower memory than BFGS for large n; gradient-based.

```text
"Newton"            full Hessian step via modified Cholesky factorization; falls back to a steepest-descent step when the Hessian is not positive definite or unavailable.
"LBFGSB"            limited-memory BFGS (history 10) with box constraints via active-set projection; O(m*n) per step, so it scales to large n where QuasiNewton's dense Hessian is O(n^2); aliases "LBFGS", "LimitedMemoryBFGS" (a Mathilda extension).
"Powell"            derivative-free conjugate directions with Brent line search and a rotated-basis restart when a cycle stalls (lets it leave the kinks of Abs/Max objectives); no gradient, so it suits non-smooth or black-box objectives, though a local minimum is not guaranteed there; supports box bounds (not general constraints); alias "PrincipalAxis".
"NelderMead"        derivative-free downhill simplex; no gradient; robust on smooth black-box objectives (weak on non-smooth -- prefer "Powell" there); supports box bounds (not general constraints).
"TNC"               Hessian-free truncated Newton: inner conjugate gradient solving the Newton system via Hessian-vector products (finite differences of the gradient), with active-set box bounds; O(n) memory, so it scales where "Newton" (full symbolic Hessian) cannot, using truer curvature than "LBFGSB"; general constraints via the penalty wrapper; alias "TruncatedNewton".
"SLSQP"             sequential least-squares QP (Han-Powell SQP) for smooth constrained problems: each step solves a QP (BFGS Lagrangian-Hessian, linearized constraints) accepted by an L1-penalty line search; handles equality, inequality AND box constraints DIRECTLY (not via the penalty wrapper), so it reaches the true constrained optimum with super-linear local convergence; reduces to damped-BFGS when unconstrained; alias "SequentialQuadraticProgramming".
"COBYLA"            Powell's derivative-free linear-approximation trust-region method: models f and every constraint by a linear approximation and solves a two-stage trust-region subproblem (feasibility, then a Euclidean-ball objective step) with an L-infinity penalty merit, a trust radius that grows and shrinks with the step ratio, and a resolution rho that only decreases; first-order, so slow on curved valleys (reports cvmit); the only derivative-free method that accepts general (non-box) constraints, so it suits non-smooth / black-box CONSTRAINED objectives; equalities handled by splitting; machine precision only.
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
MaxIterations       positive integer cap on outer iterations; default 500; reaching it emits FindMinimum::cvmit.
AccuracyGoal        Automatic | Infinity | digits; absolute tolerance on |f| (and |x| where applicable).
PrecisionGoal       Automatic | Infinity | digits; relative tolerance on step size.
Gradient            Automatic (finite differences) or an explicit list { dfdx1, dfdx2, ... } in the same order as vars.
StepMonitor         :> body run after each accepted step, with the variables locally bound to their current values.
EvaluationMonitor   :> body run on every function/gradient evaluation.
```

FindMinimum has HoldAll and effectively uses Block to localize the variables; starting values, bounds and option values are evaluated (so Table\[FindMinimum\[f, {x, s}\], {s, ...}\] works).  Returns {fmin, {x -\> xmin, ...}}.

</details>

## Examples (21)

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

### Applications (13)

The minimum value and its position, searching from 0

```mathematica
In[9]:= FindMinimum[x^2 - 4 x + 7, {x, 0}]
Out[9]= {3.0, {x -> 2.0}}
```

A local minimum

```mathematica
In[10]:= FindMinimum[x Cos[x], {x, 2}]
Out[10]= {-3.28837, {x -> 3.42562}}
```

Two starting values lead to another one

```mathematica
In[11]:= FindMinimum[x Cos[x], {x, 5, 8}]
Out[11]= {-9.47729, {x -> 9.52933}}
```

Rosenbrock's curved valley

```mathematica
In[12]:= FindMinimum[(1 - x)^2 + 100 (y - x^2)^2, {{x, -1.2}, {y, 1}}]
Out[12]= {0.0, {x -> 1.0, y -> 1.0}}
```

Indexed variables

```mathematica
In[13]:= FindMinimum[Sum[(v[i] - i)^2, {i, 3}], Table[v[i], {i, 3}]]
Out[13]= {0.0, {v[1] -> 1.0, v[2] -> 2.0, v[3] -> 3.0}}
```

With a constraint

```mathematica
In[14]:= FindMinimum[{x + y, x^2 + y^2 <= 1}, {x, y}]
Out[14]= {-1.41421, {x -> -0.707107, y -> -0.707107}}
```

Alternatives in the constraint

```mathematica
In[15]:= FindMinimum[{(a - 2)^2 + (b - 0.3)^2, a > 2.5 || b > 0.35}, {a, b}]
Out[15]= {0.0025, {a -> 2.0, b -> 0.35}}
```

A method without derivatives that accepts constraints

```mathematica
In[16]:= FindMinimum[{x^2 + y^2, x + y == 1}, {x, y}, Method -> "COBYLA"]
Out[16]= {0.5, {x -> 0.5, y -> 0.5}}
```

```mathematica
In[17]:= FindMinimum[x^4 + y^4 - x y, {{x, 1}, {y, 1}}, Method -> "Newton"]
Out[17]= {-0.125, {x -> 0.5, y -> 0.5}}
```

A method with its own setting

```mathematica
In[18]:= FindMinimum[x^2 + y^4 + x y, {{x, 1}, {y, 1}}, Method -> {"QuasiNewton", "StepMemory" -> 5}]
Out[18]= {-0.015625, {x -> 0.176777, y -> -0.353553}}
```

Twenty digits

```mathematica
In[19]:= FindMinimum[Gamma[x], {x, 1.5}, WorkingPrecision -> 20]
Out[19]= {0.88560319441088870028, {x -> 1.4616321449683623399}}
```

Supply the gradient

```mathematica
In[20]:= FindMinimum[Cosh[x - 1] + y^2, {{x, 0}, {y, 1}}, Gradient -> {Sinh[x - 1], 2 y}]
Out[20]= {1.0, {x -> 1.0, y -> 0.0}}
```

A monitor runs at every step

```mathematica
In[21]:= Reap[FindMinimum[(x - 1)^2 + Exp[y] - y, {{x, 0}, {y, 1}}, StepMonitor :> Sow[1]]][[2, 1]] // Length // Positive
Out[21]= True
```

## Implementation notes

**Algorithm.** `findmin_driver_named` parses the variables and options and picks the method. One variable without constraints uses Brent's method. Several variables use BFGS with a strong-Wolfe line search. An unconstrained sum of squares goes to Levenberg-Marquardt first (`fm_sum_of_squares`), and two starts for each variable select Powell's method. Gradients come from `D`, or from central differences. Bounds on single variables are kept by projection. Other constraints go to sequential quadratic programming when they are linear, and otherwise to an augmented Lagrangian around BFGS. Alternatives (`||`) are split into branches, at most 32, and the best feasible one wins.

**Data structures.** Arrays of doubles, or of MPFR numbers above machine precision. Function, gradient and constraints are compiled when possible. Each method has its own file `findmin_*.c`.

**Complexity / limits.** BFGS stores an `n` by `n` matrix. `"LBFGSB"` stores 10 pairs of vectors. Above machine precision Brent, BFGS and Powell run at the working precision, and most other methods fall back to BFGS. The attributes are `HoldAll` and `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [FindMaximum](../../numerical-calculus/FindMaximum/), [Block](../../scoping-constructs/Block/), [FindRoot](../../calculus/FindRoot/), [NMinimize](../../numerical-calculus/NMinimize/), [And](../../control-flow/And/), [MachinePrecision](../../mathematical-constants/MachinePrecision/), [D](../../calculus/D/), [Abs](../../arithmetic/Abs/)

- J. Nocedal, S. J. Wright, *Numerical Optimization*, 2nd ed. (Springer, 2006).
- R. P. Brent, *Algorithms for Minimization without Derivatives* (Prentice-Hall, 1973).
- M. J. D. Powell, A direct search optimization method that models the objective and constraint functions by linear interpolation (1994).
- Source: [`src/numerical_calculus/findmin_driver.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/findmin_driver.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_find_fit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_find_fit.c)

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

- The result is `{fmin, {x -> x0, ...}}`. Only a local minimum is found, and which one depends on the start. Use `NMinimize` to search globally and `Minimize` for an exact answer.
- Variable forms: `{x, x0}`, `{x, x0, x1}` (two first points), `{x, x0, xmin, xmax}` (stay in the interval), a list of these, or plain names, which start at 1.
- `FindMinimum` has the attribute `HoldAll`. Values that the variables have outside are ignored.
- `FindMinimum::cvmit` means that the iteration limit was reached, `FindMinimum::lstol` that no step reduced the function. `FindMinimum::nsol` means contradictory bounds.
- See also `FindMaximum`, `FindArgMin`, `FindMinValue`, `NMinimize`, `Minimize`, `FindFit`.
