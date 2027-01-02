# FindRoot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FindRoot[f, {x, x0}]`**

searches for a numerical root of f starting from x = x0.

**`FindRoot[lhs == rhs, {x, x0}]`**

searches for a numerical solution to the equation.

**`FindRoot[f, {x, x0, x1}]`**

uses the secant method with x0 and x1 as the first two approximations, switching to Brent's method once two iterates bracket a root.

**`FindRoot[f, {x, xstart, xmin, xmax}]`**

uses Brent's method on the bracket \[xmin, xmax\].

**`FindRoot[{f1, f2, ...}, {{x, x0}, {y, y0}, ...}]`**

searches for a simultaneous numerical root of the system.

**`FindRoot[F[x, y] == {a, b}, {{x, x0}, {y, y0}}]`**

solves a vector equation; F may be an opaque (NumericQ-guarded) function returning a vector, whose Jacobian is then taken by finite differences.

<details>
<summary>Notes</summary>

Options: Method (Automatic | 'Newton' | 'Secant' | 'Brent'). The default is Automatic, which selects by the starting spec: Newton for {x, x0}, a secant variant for {x, x0, x1}, and Brent for the bracket {x, xstart, xmin, xmax}. Further options: WorkingPrecision (digit count, Integer or Real), MaxIterations (positive integer), AccuracyGoal, PrecisionGoal, DampingFactor, Jacobian (an n x n matrix for n equations; {{d}} or d for one), StepMonitor, EvaluationMonitor.  Every method runs at WorkingPrecision; a machine solve whose values overflow a double is rerun in arbitrary precision.  FindRoot has HoldAll and effectively uses Block to localize variables.

</details>

## Examples (25)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= FindRoot[Sin[x] + Exp[x], {x, 0}]
Out[1]= {x -> -0.588533}

In[2]:= FindRoot[Cos[x] == x, {x, 0}]
Out[2]= {x -> 0.739085}

In[3]:= FindRoot[{y == Exp[x], x + y == 2}, {{x, 1}, {y, 1}}] In[3b]:= g[a_?NumericQ, b_?NumericQ] := {a^2 + b - 3, a - b^2 + 1}; FindRoot[g[a, b] == {0, 0}, {{a, 1.2}, {b, 1.1}}] Out[3b]= {a -> 1.22777, b -> 1.49257}
Out[3]= {a -> 1.22777, b -> 1.49257}

In[4]:= FindRoot[(Cos[z + I] - 2) (z + 2), {z, 1.0 + 0.1 I}]
Out[4]= {z -> -6.10464*^-33 + 0.316958*I}
```

### Options (4)

```mathematica
In[5]:= FindRoot[Sin[x], {x, 3}, WorkingPrecision -> 50]
Out[5]= {x -> 3.1415926535897932384626433832795028841971693993751}

In[6]:= FindRoot[Cos[x] - x, {x, 0, 1}, Method -> "Brent"]
Out[6]= {x -> 0.739085}

In[7]:= FindRoot[x^2 - 2, {x, 1.0, 2.0}, Method -> "Secant"]
Out[7]= {x -> 1.41421}

In[8]:= FindRoot[(x - 1)^3, {x, 0.5}, DampingFactor -> 3]
Out[8]= {x -> 1.0}
```

### Worked examples (2)

```mathematica
In[9]:= FindRoot[Zeta[s] == 1.05, {s, 5}]
Out[9]= {s -> 4.61297}

In[10]:= FindRoot[2^(-s)(Zeta[s] - Zeta[s, 3/2]) == 0, {s, 20 I}]
Out[10]= {s -> 0.948962 + 20.3778*I}
```

### Applications (15)

A root near the starting value 1

```mathematica
In[11]:= FindRoot[Cos[x] == x, {x, 1}]
Out[11]= {x -> 0.739085}
```

An expression is set equal to zero

```mathematica
In[12]:= FindRoot[x^3 - 2 x - 5, {x, 2}]
Out[12]= {x -> 2.09455}
```

Two starting values: no derivative is used

```mathematica
In[13]:= FindRoot[BesselJ[0, x], {x, 2, 3}]
Out[13]= {x -> 2.40483}
```

Start at 2 and stay between 1 and 3

```mathematica
In[14]:= FindRoot[x^3 - 2 x - 5, {x, 2, 1, 3}]
Out[14]= {x -> 2.09455}
```

A system

```mathematica
In[15]:= FindRoot[{x^2 + y^2 == 1, x == y}, {{x, 1}, {y, 1}}]
Out[15]= {x -> 0.707107, y -> 0.707107}
```

A vector as the unknown

```mathematica
In[16]:= FindRoot[v . v == 2 && v[[1]] == v[[2]], {v, {1, 0.5}}]
Out[16]= {v -> {1.0, 1.0}}
```

A complex start finds a complex root

```mathematica
In[17]:= FindRoot[x^2 + 1, {x, 1 + I/2}]
Out[17]= {x -> 0.0 + 1.0*I}
```

Pi to 40 digits

```mathematica
In[18]:= FindRoot[Sin[x] == 0, {x, 3}, WorkingPrecision -> 40]
Out[18]= {x -> 3.141592653589793238462643383279502884197}
```

Choose the method

```mathematica
In[19]:= FindRoot[x^2 - 2, {x, 1, 2}, Method -> "Brent"]
Out[19]= {x -> 1.41421}
```

Plain Newton steps would diverge from here

```mathematica
In[20]:= FindRoot[ArcTan[x], {x, 3}, Method -> "AffineCovariantNewton"]
Out[20]= {x -> 0.0}
```

Supply the derivative

```mathematica
In[21]:= FindRoot[x^2 - 2, {x, 1}, Jacobian -> 2 x]
Out[21]= {x -> 1.41421}
```

A factor of 3 suits a triple root

```mathematica
In[22]:= FindRoot[(x - 1)^3, {x, 2}, DampingFactor -> 3]
Out[22]= {x -> 1.0}
```

Watch the steps

```mathematica
In[23]:= Reap[FindRoot[x^2 - 2, {x, 1.}, StepMonitor :> Sow[x]]][[2, 1]]
Out[23]= {1.5, 1.41667, 1.41422, 1.41421, 1.41421, 1.41421}
```

```mathematica
In[24]:= f[a_?NumericQ] := NIntegrate[Exp[-t^2], {t, 0, a}];
```

The equation can contain a numerical integral

```mathematica
In[25]:= FindRoot[f[a] == 1/2, {a, 1}]
Out[25]= {a -> 0.551039}
```

## Algorithm

findroot.c

FindRoot[f, {x, x0}] — Mathematica-compatible iterative numerical root finding. Has `HoldAll, Protected` attributes; uses Block-style local binding of the search variables so the user's global symbol table is not perturbed during iteration.

Supported forms ---------------

```text
  FindRoot[f,        {x, x0}]               Newton from a single start
  FindRoot[lhs==rhs, {x, x0}]               equation form (lhs - rhs)
  FindRoot[f,        {x, x0, x1}]           secant from two starts
  FindRoot[f,        {x, xstart, xmin, xmax}]  Brent bracket
  FindRoot[{f1,...}, {{x, x0}, {y, y0}, ...}] system Newton
  FindRoot[F[x, y] == {a, b}, {{x, x0}, {y, y0}}] vector equation (F may be
                                            an opaque vector-valued function)
```

Options (Rule[…] in the trailing positions, in any order):

```text
  Method            -> Automatic | "Newton" | "Secant" | "Brent"
  WorkingPrecision  -> MachinePrecision | digit count
  MaxIterations     -> integer (default 100)
  AccuracyGoal      -> Automatic | Infinity | digit count
  PrecisionGoal     -> Automatic | Infinity | digit count
  DampingFactor     -> positive number (default 1)
  Jacobian          -> user-supplied derivative / Jacobian matrix
  StepMonitor       -> :> expression  (held; evaluated each step)
  EvaluationMonitor -> :> expression  (held; evaluated each f-eval)
```

Output: { var -> value } or { var -> v1, ... } for a system. Returns NULL (unevaluated) when arguments cannot be interpreted as numeric.

Memory: receives `res` owned by caller (the evaluator). Returns a freshly allocated Expr* on success, or NULL on failure. Never frees

```text
`res` itself. All temporary OwnValues installed for search variables
```

are removed before returning, even on the error path.

## Implementation notes

**Algorithm.** The variable specification chooses the method. One start runs Newton's method with the derivative from `D` (`fr_compute_derivative`). Each step is at most `10 (|x| + 1)` long and is shortened by interpolation until the residual falls. Two starts run the secant method, which hands over to Brent's method when a sign change appears. Four entries run Brent's method. A system runs Newton with the matrix of derivatives and Gaussian elimination with partial pivoting. A row without a symbolic derivative is differenced, and a singular but consistent step uses `LeastSquares`. Far from the root of a steep exponential, a fitted exponential model lengthens the step. Equations `a == b` become `a - b`.

**Data structures.** Real and complex doubles, or MPFR numbers above machine precision. The function and its derivatives are compiled when possible. The variables are bound locally and restored on every exit.

**Complexity / limits.** Newton converges quadratically near a simple root. A system costs `O(n^3)` for each step. Above machine precision the whole iteration runs at the working precision. The attributes are `HoldAll` and `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Block](../../scoping-constructs/Block/), [NumericQ](../../expression-information/NumericQ/), [NDSolve](../../numerical-calculus/NDSolve/), [SetPrecision](../../arithmetic/SetPrecision/), [Automatic](../../expression-information/Automatic/), [None](../../expression-information/None/), [D](../../calculus/D/), [False](../../control-flow/False/)

- W. H. Press et al., *Numerical Recipes*, 3rd ed. (Cambridge, 2007), chapter 9.
- P. Deuflhard, *Newton Methods for Nonlinear Problems* (Springer, 2004).
- R. P. Brent, *Algorithms for Minimization without Derivatives* (Prentice-Hall, 1973).
- Source: [`src/numerical_roots/findroot.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_roots/findroot.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `AccuracyGoal` | `Automatic` | Digits of absolute accuracy, for the root and for the residual. `Automatic` is half the working precision, `Infinity` turns the test off. |
| `Compiled` | `Automatic` | `True` and `Automatic` compile the function when possible. `False` always uses the interpreter. |
| `DampingFactor` | `1` | A positive number that multiplies every Newton step. |
| `EvaluationMonitor` | `None` | An expression, given with `:>`, evaluated at each evaluation of the function. |
| `Jacobian` | `Automatic` | `Automatic` or `"Symbolic"`: derivatives from `D`. `"FiniteDifference"`: difference quotients. Otherwise the derivative, or the matrix of derivatives, itself. |
| `MaxIterations` | `100` | A positive integer. When it is reached, `FindRoot::cvmit` is given with the last point. |
| `Method` | `Automatic` | See below. |
| `PrecisionGoal` | `Automatic` | Digits of relative accuracy. `Automatic` is half the working precision, `Infinity` turns the test off. |
| `StepMonitor` | `None` | An expression, given with `:>`, evaluated after each step. |
| `WorkingPrecision` | `MachinePrecision` | The number of digits used in the computation. |

Values of `Method`. Settings go in a list: `{"Newton", "StepControl" -> None}`.

| Method | Algorithm and use |
|---|---|
| `Automatic` | Newton for one starting value and for systems, secant for `{x, x0, x1}`, Brent for `{x, x0, xmin, xmax}`. |
| `"Newton"` | Newton's method with a line search that shortens a step until the residual falls. `"StepControl"` is `"LineSearch"`, `"TrustRegion"` (the same line search) or `None` (full steps). `"UpdateJacobian" -> n` recomputes the matrix of a system every `n` steps. |
| `"Secant"` | The derivative is replaced by a difference quotient. Once the values change sign, Brent's method continues in that interval. Takes `"StepControl"`. |
| `"Brent"` | Bisection combined with interpolation. It cannot fail, but needs two real starting values with values of opposite sign. |
| `"AffineCovariantNewton"` | Damped Newton that measures progress in the unknowns instead of the residual. For badly scaled systems. `"InitialDampingFactor"` (default 1) and `"MinimumDampingFactor"` (default 1/10000) control the damping. |

### Notes

- The result is a list of rules. Use `x /. FindRoot[...]` to get the value.
- `FindRoot` has the attribute `HoldAll`. Values that `x` has outside are ignored.
- Only one root is found, and it depends on the start. Use `NSolve` for all roots of a polynomial.
- At a multiple root Newton's method converges slowly and only about half of the digits are reliable.
- `FindRoot::lstol` means that no further step reduced the residual. `FindRoot::jsing` means a singular Jacobian. The last point is returned: check it.
- See also `NSolve`, `Solve`, `NRoots`, `FindMinimum`, `Reduce`.
