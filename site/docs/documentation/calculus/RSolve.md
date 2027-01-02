# RSolve

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RSolve[eqn, a[n], n]`**

solves a recurrence equation for a\[n\], giving {{a\[n\] -\> expr}}.

**`RSolve[eqn, a, n]`**

gives the solution as a pure function, {{a -\> Function\[{n}, expr\]}}.

**`RSolve[{eqn1, ..., ic1, ...}, {a1, a2, ...}, n]`**

solves a system with initial conditions. Covers linear recurrences with constant coefficients (polynomial, exponential and trigonometric right sides), first-order linear recurrences with any coefficients (product and sum), hypergeometric and d'Alembertian solutions of recurrences with polynomial coefficients, constant-coefficient linear systems, and the nonlinear maps c a\[n\]^k and (alpha a\[n\] + beta)/(gamma a\[n\] + delta). Free constants are C\[1\], C\[2\], ... (option GeneratedParameters). Every answer is verified by substitution.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

The general solution has the constant C[1]

```mathematica
In[1]:= RSolve[a[n + 1] == 2 a[n], a[n], n]
Out[1]= {{a[n] -> 2^(-1 + n) C[1]}}
```

With an initial condition

```mathematica
In[2]:= RSolve[{a[n + 1] == 2 a[n] + 1, a[0] == 0}, a[n], n]
Out[2]= {{a[n] -> -1 + 2^n}}
```

Ask for a to get a pure function

```mathematica
In[3]:= RSolve[a[n] == 3 a[n - 1], a, n]
Out[3]= {{a -> Function[{n}, 3^(-1 + n) C[1]]}}
```

The Fibonacci numbers

```mathematica
In[4]:= RSolve[{f[n] == f[n - 1] + f[n - 2], f[0] == 0, f[1] == 1}, f[n], n]
Out[4]= {{f[n] -> Fibonacci[n]}}
```

```mathematica
In[5]:= f[10] /. First[RSolve[{f[n] == f[n - 1] + f[n - 2], f[0] == 0, f[1] == 1}, f, n]] // Simplify
Out[5]= 55
```

A variable coefficient

```mathematica
In[6]:= RSolve[a[n + 1] == (n + 1) a[n], a[n], n]
Out[6]= {{a[n] -> C[1] Gamma[1 + n]}}
```

Second order with polynomial coefficients

```mathematica
In[7]:= RSolve[(n + 2) a[n + 2] - (2 n + 3) a[n + 1] + (n + 1) a[n] == 0, a[n], n]
Out[7]= {{a[n] -> C[1] + C[2] HarmonicNumber[n]}}
```

A nonlinear equation of Riccati type

```mathematica
In[8]:= RSolve[a[n + 1] == a[n]/(1 + a[n]), a[n], n]
Out[8]= {{a[n] -> 1/(n + C[1])}}
```

A system

```mathematica
In[9]:= RSolve[{a[n + 1] == b[n], b[n + 1] == a[n], a[0] == 1, b[0] == 0}, {a[n], b[n]}, n]
Out[9]= {{a[n] -> 1/2 (1 + (-1)^n), b[n] -> 1/2 (1 - (-1)^n)}}
```

Another name for the constants

```mathematica
In[10]:= RSolve[a[n + 1] == 2 a[n], a[n], n, GeneratedParameters -> K]
Out[10]= {{a[n] -> 2^(-1 + n) K[1]}}
```

Contradictory conditions have no solution

```mathematica
In[11]:= RSolve[{a[n + 1] == 2 a[n], a[0] == 1, a[1] == 3}, a[n], n]
Out[11]= {}
```

The balance of a loan L with interest rate r and payment p

```mathematica
In[12]:= RSolve[{b[n + 1] == (1 + r) b[n] - p, b[0] == L}, b[n], n]
Out[12]= {{b[n] -> (p + (1 + r)^n (-p + L r))/r}}
```

## Implementation notes

**Algorithm.** `rs_dispatch` checks the arguments and calls ``RSolve`Main`` in `src/internal/RSolve.m`, which is loaded on first use. `mainImpl` splits the input into recurrences and initial conditions. `solveSingle` tries, for a linear equation, `firstOrder` (product and sum), `constBasis` (characteristic roots) with `constParticular` or `convolutionParticular`, `twoTermBasis` (Gamma quotients), and `hyperBasis` (algorithm Hyper, with reduction of order). `solveSystem` eliminates to one equation. `solveNonlinear` handles first-order power laws, Chebyshev maps and fractional linear maps. The initial conditions are then solved for the constants with `Solve`, and `verify` substitutes the result into the equations.

**Data structures.** A linear equation is a list of coefficients indexed by shift. Solutions are ordinary expressions in `n`, with constants `C[1]`, `C[2]`, ...

**Complexity / limits.** Hyper enumerates factors of the leading and trailing coefficients, so its cost grows with their number of factors. Orders above 5 need constant coefficients. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [RSolveValue](../../calculus/RSolveValue/), [ReadProtected](../../expression-information/ReadProtected/), [And](../../control-flow/And/), [Root](../../solutions-of-equations/Root/), [Sum](../../calculus/Sum/), [Subfactorial](../../arithmetic/Subfactorial/), [LerchPhi](../../special-functions/LerchPhi/), [Compile](../../control-flow/Compile/)

- M. Petkovsek, H. S. Wilf, D. Zeilberger, *A = B* (A K Peters, 1996).
- S. Elaydi, *An Introduction to Difference Equations*, 3rd ed. (Springer, 2005).
- Source: [`src/calculus/rsolve.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/rsolve.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_rsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_rsolve.c)
- Tests: [`tests/test_setoptions_isolation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setoptions_isolation.c)

## Notes & additional examples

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
