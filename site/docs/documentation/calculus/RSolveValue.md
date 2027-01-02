# RSolveValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RSolveValue[eqn, a[n], n]`**

gives the value of a\[n\] solving the recurrence equation.

**`RSolveValue[eqn, a, n]`**

gives a pure function; a list of functions gives a list of values.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The solution itself, without a rule

```mathematica
In[1]:= RSolveValue[{a[n + 1] == 3 a[n], a[0] == 2}, a[n], n]
Out[1]= 2 3^n
```

The general solution has two constants

```mathematica
In[2]:= RSolveValue[a[n + 2] == a[n], a[n], n]
Out[2]= C[1] + (-1)^n C[2]
```

Ask for a to get a pure function

```mathematica
In[3]:= RSolveValue[{a[n + 1] == a[n] + n, a[0] == 0}, a, n]
Out[3]= Function[{n}, 1/2 (-1 + n) n]
```

It can be applied at once

```mathematica
In[4]:= RSolveValue[{a[n + 1] == a[n] + n, a[0] == 0}, a, n][100]
Out[4]= 4950
```

A sum of squares

```mathematica
In[5]:= RSolveValue[{a[n + 1] == a[n] + n^2, a[1] == 0}, a[n], n] // Factor
Out[5]= 1/6 (-1 + n) n (-1 + 2 n)
```

A nonlinear equation

```mathematica
In[6]:= RSolveValue[{a[n + 1] == a[n]^2, a[0] == 3}, a[n], n]
Out[6]= 3^2^n
```

A system gives a list

```mathematica
In[7]:= RSolveValue[{a[n + 1] == a[n] + b[n], b[n + 1] == 2 b[n], a[0] == 0, b[0] == 1}, {a[n], b[n]}, n]
Out[7]= {-1 + 2^n, 2^n}
```

```mathematica
In[8]:= RSolveValue[a[n + 1] == 5 a[n], a[n], n, GeneratedParameters -> K]
Out[8]= 5^(-1 + n) K[1]
```

Moves for 64 disks in the Tower of Hanoi

```mathematica
In[9]:= RSolveValue[{h[n + 1] == 2 h[n] + 1, h[0] == 0}, h, n][64]
Out[9]= 18446744073709551615
```

## Implementation notes

**Algorithm.** `RSolveValue` shares `rs_dispatch` with `RSolve` and calls the same ``RSolve`Main`` (`src/internal/RSolve.m`) with its value flag set. The equation is classified and solved as for `RSolve`: a product and a sum for first order, characteristic roots for constant coefficients, quotients of `Gamma` for two terms, algorithm Hyper for polynomial coefficients, elimination for systems, and special first-order nonlinear forms. Each solution is checked by substitution. The value flag makes `mainImpl` return the expressions or pure functions instead of a list of rules, and `$Failed` instead of `{}`.

**Data structures.** As for `RSolve`: coefficient lists indexed by shift, and expressions in `n` with constants `C[k]`.

**Complexity / limits.** The cost is that of `RSolve`. An equation with no method stays unevaluated. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [RSolve](../../calculus/RSolve/), [ReadProtected](../../expression-information/ReadProtected/), [And](../../control-flow/And/), [Root](../../solutions-of-equations/Root/), [Sum](../../calculus/Sum/), [Subfactorial](../../arithmetic/Subfactorial/), [LerchPhi](../../special-functions/LerchPhi/), [Compile](../../control-flow/Compile/)

- Source: [`src/calculus/rsolve.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/rsolve.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_rsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_rsolve.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `GeneratedParameters` | `C` | The head of the constants. It is accepted although `Options[RSolveValue]` is empty. |

The methods are those of `RSolve`, chosen from the form of the equation.

### Notes

- `RSolveValue` returns the value that `RSolve` puts on the right of its rule. Given `a[n]` it returns an expression, given `a` a pure function, and given a list a list.
- Only one solution is returned. Inconsistent initial conditions give `$Failed`.
- See also `RSolve`, `DSolve`.
