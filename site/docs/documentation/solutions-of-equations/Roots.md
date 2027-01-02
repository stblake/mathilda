# Roots

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Roots[lhs == rhs, var]`**

yields a disjunction of equations var == r1 || var == r2 || ... giving the roots of the polynomial equation, each repeated by its multiplicity. Radicals through degree four, Root objects beyond (the roots are Solve's). An identity gives True and an inconsistent equation False; a non-polynomial equation draws Roots::poly.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= Roots[x^2 - 5 x + 6 == 0, x]
Out[1]= x == 2 || x == 3
```

A double root is listed twice

```mathematica
In[2]:= Roots[(x - 1)^2 (x + 2) == 0, x]
Out[2]= x == -2 || x == 1 || x == 1
```

```mathematica
In[3]:= Roots[x^2 + 1 == 0, x]
Out[3]= x == -I || x == I
```

Symbolic coefficients

```mathematica
In[4]:= Roots[a x^2 + b x + c == 0, x]
Out[4]= x == (-b - Sqrt[b^2 - 4 a c])/(2 a) || x == (-b + Sqrt[b^2 - 4 a c])/(2 a)
```

The second argument says which variable

```mathematica
In[5]:= Roots[y^2 == x, y]
Out[5]= y == -Sqrt[x] || y == Sqrt[x]
```

```mathematica
In[6]:= N[Roots[x^3 - 2 x - 5 == 0, x]]
Out[6]= x == 2.09455 || x == -1.04728 - 1.13594*I || x == -1.04728 + 1.13594*I
```

Above degree 4 the roots may be Root objects

```mathematica
In[7]:= Roots[x^5 - x - 1 == 0, x] // First
Out[7]= x == Root[-1 - #1 + #1^5 &, 1]
```

A list of equations instead of a disjunction

```mathematica
In[8]:= List @@ Roots[x^4 - 5 x^2 + 4 == 0, x]
Out[8]= {x == -2, x == -1, x == 1, x == 2}
```

Just the values

```mathematica
In[9]:= Map[Last, List @@ Roots[x^4 - 5 x^2 + 4 == 0, x]]
Out[9]= {-2, -1, 1, 2}
```

An identity and a contradiction

```mathematica
In[10]:= {Roots[x == x, x], Roots[0 == 1, x]}
Out[10]= {True, False}
```

Solve gives rules instead

```mathematica
In[11]:= Solve[x^2 - 5 x + 6 == 0, x]
Out[11]= {{x -> 2}, {x -> 3}}
```

Not a polynomial equation, so it stays as it is

```mathematica
In[12]:= Quiet[Roots[Sin[x] == 0, x]]
Out[12]= Roots[Sin[x] == 0, x]
```

## Algorithm

roots.c -- Roots[lhs == rhs, var]: the roots of a polynomial equation as a disjunction of equations, var == r1 || var == r2 || ..., each root repeated by its multiplicity (Roots[(x - 1)^2 == 0, x] is x == 1 || x == 1).

The root set is Solve's: Solve already returns a polynomial's roots with multiplicity, in radicals through degree four and as Root objects beyond, so Roots is a thin restatement of its answer rather than a second solver. Two degenerate equations: an identity (0 == 0) is True and an inconsistent

```text
one (1 == 0) is False.  A non-polynomial equation draws Roots::poly and
```

stays unevaluated.

## Implementation notes

**Algorithm.** `builtin_roots` restates the answer of `Solve`; it has no solver of its own. It first deals with equations that evaluated to `True` or `False` before they arrived, and returns that symbol. Then it checks with `PolynomialQ` that `lhs - rhs` is a polynomial in the variable, and gives the message `Roots::poly` if it is not. Otherwise it evaluates `Solve[lhs == rhs, var]` and turns every solution `{var -> r}` into the equation `var == r`.

The form of the roots is therefore that of `Solve`: rational numbers and radicals where `Solve` gives them, and `Root` objects otherwise. Repeated roots come from `Solve` too, which lists them by multiplicity.

**Data structures.** An array of equations, one for each root. The `Or` around them is built without evaluating it, because evaluation would merge equal equations and lose the multiplicities. A single root is returned without `Or`. No solutions gives `False`, and a solution without conditions gives `True`.

**Complexity / limits.** The cost is that of `Solve`. The first argument must be one equation with two sides; a system, an inequality or a number as variable leaves the call unevaluated. Rules after the variable are checked for shape only and are not passed on. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Solve](../../solutions-of-equations/Solve/), [Root](../../solutions-of-equations/Root/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/)

- Source: [`src/solve/roots.c`](https://github.com/stblake/mathilda/blob/main/src/solve/roots.c)
- Specification: [`docs/spec/builtins/solutions-of-equations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/solutions-of-equations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_setoptions_isolation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setoptions_isolation.c)

## Notes & additional examples

### Notes

- The result is a disjunction `x == r1 || x == r2 || ...`. With a single root it is one equation.
- A multiple root appears as often as its multiplicity. If such a result is evaluated again, `Or` may drop the repetitions; apply `List` to it first if they matter.
- `Solve` is more general: it handles systems, inequalities and equations that are not polynomial, and returns replacement rules.
- Options given after the variable are accepted and have no effect.
- See also `Solve`, `NRoots`, `Reduce`, `Root`.
