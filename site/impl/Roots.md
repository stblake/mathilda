---
source: src/solve/roots.c
---
**Algorithm.** `builtin_roots` restates the answer of `Solve`; it has no solver of its own. It first deals with equations that evaluated to `True` or `False` before they arrived, and returns that symbol. Then it checks with `PolynomialQ` that `lhs - rhs` is a polynomial in the variable, and gives the message `Roots::poly` if it is not. Otherwise it evaluates `Solve[lhs == rhs, var]` and turns every solution `{var -> r}` into the equation `var == r`.

The form of the roots is therefore that of `Solve`: rational numbers and radicals where `Solve` gives them, and `Root` objects otherwise. Repeated roots come from `Solve` too, which lists them by multiplicity.

**Data structures.** An array of equations, one for each root. The `Or` around them is built without evaluating it, because evaluation would merge equal equations and lose the multiplicities. A single root is returned without `Or`. No solutions gives `False`, and a solution without conditions gives `True`.

**Complexity / limits.** The cost is that of `Solve`. The first argument must be one equation with two sides; a system, an inequality or a number as variable leaves the call unevaluated. Rules after the variable are checked for shape only and are not passed on. Attribute: `Protected`.
