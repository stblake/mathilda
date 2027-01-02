---
source: src/calculus/transforms_extra.c
---
**Algorithm.** `builtin_inverseseries` takes a `SeriesData` object for `f(x)` about `x0`. The constant term becomes the expansion point of the result.

- Leading power 1: the coefficients of the inverse are found one at a time. The unknown coefficient of each order enters the condition `f(g(y)) = y` linearly, divided by the linear coefficient of `f`, which must not be zero.
- Any other positive leading power: `series_inverse_puiseux` in `series.c` takes the root first. It writes `f = a x^p (1 + ...)`, solves `f = y` for the series in `t = (y/a)^(1/p)`, and returns a series with fractional exponents.

Anything else leaves the call unevaluated.

**Data structures.** `SeriesData` expressions: a coefficient list, the exponent range, and a common denominator for fractional exponents. Coefficients can be any expressions, so a general formula with letters can be made.

**Complexity / limits.** The work is polynomial in the number of terms for numeric coefficients. Symbolic coefficients grow quickly with the order. The result has as many correct terms as the input. Attribute: `Protected`.
