---
source: src/calculus/series.c
---
**Algorithm.** `builtin_O` returns an empty series object:

- `O[x]` is `SeriesData[x, 0, {}, 1, 1, 1]`: no known terms, with the error term at order 1.
- `O[x, x0]` uses the expansion point `x0`. At `Infinity` the variable is `1/x`.

All other behaviour belongs to series arithmetic. `O[x]^n` is the power of a series and moves the error term to order `n`. In a sum, an ordinary term that is not a series is expanded with `Series` to the order of the error term and added. A product has the smaller of the orders that its factors allow. Functions of a series are evaluated by composing with their own expansion.

**Data structures.** A `SeriesData` expression holds the variable, the point, a list of coefficients, the first and last exponent, and a common denominator of the exponents, so fractional powers are possible.

**Complexity / limits.** `O` itself takes constant time. The cost of arithmetic is quadratic in the number of terms kept. The point `x0` must be free of the variable. Attribute: `Protected`.
