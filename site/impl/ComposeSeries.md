---
source: src/calculus/series.c
---
**Algorithm.** `builtin_composeseries` needs at least two `SeriesData` arguments and combines them from the right, two at a time, with `series_compose`:

1. The constant term of the inner series is compared with the expansion point of the outer one. If they differ, the message `SeriesData::scmp` or `SeriesData::scmn` is given and the call stays as it is.
2. The difference `d = inner - point` is formed as a series.
3. The outer polynomial is evaluated at `d` by Horner's scheme. Each step is one multiplication and one addition of series, so the error order is carried along by the series arithmetic.
4. Negative and fractional powers of the outer series are handled by splitting off the lowest power and raising `d` to it.

**Data structures.** `SeriesData` expressions: a coefficient list, the exponent range, and a common denominator for fractional exponents. Coefficients can be any expressions.

**Complexity / limits.** For `n` terms, `n` series products of `O(n^2)` coefficient operations each. Symbolic coefficients can grow fast, because products are expanded. An argument that is not a series object leaves the call unevaluated. Attribute: `Protected`.
