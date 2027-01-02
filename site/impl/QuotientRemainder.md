---
source: src/core.c
---
**Algorithm.** `builtin_quotientremainder` builds `Quotient[m, n]` and `Mod[m, n]` and calls their C functions `builtin_quotient` and `builtin_mod` directly, returning `{quotient, remainder}`. Both use the same rounding, so `n q + r` is always `m`: for real arguments the quotient is the floor of `m/n` and the remainder has the sign of `n`; for Gaussian integers the quotient is rounded to the nearest Gaussian integer. Integers of any size, rationals, machine numbers and exact constants such as `Pi` are accepted.

**Complexity / limits.** One division for each of the two parts. A zero divisor gives `QuotientRemainder::divz` and the call stays unevaluated. It also stays unevaluated when either part does, as with a symbolic argument. Attributes: `Listable`, `NumericFunction`, `Protected`.
