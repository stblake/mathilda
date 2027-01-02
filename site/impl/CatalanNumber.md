---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_catalannumber` has three paths. An integer goes first to `ndint_catalan_i64` in `src/ndinteger.c`, which runs the recurrence `C(k+1) = C(k) · 2(2k+1)/(k+2)` in 64-bit integers; the division is exact at every step. That covers `n <= 35`, and the integers below -1, where the value is 0. The value at -1 is returned as the exact rational -1/2. A larger integer uses GMP: `mpz_bin_uiui` gives `Binomial[2n, n]`, and `mpz_divexact_ui` divides by `n + 1`.

A rational, real, arbitrary-precision or complex argument is substituted into `4^n Gamma[n + 1/2]/(Sqrt[Pi] Gamma[n + 2])`, and the evaluator does the rest. The precision of the result is that of `Gamma` at the argument. An exact half-integer therefore gives an exact value with `Pi` in it.

**Data structures.** The same 64-bit helper is registered as an element kernel, so packed arrays, `NDArray` arguments and `Compile[]` give the same integers as the scalar call.

**Complexity / limits.** The 64-bit path takes `O(n)` multiplications with `n <= 35`. The exact path stops at `n = 2^30 - 1`; beyond that the call stays unevaluated. A symbolic argument also stays unevaluated. Attributes: `Listable`, `NumericFunction`, `Protected`.
