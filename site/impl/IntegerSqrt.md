---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_integersqrt` passes a 64-bit integer to `ndint_isqrt_i64` in `src/ndinteger.c`. That takes the hardware square root of the number as a double, truncates it, and corrects it up or down by exact integer comparisons. The correction is needed because a double has 53 bits, and the estimate can be off by one for larger arguments. The root is capped at 3037000499, the largest integer whose square fits in 64 bits.

A larger integer uses `mpz_sqrt` from GMP. A rational number is first rounded down with `mpz_fdiv_q` and a machine real with `floor`; this does not change the answer, since `Floor[Sqrt[x]]` equals `Floor[Sqrt[Floor[x]]]` for every `x >= 0`.

**Data structures.** One integer. The 64-bit helper is also the element kernel for packed arrays, `NDArray` arguments and `Compile[]`, so the results are the same everywhere.

**Complexity / limits.** Constant time for 64-bit integers, and about the cost of a multiplication of that size in GMP. Negative, infinite, arbitrary-precision, irrational and symbolic arguments are left unevaluated. Attributes: `Listable`, `Protected`.
