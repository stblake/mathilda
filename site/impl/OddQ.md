---
source: src/core.c
---
**Algorithm.** `builtin_oddq` is the counterpart of `builtin_evenq`. A 64-bit integer is odd
if its remainder modulo 2 is not zero; the comparison is with zero and not with 1, because in
C the remainder of a negative odd number is -1. A big integer is tested with GMP's
`mpz_odd_p`, which reads the lowest bit. Every other argument gives `False`.

**Complexity / limits.** Constant time. A call without exactly one argument stays unevaluated.
Gaussian integers are not accepted, and assumptions are not consulted: the test reads the
stored value only, so `2 n + 1` with a symbolic `n` gives `False`.
