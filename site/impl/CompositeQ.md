---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_compositeq` first checks that the argument is an integer, of either the 64-bit or the GMP kind; anything else returns `False`. It returns `False` for -1, 0 and 1 as well. For the rest it evaluates `PrimeQ[n]` and returns the opposite answer. The primality test, and so the reliability and the speed, are those of `PrimeQ`; no factor of `n` is looked for. `PrimeQ` treats `-p` as prime, so the sign of `n` has no effect here either.

**Data structures.** None beyond the argument: the size check uses one temporary GMP integer.

**Complexity / limits.** One primality test. The cost grows with the number of digits of `n`, not with the size of its factors, so large composite numbers are recognised much faster than they can be factored. The result is always `True` or `False`, except in the case where `PrimeQ` itself gives neither, when the call stays unevaluated. Attributes: `Listable`, `Protected`, so a list gives a list of answers.
