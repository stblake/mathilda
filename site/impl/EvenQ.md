---
source: src/core.c
---
**Algorithm.** `builtin_evenq` tests the type of its evaluated argument. For a 64-bit integer
it checks the remainder modulo 2. For a big integer it calls GMP's `mpz_even_p`, which reads
the lowest bit. Any other argument, such as a real number, a fraction or a symbol, gives
`False`, so the function always decides for one argument.

**Complexity / limits.** Constant time, whatever the size of the integer. Another number of
arguments leaves the call unevaluated. Gaussian integers give `False`. There is no `Modulus`
or similar option. Assumptions are not consulted: the test reads the stored value only, so a
product such as `2 n` is not recognised as even.
