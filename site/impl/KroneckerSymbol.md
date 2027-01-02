---
source: src/numbertheory/jacobisymbol.c
references:
  - "H. Cohen, *A Course in Computational Algebraic Number Theory* (Springer, 1993), algorithm 1.4.10."
---
**Algorithm.** `builtin_kroneckersymbol` and `builtin_jacobisymbol` both call `kronecker_impl`, so the two functions agree for every pair of integers. Two 64-bit integers go to `ndint_kronecker_i64` in `src/ndinteger.c`. It removes the factors of 2 from the second argument, with a sign that depends on the first argument modulo 8, and accounts for two negative arguments. Then it reduces as the Euclidean algorithm does: strip factors of 2, swap the arguments with the sign of quadratic reciprocity, and take the remainder. If the final gcd is 1 the accumulated sign is the answer, otherwise the answer is 0. When either argument is larger, GMP's `mpz_kronecker` is used.

Neither argument is factored.

**Data structures.** A few machine words, or two GMP integers. The 64-bit routine is also the element kernel for packed arrays and the instruction used by `Compile[]`.

**Complexity / limits.** As many steps as the Euclidean algorithm, so numbers of thousands of digits are practical. Arguments that are not integers leave the call unevaluated; the wrong number of arguments gives `KroneckerSymbol::argr` or `KroneckerSymbol::argrx`. Attributes: `Listable`, `Protected`.
