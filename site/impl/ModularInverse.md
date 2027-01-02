---
source: src/numbertheory/powermod.c
---
**Algorithm.** `builtin_modularinverse` checks that both arguments are ordinary or Gaussian integers and that the modulus is not 0. Two 64-bit integers go to `ndint_modinv_i64` in `src/ndinteger.c`, which runs the extended Euclidean algorithm on the modulus and the reduced argument and keeps only the cofactor of the argument. If the last nonzero remainder is not 1 there is no inverse. Larger integers use GMP's `mpz_invert`.

When either argument has an imaginary part, the inverse is computed as `PowerMod[a, -1, m]` over the Gaussian integers, by `gi_powmod`. The residue then follows the nearest-quotient convention of Gaussian integers.

The result lies in `[0, m)` for a positive modulus and in `(m, 0]` for a negative one. For a modulus of 1 or -1 it is 0.

**Data structures.** Machine words, or GMP integers. The 64-bit routine is the one that `Compile[]` uses.

**Complexity / limits.** The cost of one extended gcd. The messages are `ninv` (no inverse), `intnz` (modulus 0) and `minv` (an argument that is not an integer); after each the call stays unevaluated. Attribute: `Protected`. A list as argument is an error, not threaded over.
