---
source:
  - src/bitwise/bitget.c
  - src/ndinteger.h
  - src/ndinteger.c
---
**Algorithm.** `builtin_bitget` returns the coefficient of `2^k` in `n` as 0 or 1. Integers are two's complement with unlimited width, so every bit of a negative `n` above its magnitude is 1 (`BitGet[-1, 100]` is `1`). It requires exactly two arguments, with `k` a non-negative machine integer. A machine `n` calls `ndint_bitget_i64`. A bignum `n` reads the bit in place with GMP's `mpz_tstbit`, which uses the same two's-complement semantics. A `k` larger than `ULONG_MAX` lies above every limb, so the answer there is the sign bit.

**Data structures.** None beyond the returned integer. The answer is always 0 or 1, so nothing is allocated for bignums. Packed and `NDArray` operands are handled by `ndk_BitGet_ii` and its whole-buffer twins, which call the same helper.

**Complexity / limits.** O(1) for every operand size. `Compile[]` lowers the call to `OP_BGET_I` at scalar and array shapes. A negative or bignum `k`, a non-integer argument, or a wrong argument count leaves the call unevaluated silently. There are no symbolic rules: `BitGet[BitSet[x, 1], 1]` stays as it is.
