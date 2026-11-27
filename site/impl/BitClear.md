---
source:
  - src/bitwise/bitclear.c
  - src/ndinteger.h
  - src/ndinteger.c
---
**Algorithm.** `builtin_bitclear` sets the coefficient of `2^k` in `n` to 0. It uses the same two's-complement model as `BitSet`, with unlimited width. A non-negative `n` already has every high bit off, so `BitClear[5, 100]` is `5`. Clearing a high bit of a negative `n` subtracts `2^k`: `BitClear[-1, 64]` is `-1 - 2^64`. It requires exactly two arguments, with `k` a non-negative machine integer. Other input returns `NULL` silently. A machine `n` goes through `ndint_bitclear_i64`. When that declines, the bignum path copies `n` and applies `mpz_clrbit`. A non-negative bignum with no bit at position `k` (`k ≥ mpz_sizeinbase(n, 2)`) is returned as is, with no copy. `expr_bigint_normalize` demotes a result that fits, so `BitClear[2^63, 63]` is `0`.

**Data structures.** Scalars and int64 buffers. Packed and `NDArray` operands are handled by `ndk_BitClear_ii` and its whole-buffer twins in `src/ndinteger.c`, which call the same helper.

**Complexity / limits.** O(1) on machine integers and O(limbs) on bignums. `bitclear_k_representable` refuses a position that GMP cannot represent. `Compile[]` lowers the call to `OP_BCLR_I`. There are no symbolic rules.
