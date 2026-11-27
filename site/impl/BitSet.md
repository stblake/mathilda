---
source:
  - src/bitwise/bitset.c
  - src/ndinteger.h
  - src/ndinteger.c
---
**Algorithm.** `builtin_bitset` sets the coefficient of `2^k` in `n` to 1. Integers are two's complement with unlimited width, so a negative `n` already has every high bit on (`BitSet[-1, 100]` is `-1`), and a non-negative `n` grows as far as the bit needs. It requires exactly two arguments, with `k` a non-negative machine integer and `n` an integer. Anything else, including `k < 0` and a wrong argument count, returns `NULL` silently. A machine `n` first tries the shared helper `ndint_bitset_i64` (`src/ndinteger.h`). When the answer would not fit in int64, for example bit 63 or above of a non-negative `n`, the helper declines and the builtin copies `n` into a fresh GMP node, applies `mpz_setbit`, and demotes the result with `expr_bigint_normalize`. Setting a bit of a negative bignum can bring it back into int64 range: `BitSet[-2^64, 63]` is `-2^63`.

**Data structures.** Scalars and int64 buffers. Packed and `NDArray` operands are handled before the builtin runs by `ndk_BitSet_ii` and its whole-buffer twins, which call the same helper.

**Complexity / limits.** O(1) on machine integers and O(limbs) on bignums. `bitset_k_representable` refuses a `k` beyond what an mpz can hold (`INT_MAX` limbs, or `ULONG_MAX` on LLP64) instead of letting GMP abort. `Compile[]` lowers the call to `OP_BSET_I`. There are no symbolic rules.
