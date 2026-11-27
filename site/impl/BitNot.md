---
source:
  - src/bitwise/bitnot.c
  - src/ndinteger.c
---
**Algorithm.** `builtin_bitnot` treats integers as two's complement with unlimited width, so `BitNot[n]` is exactly `-1 - n`. A machine integer returns `~n`, which is total on int64: `BitNot[-2^63]` is `2^63 - 1`. A bignum is complemented into a fresh node with GMP's `mpz_com` and demoted by `expr_bigint_normalize` when the result fits in int64. The only symbolic rule is the involution `BitNot[BitNot[x]] -> x`. Any other argument, including a non-integer number, is left unevaluated silently. A wrong argument count emits `BitNot::argx` through `mth_message`.

**Data structures.** Scalars only. The operand may be shared and is never written. `Listable` threading is done by the evaluator. Packed and `NDArray` int64 buffers are handled before the builtin runs by the unary kernel `ndk_BitNot_ii` and its whole-buffer twin `ndk_BitNot_whole` in `src/ndinteger.c`.

**Complexity / limits.** O(1) for a machine integer and O(limbs) for a bignum. `Compile[]` lowers the call to `OP_BNOT_I` in `src/compile/compile_emit_int.c` at scalar and array shapes. Every surface computes the same int64 `~n`. `BitNot[-1 - x]` is not rewritten.
