---
source:
  - src/bitwise/bitand.c
  - src/bitwise/bitwise.c
  - src/ndinteger.c
---
**Algorithm.** `builtin_bitand` runs after the evaluator has applied the `Flat`, `Listable` and `Orderless` attributes, so nested calls are flattened, plain lists are threaded and identical arguments sit next to each other. With no arguments it returns the identity `-1`, and with one it returns that argument (`OneIdentity`). An all-integer call folds every operand into an `AndAcc` accumulator: machine operands are ANDed into an `int64_t` that starts at `-1`, and bignum operands are ANDed with GMP's `mpz_and` into one private result node. `aacc_fold` merges the two parts at the end, and `expr_bigint_normalize` demotes the answer to a machine integer when it fits. `mpz_and` reads negative numbers in two's complement, so operands of either sign are exact. A mixed or symbolic call makes one pass over the sorted arguments. Runs of identical non-integers collapse to one copy (`x & x = x`), the integers fold into one constant, a folded `0` absorbs the whole call, and a folded `-1` is dropped. A call with nothing to simplify returns `NULL` and stays unevaluated.

**Data structures.** The accumulator holds an `int64_t` and an optional owned `EXPR_BIGINT` node. `aacc_reserve` presizes that node to the widest bignum operand plus one limb, so the in-place ANDs never reallocate. Packed and `NDArray` operands are int64 buffers. The two-argument call is answered by the binary kernel `ndk_BitAnd_ii` in `src/ndinteger.c` before the builtin runs. For three or more operands, `bitand_ndarray` folds them one buffer pass at a time through the same kernel (`ndarray_map_binary2` / `ndarray_map_binary`).

**Complexity / limits.** The work is linear in the total operand size, O(Σ limbs) for bignums and O(n) per buffer pass for arrays. `Compile[]` lowers the call to `OP_BAND_I` in `src/compile/compile_emit_int.c`. Every surface computes the same int64 `a & b`, so the results agree bit for bit. A non-integer number such as `2.5` is not an error and is left in the call silently. There is no complement rule, so `BitAnd[x, BitNot[x]]` is not reduced to `0`.
