---
source:
  - src/bitwise/bitxor.c
  - src/bitwise/bitwise.c
  - src/ndinteger.c
---
**Algorithm.** `builtin_bitxor` runs after the evaluator has flattened, threaded and sorted the arguments (`Flat`, `Listable`, `Orderless`), so identical arguments are adjacent and integers come first. The reduction runs in a fixed order. First, identical arguments cancel in pairs (`x ^ x = 0`), numeric or not. Second, an odd number of `-1` arguments is pulled out as `BitNot`, because `x ^ -1 = ~x`. This happens before the remaining constants are combined, so `BitXor[1, -1, x]` gives `BitNot[BitXor[1, x]]`. Third, the remaining integers fold into one constant with `^` on int64 and `mpz_xor` on bignums. A constant of `0` is dropped and `-1` is pulled out as `BitNot`. Finally, `OneIdentity` rebuilds the call: no arguments left gives `0`, or `-1` under `BitNot`. A concrete non-integer number that survives pair cancellation raises `BitXor::int` through `mth_message` and leaves the call unevaluated. Symbolic arguments stay silent.

**Data structures.** An int64 and GMP accumulator like the other n-ary bit operations. Packed and `NDArray` operands are int64 buffers handled by `ndk_BitXor_ii` in `src/ndinteger.c` for the two-argument call. A call with more operands is folded one buffer pass per operand through the same kernel.

**Complexity / limits.** The work is linear in operand size. `Compile[]` lowers the call to `OP_BXOR_I`, folded left in `src/compile/compile_emit_int.c`. Every surface computes the same int64 `a ^ b`. A cancelled pair is never reported, so `BitXor[x, 2.5, 2.5]` is `x`.
