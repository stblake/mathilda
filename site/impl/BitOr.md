---
source:
  - src/bitwise/bitor.c
  - src/bitwise/bitwise.c
  - src/ndinteger.c
---
**Algorithm.** `builtin_bitor` is the dual of `BitAnd`. The evaluator first flattens nested calls, threads over plain lists and sorts the arguments (`Flat`, `Listable`, `Orderless`). `BitOr[]` returns the identity `0` and a single argument is returned as is (`OneIdentity`). An all-integer call ORs machine operands into an `int64_t` that starts at `0`, and bignum operands into one private GMP result with `mpz_ior`. The two parts are merged at the end and the answer is demoted to a machine integer when it fits. `mpz_ior` uses two's-complement semantics, so negative bignums are exact. A mixed or symbolic call collapses runs of identical non-integers (`x | x = x`) and folds the integers into one constant. A folded `-1` (every bit on) absorbs everything, symbols and non-integers included, and a folded `0` is dropped.

**Data structures.** An int64 plus an optional owned `EXPR_BIGINT` accumulator, presized to the widest operand. Packed and `NDArray` operands are int64 buffers. The two-argument call is answered by `ndk_BitOr_ii` (and its whole-buffer twins) in `src/ndinteger.c`. A call with more operands is folded one buffer pass per operand through that kernel.

**Complexity / limits.** The work is linear in operand size. `Compile[]` lowers the call to `OP_BOR_I`, folded left. Every surface computes the same int64 `a | b`. A non-integer number is left in the call silently. There are no absorption or complement rules: `BitOr[x, BitAnd[x, y]]` and `BitOr[x, BitNot[x]]` are left alone.
