---
source:
  - src/bitwise/bitshiftleft.c
  - src/ndinteger.h
  - src/ndinteger.c
---
**Algorithm.** `builtin_bitshiftleft` calls `bitshift_eval(res, "BitShiftLeft", +1)`. `BitShiftRight` shares that core with the direction reversed. `BitShiftLeft[n]` shifts by one place. For an integer `n`, the result is `n * 2^k`. A negative `k` shifts right with truncation toward zero, so `BitShiftLeft[-5, -1]` is `-2` (`IntegerPart[n / 2^k]`). A machine integer goes through the shared helper `ndint_bitshiftleft_i64`. When the result needs a bignum, the helper declines and the shift is done with GMP. Other numbers are scaled by `2^k`. A machine real uses `ldexp`, MPFR uses `mpfr_mul_2si` with the precision kept, a `Rational` goes through `Times`, and a `Complex` shifts each part. `Indeterminate` and the infinities are unchanged.

**Data structures.** Scalars and int64 buffers. Packed and `NDArray` operands are handled before the builtin runs by the `ndk_BitShiftLeft_*` kernels in `src/ndinteger.c`, which call the same helper.

**Complexity / limits.** O(1) on machine integers and O(limbs) on bignums. A shift count that is a number but not a machine integer (`1.5`, `2^70`) raises `BitShiftLeft::intm` and leaves the call unevaluated. Zero or three or more arguments raise `::argt`. A symbolic argument is left silently. A left shift too large for GMP raises `General::ovfl` and returns `Overflow[]` instead of aborting. `Compile[]` lowers the call to `OP_BSHL_I`.
