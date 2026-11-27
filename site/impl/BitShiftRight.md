---
source:
  - src/bitwise/bitshiftright.c
  - src/bitwise/bitshiftleft.c
  - src/ndinteger.h
---
**Algorithm.** `builtin_bitshiftright` is one call, `bitshift_eval(res, "BitShiftRight", -1)`. It is `BitShiftLeft[n, -k]` on every argument, and shares its domain, messages and surfaces through the core in `src/bitwise/bitshiftleft.c`. For an integer `n`, the result is `IntegerPart[n / 2^k]`, which truncates toward zero. So `BitShiftRight[-5, 1]` is `-2`, not the `-3` an arithmetic shift would give. `BitShiftRight[n]` shifts by one place and a negative `k` shifts left. The machine path is `ndint_bitshiftright_i64`, which is `ndint_bitshiftleft_i64` with `k` negated. Bignums use GMP. Non-integer numbers are multiplied by `2^-k`. A `Complex` shifts each part, so integer parts still truncate (`BitShiftRight[3 + 5 I, 1]` is `1 + 2 I`).

**Data structures.** Scalars and int64 buffers. Packed and `NDArray` operands use the `ndk_BitShiftRight_*` kernels in `src/ndinteger.c`.

**Complexity / limits.** O(1) on machine integers and O(limbs) on bignums. A non-integer numeric count raises `::intm`, and a non-integer shifted right past the exponent range raises `General::unfl` and returns `Underflow[]`. `Compile[]` lowers the call to `OP_BSHR_I`. Every surface agrees bit for bit.
