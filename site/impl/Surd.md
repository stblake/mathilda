---
source: src/special_functions/surd.c
---
**Algorithm.** `builtin_surd` computes the real n-th root: `Sign[x] Abs[x]^(1/n)` for odd `n`, and `x^(1/n)` for even `n` with `x >= 0`. The index must be an exact integer, or a machine real with an integer value. A non-integer numeric index emits `Surd::int` and leaves the call unevaluated, and `n = 0` emits `Surd::indet` and returns `Indeterminate`. A machine `x` goes to `sf_surd_r`, which uses `sqrt`, `cbrt`, or `pow` followed by one Newton step on `r^k = a` to recover the ulp that `pow` loses to the rounded exponent `1/k`. `sf_surd_r` is the kernel the NDArray, packed and `Compile[]` surfaces share. Arbitrary precision applies `Power` to `|x|` at the input precision and restores the sign. Exact `x >= 0` becomes `Power[x, 1/n]`, and exact `x < 0` with odd `n` becomes `-Power[-x, 1/n]`. An even root of a negative number emits `Surd::noneg` and returns `Indeterminate`. A non-real number emits `Surd::preal`. `±Infinity` is handled explicitly, and a negative index gives `0` there.

**Data structures.** `int64_t` index and `double` values on the machine path, and `Expr` trees for the exact forms. The sign is decided by `surd_sign`.

**Complexity / limits.** `O(1)` on the machine path. A machine real index is accepted because the buffer kernel sees every operand as a `double` and cannot distinguish `3` from `3.`, and the scalar path must agree with it. All messages route through `mth_message`.
