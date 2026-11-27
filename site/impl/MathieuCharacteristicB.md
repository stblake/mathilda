---
references:
  - "NIST Digital Library of Mathematical Functions, ch. 28 (Mathieu functions and Hill's equation)."
source:
  - src/special_functions/mathieu_char.c
  - src/ndkernels.c
---
**Algorithm.** `builtin_mathieucharacteristicb` is `mc_builtin(res, 1)`. Real `r` and `q` are required. Exact input evaluates only at `q = 0`, giving `r^2`; `MathieuCharacteristicB[0, q]` emits `MathieuCharacteristicB::zord`. `mc_classify_d` maps the order onto one of five symmetric tridiagonal Fourier-coefficient matrices (`MC_A_EVEN`, `MC_A_ODD`, `MC_B_ODD`, `MC_B_EVEN` for integer `r`, through `mc_int_class`; `MC_NONINT` with the exponent `|r| mod 2` otherwise). `mc_size` picks the truncation where the eigenvalue's error falls below `2^-(bits+30)`, and `mc_build_d` fills the matrix. At machine precision `sf_mathieu_char_r` returns the eigenvalue of fixed rank (the rank `r^2` has on the diagonal at `q = 0`) by Sturm-sequence bisection (`mc_count_d`, `mc_bisect_d`). Above 53 bits, `mc_char_mpfr` refines that double by precision-doubling Newton on `det(T - x)` in MPFR (`mc_newton_m`, the logarithmic derivative a sum over `LDL^T` pivots), certifies it with two Sturm counts (`mc_count_m`), and falls back to bisection when the certificate fails.

**Data structures.** The matrix is kept as two `double` (or `mpfr_t`) arrays: the diagonal `d` and the squared off-diagonal `e2`. That is all a Sturm count needs, and it costs `O(n)` memory.

**Complexity / limits.** Each Sturm count is `O(n)`, with `n` growing like `sqrt(|q| + r^2)` plus a precision term. Machine bisection starts from the Gershgorin interval and halves it until the midpoint stops moving, one Sturm count per halving; above 53 bits, Newton converges quadratically from that seed. The truncation is capped at `MC_MAX_N = 20000` (`|q|` or `|r|` near `10^7`), past which the call declines. Complex `r` or `q` stays unevaluated, because the rank argument fails where the eigenvalue curves meet off the real axis. The machine helper is registered as a binary ND kernel (`REG_B`) and lowered by `Compile[]`, so scalar, packed and compiled values agree.
