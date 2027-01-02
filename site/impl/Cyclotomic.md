---
source: src/numbertheory/cyclotomic.c
---
**Algorithm.** Two identities are used. With `m` the product of the distinct primes of `n`, `Phi_n(x) = Phi_m(x^(n/m))`; and `Phi_m(y)` is the product over the divisors `d` of `m` of `(y^d - 1)^mu(m/d)`. `builtin_cyclotomic` factors `n` and then chooses by the type of `x`.

- Symbolic `x`: `cyc_poly_build` multiplies the factors `(1 - x^d)^±1` as truncated power series, one linear sweep for each. Only the lower half of the coefficients is computed, because the polynomial is palindromic. The sweeps run in 64-bit integers and are repeated in GMP if one overflows. `cyc_symbolic` writes out the sum.
- Exact integer or rational `x`: `cyc_exact` evaluates the product in GMP integers, without expanding the polynomial. The values at 0, 1 and -1 come from closed forms.
- Machine real or complex `x`: `cyc_eval_r` and `cyc_eval_c` evaluate the product with a separate binary exponent, so that nothing overflows. A real value outside the range of a double is returned as an arbitrary-precision number.
- Arbitrary-precision real `x`: the product at the precision of `x` plus guard bits. Other numbers, such as exact complex ones, use Horner's rule in `cyc_horner`.

**Data structures.** A dense array of half the coefficients of `Phi_m`. The machine code is shared with packed arrays and `Compile[]`.

**Complexity / limits.** With `k` distinct primes, `2^k` sweeps of length `EulerPhi[m]/2`, or `2^k` factors at a number. A polynomial that would not fit in memory is refused with `General::nomem`. Attributes: `Listable`, `Protected`.
