---
source: src/poly/poly.c
---
**Algorithm.** `builtin_polynomialquotient` strips an optional `Extension -> α`/`Automatic`
(routing to `polynomialdivrem_with_extension` over `Q(α)` when applicable), then calls the
shared `poly_div_rem(p, q, x, &Q, &R)` and returns the expanded quotient `Q`, discarding `R`.
`poly_div_rem` is textbook **field long division** in `x`: it expands both operands, repeatedly
forms the next quotient term `(lc(R)/lc(q)) · x^(deg R − deg q)`, subtracts `term·q` from the
running remainder `R`, and stops when `deg R < deg q`. A fast path detects exact integer/bigint
leading-coefficient divisions (via `mpz_tdiv_qr`) so the subtraction step never needlessly
introduces rationals; otherwise quotient coefficients are formed symbolically. Coefficients are
extracted with `get_coeff_expanded` against the already-expanded divisor.

**Data structures.** `Expr` polynomial trees in expanded form; quotient and remainder are
returned through `out_Q`/`out_R` pointers.

**Options.** `Modulus -> m` is read by `poly_modulus_option` and handled by `poly_divrem_modulus`: a word-size prime goes to FLINT's `nmod_poly` division (`flint_nmod_poly_divrem`); any other `m >= 2`, including one beyond 64 bits, goes to `poly_divrem_mod_classical`, which reduces both polynomials modulo `m`, requires the leading coefficient of the divisor to be coprime to `m`, divides, and reduces the result with `PolynomialMod`. Without options a dense univariate division over the rationals is done by `poly_dense_q_divrem`, and a dividend that is a rational function in `x` by `polydiv_rational_dividend`. A non-polynomial argument gives `PolynomialQuotient::poly`.
