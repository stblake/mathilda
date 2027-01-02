---
source: src/poly/poly.c
references:
  - "K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra* (Kluwer, 1992), chapter 2."
---
**Algorithm.** `builtin_polynomialquotientremainder` chooses among several division routines. A dividend that is a rational function goes to `polydiv_rational_dividend`: its denominator is inverted modulo the divisor with `PolynomialExtendedGCD`. With `Modulus`, `poly_divrem_modulus` uses FLINT for a word-size prime and a classical division followed by reduction otherwise. With `Extension`, `polynomialdivrem_with_extension` divides over an algebraic number field. Dense polynomials over the rationals use FLINT (`poly_dense_q_divrem`), and multivariate ones with a rational leading coefficient use `flint_multivariate_divrem_monic_lead`. Everything else uses the long division in `poly_div_rem`.

**Data structures.** `Expr*` polynomial trees, converted to FLINT dense or sparse polynomials on the fast paths. The field of an extension is a `QATower`.

**Complexity / limits.** Long division takes about `deg(p) deg(q)` coefficient operations. With symbolic leading coefficients the quotient has denominators in the parameters. The attribute is `Protected`.
