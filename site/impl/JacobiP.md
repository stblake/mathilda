---
references:
  - "NIST Digital Library of Mathematical Functions, §18.5.7, §18.9.2, §15.9.1 (Jacobi polynomials)."
source: src/special_functions/jacobi_p.c
---
**Algorithm.** `builtin_jacobi_p` hands the call to `jacobi_p_eval`, which works in layers. For an exact non-negative integer degree with an inexact argument, it runs the forward three-term recurrence (DLMF 18.9.2). The recurrence runs at machine precision through `sf_machine_jacobi_p` (the helper the NDArray kernel and `Compile[]` share), or in MPFR through `jp_numeric_recurrence`. The explicit polynomial is avoided there because its coefficients grow like `4^n` and cancel near `x = 1`. For exact `a, b, x`, `jp_poly_exact` builds the polynomial with exact rational coefficients (`jp_u_coeffs` over `mpq_t`), and a rational `x` is evaluated by Horner's rule in `(x-1)/2`. A symbolic `a` or `b` takes the sum form, expanded by `jp_poly_symbolic`. A non-integer or complex degree, or a degenerate recurrence (`a + b` a negative integer `<= -2`), becomes `Binomial[n+a, n] Hypergeometric2F1[-n, n+a+b+1; a+1; (1-x)/2]` (`jp_numeric_hyp`). The special values `P_0 = 1` and `P_n(1) = Binomial[n+a, n]` are always applied.

**Data structures.** `mpq_t` coefficient arrays (`jp_mpq_array_new`), MPFR real/imaginary pairs for the arbitrary-precision recurrence, and `Expr` trees for the symbolic forms.

**Complexity / limits.** The recurrence is `O(n)`, up to a degree of 2,000,000. The exact rational polynomial is built up to degree 2000 (`JP_POLY_CAP`), and expansion with symbolic parameters is limited to degree 40 (`JP_SYM_CAP`).
