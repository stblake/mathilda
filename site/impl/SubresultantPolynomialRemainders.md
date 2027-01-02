---
source: src/poly/poly.c
references:
  - "K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra* (Kluwer, 1992), chapter 7."
  - "W. S. Brown, J. F. Traub, On Euclid's Algorithm and the Theory of Subresultants, JACM 18 (1971)."
---
**Algorithm.** `builtin_subresultantpolynomialremainders` checks with `PolynomialQ` that both inputs are polynomials in the symbol `x`, expands them, and orders them by degree. It then appends `pseudo_rem(previous, current, x)` until the remainder is zero or free of `x`. This is the plain pseudo-remainder sequence. The scaling factors of the subresultant chain are not divided out, because its main user, the logarithmic part of rational integration, needs only the degree and the primitive part of each entry. With `Modulus`, `subres_modulus_apply` reduces the inputs, builds the list, and reduces every entry.

**Data structures.** A growing array of `Expr*` polynomials, returned as a `List`.

**Complexity / limits.** There are at most `deg(b) + 1` divisions, but the coefficients can grow exponentially in length along the list. A remainder whose degree does not fall ends the list. The attribute is `Protected`.
