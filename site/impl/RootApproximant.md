---
source: src/poly/rootapproximant.c
references:
  - "A. K. Lenstra, H. W. Lenstra and L. Lovász, *Factoring polynomials with rational coefficients*, Math. Ann. **261** (1982) 515-534."
---
**Algorithm.** `builtin_rootapproximant` reads the options and the degree limit and calls `ra_recognise`. The number is first mapped to size between 1 and 32, by taking the reciprocal or dividing by a power of 2.

1. For a real number every convergent of the continued fraction within the tolerance is a candidate of degree 1.
2. For the degrees 2, 3, ... and then a sparser sequence, a lattice is built from the scaled powers `1, w, w^2, ...` and reduced with FLINT's `fmpz_lll`. The first reduced row gives a polynomial that is nearly zero at `w`. It is factored, and an irreducible factor with a certified root close enough to `w` is a candidate.
3. Each candidate gets a score: the number of bits in which it agrees with the input, minus the number of bits needed to write down its polynomial, minus a threshold that grows with the degree and measures what chance would give. The `"DegreeCost"` is subtracted here as well.

The candidate with the highest nonnegative score wins; on a tie the lower degree does. Without one, the answer is the simplest rational that reproduces the input to its full precision.

**Data structures.** Integer matrices and polynomials, complex balls and exact algebraic numbers (`qqbar`) from FLINT. `flint_qqbar_get_expr` converts the winner to a rational, a radical or a `Root` object.

**Complexity / limits.** The lattice reductions dominate and grow quickly with degree and precision. The search stops early when no higher degree can beat the best score. Without FLINT only exact rationals are handled. Attributes: `Listable`, `Protected`.
