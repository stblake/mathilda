---
source: src/internal/distributions.m
---
**Algorithm.** `DiracDelta` is defined by rules in `distributions.m`. A nonzero real argument gives 0, and so does a product with one such factor. An argument with a visible minus sign is flipped, since the impulse is even, and a numeric factor `c` is taken out as `1/Abs[c]`. The derivatives are 0 away from the origin.

Integration is done in C by `integrate_dirac_try` (`calculus/integrate_dirac.c`), which runs before the other methods:

1. The roots `r` of the argument `g(x)` inside the range are found.
2. Each root adds the other factor at `r` divided by `Abs[g'(r)]`. A root at an end of the range counts half.
3. For a derivative of order `n` of the impulse, the other factor is differentiated `n` times with the sign `(-1)^n`.
4. Without limits the result is a `HeavisideTheta`.

`D[HeavisideTheta[x], x]` produces it, and the Laplace and Fourier transforms and `DSolve` accept it.

**Data structures.** Rules on ordinary expressions; there is no array or compiled kernel, because the head has no numeric value at its support.

**Complexity / limits.** The roots of the argument must be found exactly; otherwise the integral stays unevaluated. Products of impulses at the same point have no meaning and are not checked. Attributes: `Listable`, `Orderless`, `Protected`.
