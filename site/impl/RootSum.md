---
references:
  - "Manuel Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed. (Springer, 2005)."
source: src/root.c
---
**Algorithm.** `builtin_rootsum` brings both functions into slot form and tries three evaluations in turn; if none applies the call stays symbolic.

- `rootsum_try_lagrange` recognises `a(r)/(d'(r) (x - r))` summed over the roots of a squarefree `d`, which is `a(x)/d(x)` by Lagrange interpolation. This is the form that appears when the logarithmic part of an integral is differentiated.
- `rootsum_try_rational` handles any rational function of the root, for a squarefree polynomial of degree at most 12. It inverts the denominator modulo the polynomial, which leaves a polynomial in the root, and sums that with Newton's identities for the power sums of the roots.
- `rootsum_try_numeric` applies when the polynomial or the function contains an inexact number: the roots come from `NRoots` at the precision of the input, and the values are added.

**Data structures.** Two pure functions. `root_make_rootsum`, called by the rational integrator (`src/intrat.c`), builds them in the form with `#1`. A small table remembers pairs for which the rational method does not apply, so that repeated evaluation is cheap.

**Complexity / limits.** The roots are never computed in the exact methods. Derivatives are handled by `src/deriv.c`, which differentiates the body. Attribute: `Protected`.
