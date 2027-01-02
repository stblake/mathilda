---
source: src/special_functions/invbetareg.c
references:
  - "M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions*, 26.5.22 (approximate inverse of the incomplete beta function)."
---
**Algorithm.** `builtin_inversebetaregularized` sends real machine arguments to `sf_ibeta_inv` (three arguments) or `sf_ibeta_inv4` (four). The start is the approximation 26.5.22 of Abramowitz and Stegun, or a power-law estimate near an end of the interval. Halley steps on the logarithm of the smaller tail follow, inside a bracket that always contains the root.

Arbitrary precision uses `flint_num_inverse_betareg`: Newton steps on Arb values of the incomplete beta function.

Exact calls go to `ibr_exact`:

- `s = 0` and `s = 1` give 0 and 1;
- `a = b = 1/2` gives `Sin[Pi s/2]^2`;
- integers `a` and `b` up to 50 with a rational `s` give the root of a polynomial in `(0, 1)`, as a radical or a `Root` object;
- one parameter `1/2` and the other an integer gives an algebraic number too, by a square-root substitution.

Any other exact call stays symbolic.

**Data structures.** Doubles; Arb balls for arbitrary precision; a coefficient list for the polynomial case. Packed lists and `Compile[]` use the machine kernel.

**Complexity / limits.** A few evaluations of the incomplete beta function per value. Complex arguments are not supported, and no derivative is given. Attributes: `Listable`, `NumericFunction`, `Protected`.
