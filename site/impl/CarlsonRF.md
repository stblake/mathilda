---
source: src/special_functions/carlsonrf.c
references:
  - "B. C. Carlson, *Numerical computation of real or complex elliptic integrals*, Numer. Algorithms 10 (1995) 13-26."
  - "NIST DLMF, §19.16 (symmetric integrals) and §19.25 (relations to the Legendre forms)."
---
**Algorithm.** `builtin_carlsonrf` sends machine arguments to `sf_machine_carlson_rf`. It sorts the three arguments first, because the rounding of the algorithm depends on their order although the function does not.

- Real arguments `>= 0` with at most one zero use `elliptic_machine_carlson_rf`, Carlson's duplication algorithm. Each step replaces `x`, `y`, `z` by `(x + L)/4` and so on, with `L = sqrt(x y) + sqrt(y z) + sqrt(z x)`, which brings the arguments together; a short series about their mean ends it. `EllipticF` uses the same routine.
- Negative or complex arguments use Arb's `acb_elliptic_rf` at 53 bits.

Arbitrary precision goes to `flint_num_carlson_rf`, the same Arb function at the requested number of digits. The only exact rule is `R_F(x, x, x) = x^(-1/2)` for a nonzero number `x`.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` use the same helper.

**Complexity / limits.** The spread of the arguments shrinks by 4 at each step, so a handful of steps is enough. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.
