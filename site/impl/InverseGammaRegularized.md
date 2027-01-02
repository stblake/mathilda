---
source: src/special_functions/invgammareg.c
references:
  - "A. R. DiDonato and A. H. Morris, *Computation of the incomplete gamma function ratios and their inverse*, ACM Trans. Math. Software 12 (1986) 377-393."
---
**Algorithm.** `builtin_inversegammaregularized` sends real machine arguments to `sf_igamma_inv`. It takes a starting value from DiDonato and Morris and refines it by Halley steps on the logarithm of the smaller of the two tails, inside a bracket that always contains the root. Working with the smaller tail and its logarithm keeps the accuracy for extreme probabilities. The three-argument form first moves `s` by the value at `z0`, again on the smaller tail.

Complex arguments use `sf_igamma_inv_complex`, which follows the root from a real problem to the wanted one. Arbitrary precision uses `flint_num_inverse_gammareg`: Newton steps on Arb values, with the precision doubled at each step.

Exact rules: `s = 0` gives `Infinity`, `s = 1` gives 0, and `a = 1` gives `-Log[s]`. Other exact calls stay symbolic.

**Data structures.** Doubles; Arb balls for arbitrary precision. Packed lists, `NDArray`s and `Compile[]` use the same kernels.

**Complexity / limits.** A few evaluations of the incomplete gamma function per value. A real `s` outside `[0, 1]` is not evaluated, and no derivative is given. Attributes: `Listable`, `NumericFunction`, `Protected`.
