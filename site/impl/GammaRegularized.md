---
source: src/special_functions/gammaregularized.c
references:
  - "NIST DLMF, §8.2 and §8.4 (incomplete gamma functions) and §8.12 (uniform asymptotic expansions)."
---
**Algorithm.** `builtin_gammaregularized` sends machine arguments to compiled kernels first:

- Real `a > 0`, `z >= 0`: `sf_igamma_pq` returns `P` and `Q` together, each computed without forming `1 - p` from the other when that would lose digits. It chooses between the power series, a continued fraction, and Temme's uniform expansion for large `a` with `z` near `a`.
- Three arguments: `sf_igamma_diff`, which subtracts the smaller pair of tails.
- Complex arguments: `sf_igamma_q_complex`.

Arbitrary precision, and machine points the kernels decline, go to Arb through `flint_num_gammareg`.

Exact rules: `a = 1` gives `Exp[-z]`; a positive integer `a` up to 1000 with a rational `z` gives `Exp[-z] Sum[z^k/k!]`; a non-positive integer `a` gives 0; `z = 0` gives 1 for `a > 0`; `z = Infinity` gives 0. Any other exact call stays symbolic.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` use the same kernels.

**Complexity / limits.** Bounded time at machine precision, also for large `a`. `D` in `z` gives `-Exp[-z] z^(a - 1)/Gamma[a]`. Attributes: `Listable`, `NumericFunction`, `Protected`.
