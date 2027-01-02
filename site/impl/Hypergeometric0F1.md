---
source: src/special_functions/hypergeopfq.c
references:
  - "NIST DLMF, §16.2 (generalized hypergeometric series) and §10.39 (relations to modified Bessel functions)."
---
**Algorithm.** `builtin_hypergeometric_0f1` tries three steps in order:

1. Machine arguments go to `hg_machine_head`, which calls the kernel `sf_machine_hyper0f1` (or `sf_machine_hyper0f1_c` for complex numbers). It sums the series for small arguments and uses Bessel-type asymptotic and elementary forms for large ones.
2. `hg_0f1_halfint_exact` writes the values at `b = 1/2` and `b = 3/2` for an exact rational `z` directly.
3. Everything else is passed on as `HypergeometricPFQ[{}, {b}, z]` and evaluated there. That supplies `z = 0`, the elementary forms at symbolic `z`, and arbitrary precision through Arb (`flint_num_hyp0f1`). Arb uses Bessel asymptotics for large `|z|`, so a large negative `z` does not lose digits. If the call does not reduce, it keeps its own head.

**Data structures.** Doubles in (re, im) pairs on the machine path, Arb balls for arbitrary precision. Packed lists, `NDArray`s and `Compile[]` use the machine kernel.

**Complexity / limits.** The function is entire in `z`. A value too large for a double is returned as an extended-exponent number, and one beyond that range as `Overflow[]`. `D` in `z` raises `b` by 1 and divides by `b`; the derivative in `b` is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.
