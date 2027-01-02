---
source: src/special_functions/hypergeopfq.c
references:
  - "NIST DLMF, §16.2 (generalized hypergeometric series; the regularized function in §16.2(v))."
---
**Algorithm.** `builtin_hypergeometric_0f1_regularized` calls `hg_named_reg` with no upper parameter. The steps are:

1. Machine arguments go to the compiled kernel through `hg_machine_head`. Points it declines, and arbitrary precision, go to Arb's regularized function (`flint_num_hyp_certified`), which works at the poles of `Gamma[b]` too.
2. `hg_0f1_halfint_exact` writes the values at `b = 1/2` and `b = 3/2` for an exact rational `z`.
3. At an exact `b = -m`, a non-positive integer with `m <= 2000`, the series is shifted: the result is `z^(m + 1)` times the function at `b = m + 2`.
4. Otherwise `HypergeometricPFQ` is evaluated. If it has a closed form, that is divided by `Gamma[b]`; if not, the call stays symbolic with its own head.

**Data structures.** Doubles in (re, im) pairs on the machine path, Arb balls for arbitrary precision, ordinary expressions for the exact rules. Scalar calls also compile in `Compile[]`.

**Complexity / limits.** The function is entire, so every finite numeric call has a value. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Protected`.
