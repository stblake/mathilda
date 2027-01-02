---
source: src/special_functions/hypergeopfq.c
references:
  - "NIST DLMF, §13.2 (Kummer's equation; the regularized solution is 13.2.3)."
---
**Algorithm.** `builtin_hypergeometric_1f1_regularized` calls `hg_named_reg` with one upper parameter. The steps are:

1. Machine arguments go to the compiled kernel of `Hypergeometric1F1` in its regularized form, through `hg_machine_head`. Points it declines, and arbitrary precision, go to Arb's regularized function (`flint_num_hyp_certified`), which works at the poles of `Gamma[b]` too and raises the working precision until the digits are certain.
2. At an exact `b = -m`, a non-positive integer with `m <= 2000`, the series is shifted: the result is `Pochhammer[a, m + 1] z^(m + 1)` times the function with parameters `a + m + 1` and `m + 2`.
3. Otherwise `HypergeometricPFQ` is evaluated. If it has a closed form (a polynomial, an exponential, an error function), that is divided by `Gamma[b]`; if not, the call stays symbolic with its own head.

**Data structures.** Doubles in (re, im) pairs on the machine path, Arb balls for arbitrary precision, ordinary expressions for the exact rules. Scalar calls also compile in `Compile[]`.

**Complexity / limits.** The function is entire, so every finite numeric call has a value. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Protected`.
