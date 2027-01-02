---
source: src/special_functions/hypergeopfq.c
references:
  - "NIST DLMF, §15.2 (Gauss's function and its regularized form; 15.2.3 is the limit at c = -m)."
---
**Algorithm.** `builtin_hypergeometric_2f1_regularized` calls `hg_named_reg` with two upper parameters. The steps are:

1. Machine arguments go to the compiled kernel of `Hypergeometric2F1` in its regularized form, through `hg_machine_head`. Points it declines, and arbitrary precision, go to Arb's regularized function (`flint_num_hyp_certified`), which works at the poles of `Gamma[c]` too and raises the working precision until the digits are certain.
2. At an exact `c = -m`, a non-positive integer with `m <= 2000`, the series is shifted: the result is `Pochhammer[a, m + 1] Pochhammer[b, m + 1] z^(m + 1)` times the function with `a + m + 1`, `b + m + 1` and `m + 2`.
3. Otherwise `HypergeometricPFQ` is evaluated. If it has a closed form (a polynomial, a logarithm, Gauss's sum at 1), that is divided by `Gamma[c]`; if not, the call stays symbolic with its own head.

**Data structures.** Doubles in (re, im) pairs on the machine path, Arb balls for arbitrary precision, ordinary expressions for the exact rules. Scalar calls also compile in `Compile[]`.

**Complexity / limits.** On the cut `z > 1` the value from below is taken. The function diverges at `z = 1` when `c <= a + b`, unless it is a polynomial. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Protected`.
