---
source: src/special_functions/hypergeopfq.c
references:
  - "NIST DLMF, §16.2 (generalized hypergeometric series; the regularized function in §16.2(v))."
---
**Algorithm.** `builtin_hypergeometric_pfq_regularized` requires two lists and then tries, in order:

1. An `NDArray` or list as third argument is handled element by element, with the array kernel where it applies.
2. Machine numbers go to the compiled kernel (`hg_machine_pfq`). Points it declines, and arbitrary precision, go to `try_numeric` and from there to Arb's regularized function (`flint_num_hyp_certified`).
3. For an exact `bj = -m` with `m <= 2000` the series is shifted: every parameter grows by `m + 1`, `bj` becomes `m + 2`, and the result is multiplied by `z^(m + 1)` and the Pochhammer symbols of the upper parameters.
4. Otherwise `HypergeometricPFQ` is evaluated. If it has a closed form, that is divided by the gamma functions; if not, the call stays symbolic.

**Data structures.** Parameter lists are `List` expressions; numbers are (re, im) pairs of doubles or Arb balls. The three named regularized heads with one lower parameter end in this function and get their own name back.

**Complexity / limits.** The cost is that of the underlying series. There is no derivative rule. Attributes: `NumericFunction`, `Protected`. It is not `Listable`, because its parameters are lists.
