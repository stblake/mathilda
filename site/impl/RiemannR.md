---
references:
  - "J. P. Gram, \"Undersøgelser angaaende Mængden af Primtal under en given Grænse\" (1884): the Gram series for R(x)."
source: src/special_functions/riemannr.c
---
**Algorithm.** All evaluation uses the Gram series in `L = Log x`, `R(x) = 1 + Sum_k L^k/(k k! Zeta[k+1])`. It is entire in `L`, so it converges for every `x != 0`, complex `x` included (through the principal `Log`). The derivative `R'(x)` comes out of the same pass. `builtin_riemannr` sends machine real `x >= 1/e` to `sf_riemannr_r` and machine complex `x` with `|Log x| <= 3/2` to `sf_riemannr_c`. Both run `rr_gram_dd`, the series in double-double arithmetic (`rr_dd_*`, `rr_two_prod`), which is the same kernel the NDArray/packed map and `Compile[]` use. Other machine arguments, and every MPFR argument, take `rr_numeric` → `rr_eval_mpfr`. For `L < 0` the terms alternate and cancel catastrophically (they reach `10^14820` at the largest zero of R). That path therefore sizes its working precision from the largest term, and recomputes with more guard bits when the answer comes out smaller than its error budget. In `rr_gram_mpfr`, the factor `1/Zeta[k+1]` comes from a short Möbius Dirichlet series, accurate only to the absolute accuracy each term needs (`rr_mu_sieve`). Small `k` instead call `mpfr_zeta_ui`. `RiemannR[1] = 1` and `RiemannR[Infinity] = Infinity`. Any other exact argument stays unevaluated. `Derivative[1][RiemannR]` at an inexact point evaluates through ``Internal`RiemannRPrime`` (`builtin_riemannr_prime`), which gives `FindRoot` an analytic Newton step.

**Data structures.** An `rr_dd` (hi/lo double pair) on the machine path, MPFR real/imaginary accumulators on the arbitrary-precision path, a Möbius sieve table, and a one-entry memo (`rr_memo_get`/`rr_memo_put`) holding the value and derivative at the last point.

**Complexity / limits.** About `|L| + p` terms. For `0 < x < 1` the working precision grows like `|L| log2 e` extra bits.
