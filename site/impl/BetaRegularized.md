---
references:
  - "NIST Digital Library of Mathematical Functions, §8.17 (incomplete beta function), continued fraction 8.17.22."
source: src/special_functions/betaregularized.c
---
**Algorithm.** `builtin_betaregularized` handles three or four arguments. When every argument is a number and at least one is inexact, the machine kernel `sf_machine_betareg` (or `sf_machine_betareg4` for `I_z1 - I_z0`) runs. For `0 <= z <= 1` and `a, b > 0`, `br_real` evaluates the continued fraction DLMF 8.17.22 with modified Lentz (`br_cf`). It applies the fraction to `I_z(a, b)` or to `1 - I_(1-z)(b, a)`, whichever converges, choosing by comparing `z` with `(a+1)/(a+b+2)`. The result is multiplied by the prefactor `z^a (1-z)^b/(a B(a,b))`. `br_pref` computes the prefactor with `pow`, or with a Stirling/`log1p` form once `a, b >= 10` (`br_large`). A fraction that needs more than 64 levels, a cancelling complement, an out-of-range prefactor, and every complex or out-of-domain argument are answered by arb inside the kernel (`acb_hypgeom_beta_lower`, regularized). Exact arguments go to `br_exact`. If `a` is a non-positive integer the result is 1, and if `b` is, 0. The case `a = 1` gives `1 - (1-z)^b`, and `b = 1` gives `z^a - 0^a`. Positive integer `a, b` with exact numeric `z` give the terminating binomial sum.

**Data structures.** `double` values, with `1 - z` carried as a double-double (`sdd`). On the arb path, `acb_t` balls. The kernel is the one the n-ary NDArray map and `Compile[]` call.

**Complexity / limits.** At most 64 continued-fraction levels on the machine path. Near the transition point at large parameters, the result comes from arb, which takes 20–30 ms at `a = b = 10^6`.
