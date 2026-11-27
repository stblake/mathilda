---
source:
  - src/poly/ratcanon.c
  - src/poly/flint_bridge.c
---
**Algorithm.** An internal test entry point of the rat_canon engine, the unified rational normaliser behind `Together` and `Cancel`. `builtin_ratcanon_normalize` (`src/poly/ratcanon.c`) calls `rat_canon_normalize(e, RCM_TOGETHER)`, the same call `Together` makes on an exact single-argument input (`src/rat.c`). The call has two phases.

`rat_canon_build` turns `e` into one generator tower:

1. `rt_expand_exp_sums` splits `E^(a + b)`, so commensurate exponentials share one fundamental generator.
2. Every transcendental kernel (`Log[...]`, `E^...`, `Tan[...]` and the like) becomes a free generator `$rcgN$`. Logs are never expanded, because that would be value-changing off the principal branch.
3. Every algebraic generator (`I`, a radical, a root of unity) becomes a generator with its minimal relation, for example `g^2 + 1` for `I`.
4. The algebraic generators are ordered first, so their relations form a Groebner basis.

`rat_canon_reduce` then hands the fraction to `flint_tower_reduce` (`src/poly/flint_bridge.c`). That function combines over the free ring (`fmpz_mpoly_q_canonicalise`), reduces the numerator and denominator modulo the relation ideal, and re-cancels. If a radical is left in the denominator, `rat_canon_nf_complete` runs a number-field GCD (`flint_extension_gcd`). Finally `rco_sign_normalize` makes the leading term of the denominator positive.

**Data structures.** A `RatCanonForm` holds an ordered `RcGen` array (the kernel, the generator name, the kind, and the relation or `NULL`), the numerator, the denominator and a heuristic main variable. The reduction runs in FLINT `fmpz_mpoly_q`.

**Complexity / limits.** One multivariate rational-function reduction plus an ideal reduction by the relations. The builtin returns `NULL`, leaving the call unevaluated, whenever the engine declines:

- inexact input;
- a kernel outside the tower's scope, such as `Sin`;
- a radical case that only the classical cascade handles.

`Together` falls back to its older cascade in exactly those cases. The output denominator is expanded and sign-normalised. `Together`'s user-level form can differ: `Together[1/(x - 1) - 1/(x + 1)]` keeps it factored. This is a test hook, not a user-facing function: use `Together`.
