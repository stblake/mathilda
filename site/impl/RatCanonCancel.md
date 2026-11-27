---
source:
  - src/poly/ratcanon.c
  - src/poly/flint_bridge.c
---
**Algorithm.** An internal test entry point of the rat_canon engine. `builtin_ratcanon_cancel` (`src/poly/ratcanon.c`) calls `rat_canon_normalize(e, RCM_CANCEL)`, the same call `Cancel` makes on an exact single-argument input (`src/rat.c`). In Cancel mode a top-level `Plus` is mapped term by term: each term is normalised on its own and the results are re-added, so a sum of fractions is not combined. Each term goes through the same pipeline as `RatCanonNormalize`:

1. `rat_canon_build` builds the generator tower, with transcendental kernels free and algebraic generators carrying their minimal relation.
2. `rat_canon_reduce` calls `flint_tower_reduce`, which combines, reduces modulo the relation ideal and re-cancels.
3. `rat_canon_nf_complete` runs a number-field GCD when a radical is left in the denominator.
4. `rco_sign_normalize` applies the denominator-sign convention.

If any term declines, the whole call is unevaluated.

**Data structures.** The same `RatCanonForm` / `RcGen` tower IR and FLINT `fmpz_mpoly_q` arithmetic as `RatCanonNormalize`, with one temporary array of reduced terms for the Cancel split.

**Complexity / limits.** One reduction per top-level term. It declines on inexact input, on kernels the tower does not model (for example `Sin`), and on radical forms that only the classical path handles. `Cancel` then uses that classical path. This is a test hook for the engine, not a user-facing function: use `Cancel`.
