---
source:
  - src/core.c
  - src/numeric.c
  - src/eval.c
---
**Algorithm.** `system_constants_init` installs the OwnValue `Infinity`. `numeric_max_precision` (`src/numeric.c`) reads it, and `numeric_mpfr_prec_clamp` caps the bit width of every MPFR constructor at `numeric_digits_to_bits($MaxPrecision)` when the value is finite. The cap also applies to the working precision inside `N`, including its extra-precision loop. `numeric_bound_requested_precision` caps a requested precision and emits `N::preclg`. `apply_assignment` (`src/eval.c`) validates new values with `precision_bound_valid`, which accepts a positive real or `Infinity` that is at least `$MinPrecision`. Any other value emits `$MaxPrecision::precset` and keeps the old one.

**Data structures.** An unprotected OwnValue, read through a cached `SymbolDef` and a generation counter.

**Complexity / limits.** O(1) for each number constructed. Machine numbers are unaffected. A finite cap also bounds the extra working precision `N` can use internally.
