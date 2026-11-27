---
source:
  - src/core.c
  - src/numeric.c
  - src/eval.c
---
**Algorithm.** `system_constants_init` installs the OwnValue `0`. `numeric_min_precision` (`src/numeric.c`) reads it through the cached `precision_bound_digits`. Every MPFR constructor then passes its bit width through `numeric_mpfr_prec_clamp`, which raises it to `numeric_digits_to_bits($MinPrecision)`. `numeric_bound_requested_precision` applies the same bound to a precision argument of `N` or `SetPrecision`, and emits `N::precsm` when it raises the request. An assignment is checked in `apply_assignment` (`src/eval.c`) by `precision_bound_valid`, which accepts a real `>= 0` and `<= $MaxPrecision`. Any other value emits `$MinPrecision::precset` and the old value stays.

**Data structures.** An ordinary (unprotected) OwnValue. The C readers cache the `SymbolDef` and a generation counter, so with the defaults each clamp costs only two OwnValue reads.

**Complexity / limits.** O(1) for each number constructed. Machine `double`s are never clamped. `Block[{$MinPrecision = $MaxPrecision = p}, ...]` turns every arbitrary-precision number into a fixed `p`-digit one. Precision itself is fixed-width MPFR, with no significance tracking.
