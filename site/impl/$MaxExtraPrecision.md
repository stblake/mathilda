---
source:
  - src/core.c
  - src/numeric.c
---
**Algorithm.** Not a builtin: a settable system variable. `system_constants_init` (`src/core.c`) installs the OwnValue `$MaxExtraPrecision = 50.` and deliberately leaves it unprotected. `numeric_max_extra_bits` (`src/numeric.c`) reads it and converts digits to bits (`ceil(digits log2 10)`). `Infinity` means the internal cap of 100000 digits, and any exact or machine number is read by value. Three adaptive searches cap their working precision at `p + $MaxExtraPrecision` (plus a guard), where `p` is the requested precision:

1. **`N[expr, p]` on a cancelling sum.** The expression is re-evaluated at rising precision until two passes agree to `p` bits and no addition cancelled below `p`.
2. **The branch-cut side decider.** For an exact argument on a cut whose sign `qqbar` cannot settle, the argument alone is raised until its cut component separates from `0`.
3. **The analogous decider for the elliptic integrals.**

When the cap is reached without certification, `N` issues `N::meprec` through the message funnel and returns what the last pass gave.

**Data structures.** One OwnValue on the symbol. The cap is also clipped by `$MaxPrecision`. `LatticeReduce`'s precision search reads the same variable (`src/linalg/latticereduce.c`).

**Complexity / limits.** The bound controls cost: each extra pass re-evaluates the whole expression at a higher MPFR width. An exact zero that cancels to `0.` at every allowed width is reported with `N::meprec` instead of being invented. Use `Block[{$MaxExtraPrecision = n}, ...]` to raise the cap locally.
