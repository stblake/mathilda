---
source: src/comparisons.c
---
**Algorithm.** `builtin_less` calls `evaluate_inequality` with the accepted sign -1. If an argument is `Indeterminate` or a NaN the result is `False`. Otherwise each neighbouring pair is ordered on its own by `compare_numeric_ex`, which chooses the method by the kind of the operands:

- integers and rationals: exactly, in machine integers or GMP;
- the real infinities: by sign; an interval against a number: when the interval lies on one side;
- two inexact numbers, or an exact and an inexact one: with a relative tolerance, 2^-46 at machine precision;
- exact constants: from their machine values if these are clearly apart, otherwise at increasing MPFR precision (`cmp_exact_order`), with an exact zero test for equality.

A pair that certainly fails makes the chain `False`; pairs that certainly hold are dropped; if nothing is decided the call stays unevaluated. A complex number issues `Less::nord` once.

**Data structures.** One verdict per pair, on the stack for up to 16 pairs.

**Complexity / limits.** Linear in the number of arguments. The head is not `Listable`. `Compile` lowers the two-argument form. Attributes: `Protected`.
