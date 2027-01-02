---
source: src/comparisons.c
---
**Algorithm.** `builtin_unsameq` compares every pair of arguments and gives `False` at the first pair that is the same, `True` if there is none. With fewer than two arguments the result is `True`. The comparison is `sameq_tolerant`, the one `SameQ` uses. It first tries structural equality (`expr_eq`). Two inexact numbers count as the same if they differ by no more than the last bit; the number of decimal digits ignored is the value of ``Internal`$SameQTolerance``. Compound expressions are compared head by head and argument by argument, so the tolerance also applies to numbers inside lists. An exact number is never the same as an inexact one, and nothing is evaluated numerically.

**Data structures.** None. A packed list is unpacked only when it is compared with something that is not structurally equal to it.

**Complexity / limits.** n(n-1)/2 comparisons for n arguments, each at most linear in the size of the expressions. For a long list `DuplicateFreeQ` is the better test. Attributes: `Protected`.
