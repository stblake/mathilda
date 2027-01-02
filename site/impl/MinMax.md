---
source: src/list/minmax.c
---
**Algorithm.** `builtin_minmax` evaluates `Min[list]` and `Max[list]` and returns the two values in a list. All the rules for exact numbers, symbols, nested lists and empty lists are therefore those of `Min` and `Max`. The argument may be a list, an association (whose values are used), a packed array, an `NDArray` or a linked list.

With a second argument, `minmax_padded` widens the result. A number `d` gives `{min - d, max + d}`, a pair `{d1, d2}` gives `{min - d1, max + d2}`, and `Scaled[s]` uses `s` times the difference between maximum and minimum at both ends.

**Data structures.** None. The list is shared by both calls, not copied, and for a numeric array each call scans the buffer directly.

**Complexity / limits.** Two linear passes over the data. The result for an empty list is `{Infinity, -Infinity}`, the neutral values, so combining it with other ranges is safe. Any other kind of argument leaves the call unevaluated. Attribute: `Protected`.
