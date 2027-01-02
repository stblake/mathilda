---
source: src/list/minmax.c
---
**Algorithm.** `builtin_min` works in stages. An association is replaced by its values. A packed array or `NDArray` is scanned in its buffer by `ndred_min`, and array arguments among others are reduced first. An `Interval` is replaced by its lowest end point. Then lists are spliced into the argument sequence, one level for each evaluation, until none are left.

For the remaining arguments, `Indeterminate` makes the result `Indeterminate`, an explicit complex number gives the message `Min::nord`, and `-Infinity` is returned at once. Otherwise one pass keeps the smallest of the real numeric quantities. These include exact constants such as `Pi` and `Sqrt[2]`, which are compared by value and returned in exact form. `Infinity` is dropped. Everything else is collected as symbolic, without adjacent repetitions.

If only one thing is left it is the result; otherwise the result is `Min[number, symbols...]`. `Min[]` and `Min[{}]` are `Infinity`.

**Data structures.** An array of symbolic arguments and one current minimum.

**Complexity / limits.** Linear in the number of elements, without sorting beyond the canonical order of the arguments. Symbols are not compared using assumptions, so `Min[x, x + 1]` stays as it is.
