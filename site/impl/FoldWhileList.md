---
source: src/funcutil.c
---
**Algorithm.** `builtin_foldwhilelist` calls `foldwhile_core`, which it shares with `FoldWhile`, with a flag that asks for all the values. It needs exactly four arguments, and the third one must be a list. The result starts with x. Before each step `test[value]` is evaluated for the newest value, and the loop stops unless that gives the symbol `True`. Otherwise `f[value, element]` is evaluated with the next element and appended. The loop also ends when the elements are used up.

The value that made the test fail has been appended by then, so it is the last element of the result. This is also how the two cases can be told apart: if the last element passes the test, the list ran out.

**Data structures.** An array of values with room for one more element than the input list, cut to the number of values reached.

**Complexity / limits.** At most one application of `f` and one of `test` per element of the list. Attributes: `Protected`.
