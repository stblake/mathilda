---
source: src/funcutil.c
---
**Algorithm.** `builtin_foldpairlist` calls `foldpair_core`, which it shares with `FoldPair`. The third argument must be a list. Starting with the state y, the core applies `f[state, element]` for each element, evaluates it, and checks that the value is a list of exactly two elements. The second element becomes the next state. The first one is put into the result, or `g[{out, next}]` if a function `g` was given as the fourth argument.

If a value is not a pair, everything computed so far is discarded and the original call is returned unevaluated. So a function without a definition does not give a half-finished result. An empty list gives an empty list. With fewer than three or more than four arguments a message about the argument count is issued.

**Data structures.** An output array of the length of the input, and the current state.

**Complexity / limits.** One application of `f` per element, and of `g` if it is given. Side effects of `f` are not undone when a later step fails. Attributes: `Protected`.
