---
source: src/funcutil.c
---
**Algorithm.** `builtin_foldpair` calls `foldpair_core`, which it shares with `FoldPairList`, with a flag that asks for the last output only. The third argument must be a list. Starting with the state y, the core applies `f[state, element]` for each element, evaluates it, and checks that the value is a list of exactly two elements. The second element becomes the next state. The first one is the output, or `g[{out, next}]` when a function `g` was given. In this form only the output of the last step is kept.

If a value is not a pair the work is discarded and the original call is returned unevaluated. The same happens for an empty list, where there is no last pair. With fewer than three or more than four arguments a message about the argument count is issued.

**Data structures.** Only the current state and the current output are held, so the memory needed does not grow with the list.

**Complexity / limits.** One application of `f` per element, and of `g` if it is given. Attributes: `Protected`.
