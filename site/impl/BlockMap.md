---
source: src/funcutil.c
---
**Algorithm.** `builtin_blockmap` takes three or four arguments; with another number it issues a message and stays unevaluated. It builds the call `Partition[list, n]` or `Partition[list, n, d]` and evaluates it. If that does not give a list, because the block size is not a positive integer or `list` has no parts, the whole call stays unevaluated. Otherwise it returns `Map[f, blocks]`, which the evaluator carries out.

All rules about blocks are therefore those of `Partition`: the offset defaults to the block length, incomplete blocks at the end are dropped, and the blocks of a matrix consist of rows. `f` is mapped at the first level of the partition.

**Data structures.** The list of blocks exists in full before `f` is applied for the first time.

**Complexity / limits.** For a list of length L there are about L/d blocks of n elements, so an offset of 1 copies n L elements. For long lists and standard functions `MovingAverage`, `ListConvolve` or `Differences` avoid that. Attributes: `Protected`.
