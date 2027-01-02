---
source: src/list/take_drop.c
---
**What it is.** `UpTo` is a symbol without a C function; `UpTo[n]` stays as it is until another function reads it. Attribute: `Protected`.

**Who reads it.** Each function looks for the head `UpTo` in its own count argument and replaces the count by the smaller of `n` and the number available:

- `Take` and `Drop`: `get_seq_spec_indices` in `src/list/take_drop.c`.
- `Partition`: `src/list/partition.c`, where the block size becomes an upper limit and a shorter last block is kept.
- Spans in `Part`: `span_slot` in `src/part.c`.
- `StringPartition`: `src/strings/stringpartition.c`; the largest and smallest elements: `src/list/setops.c`; `RandomSample`: `src/random.c`.
- `Eigenvalues` and related functions: `src/linalg/eigen.c`; the singular value functions: `src/linalg/svdecomp.c` and `src/linalg/singularvaluelist.c`.
- `FindClusters`: `src/list/find_clusters.c`, where it is the greatest number of clusters allowed.

**Limits.** A function that does not know `UpTo` leaves the call unevaluated. A negative `n` is not a valid count.
