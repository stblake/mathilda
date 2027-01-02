---
source: src/funcutil.c
---
**Algorithm.** `builtin_sequenceposition` takes a list and a pattern for a sublist; a rule is not accepted here. `fu_seq_args` reads an optional maximum number of matches and the setting of `Overlaps`. Then `fu_seq_scan`, which `SequenceCases` uses as well, runs through the start positions from left to right. At each start it builds the sublists from the longest to the shortest of length 1 and asks `MatchQ` whether the pattern fits. The first hit is recorded with its first and last index. The scan goes on after the match, or at the next element with `Overlaps -> True`. The recorded pairs are returned as a list of two-element lists.

**Data structures.** An array of index pairs that grows with the number of matches.

**Complexity / limits.** For n elements there can be n(n+1)/2 calls of `MatchQ`, each on a new sublist. That is also the case for a literal sublist, for which no faster search is used. Attributes: `Protected`.
