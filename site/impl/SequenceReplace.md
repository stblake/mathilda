---
source: src/funcutil.c
---
**Algorithm.** `builtin_sequencereplace` takes a list, a rule or a list of rules, and optionally the largest number of replacements. It walks through the list from left to right. At each position it tries the rules in the order given, and for each rule the sublists that start there, from the longest to the shortest of length 1. Whether one fits is decided by `MatchQ`. At the first hit `Replace` applies the rule to the sublist, the result is appended to the output as one element, and the walk continues behind the sublist. If no rule fits, the element itself is appended and the walk moves on by one.

The output is returned as a list and evaluated as usual; that is when a `Sequence` is spliced in.

**Data structures.** An output array with at most as many entries as the input.

**Complexity / limits.** For n elements and r rules there can be about r n^2/2 calls of `MatchQ`, each on a new sublist. Matches never overlap, and the option `Overlaps` of the related functions does not exist here. Attributes: `Protected`.
