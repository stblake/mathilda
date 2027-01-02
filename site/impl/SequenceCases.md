---
source: src/funcutil.c
---
**Algorithm.** `builtin_sequencecases` takes a list and a pattern, or a rule whose left-hand side is the pattern. `fu_seq_args` reads an optional maximum number of matches and the setting of `Overlaps`. The search itself is `fu_seq_scan`, which `SequencePosition` uses as well. For each start position, from left to right, it builds the sublists from the longest to the shortest of length 1 and asks `MatchQ` (`fu_seq_match`) whether the pattern fits. The first hit ends the search at this start. The scan goes on after the match, or at the next element with `Overlaps -> True`.

The matching sublist is the result for a pattern. For a rule, `Replace` applies the rule to the sublist, so conditions and delayed right-hand sides work as usual.

**Data structures.** An array of pairs with the first and last index of each match.

**Complexity / limits.** For n elements there can be n(n+1)/2 calls of `MatchQ`, each on a new sublist, because the length of the pattern is not analysed beforehand. Attributes: `Protected`.
