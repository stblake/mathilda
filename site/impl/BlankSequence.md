---
source: src/match.c
---
**What it is.** `BlankSequence` is a pattern object without a C handler. The parser turns `__` into `BlankSequence[]`, `__h` into `BlankSequence[h]`, and `x__` into a `Pattern` with this body. It matches a run of one or more arguments.

**What reads it.** `is_sequence_blank` in `match.c` reports the smallest length, 1, and the head. `match_args_internal` then tries the possible lengths of the run, the shortest first, up to the number of arguments that the other patterns leave over. For each length it checks the head of every element in the run, binds the name to a `Sequence` of the elements, and matches the rest. When the rest fails it goes back and lengthens the run. `Longest` reverses the order of the lengths.

**Limits.** A pattern with k sequences can need a number of attempts that grows like the k-th power of the number of arguments. Attributes: `Protected`.
