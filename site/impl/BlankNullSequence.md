---
source: src/match.c
---
**What it is.** `BlankNullSequence` is a pattern object without a C handler. The parser turns `___` into `BlankNullSequence[]`, `___h` into `BlankNullSequence[h]`, and `x___` into a `Pattern` with this body. It matches a run of any number of arguments, also an empty one.

**What reads it.** `is_sequence_blank` in `match.c` reports the smallest length, 0, and the head; that length is the only difference from `BlankSequence`. `match_args_internal` tries the possible lengths of the run, the shortest first. For each length it checks the head of every element, binds the name to a `Sequence` of the elements, which is `Sequence[]` for an empty run, and matches the rest. When the rest fails it goes back and lengthens the run.

**Limits.** A pattern such as `{___, x_, ___, x_, ___}` tries all positions, so the cost grows with a power of the number of arguments. Attributes: `Protected`.
