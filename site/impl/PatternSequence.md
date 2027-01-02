---
source: src/match.c
---
**What it is.** `PatternSequence[p1, ..., pm]` is a pattern object without a C handler. It matches neighbouring arguments that match p1 to pm in this order. Outside a pattern it stays inert, unlike `Sequence`, which is spliced into every call.

**What reads it.** The matcher treats two cases in `match.c`. Without a name, `match_args_internal` puts the patterns p1 to pm into the argument list in place of the object and continues with the longer list, so `f[PatternSequence[1, 2], 3]` is matched like `f[1, 2, 3]`, and `PatternSequence[]` disappears. With a name, as in `x : PatternSequence[...]`, the patterns cannot simply be spliced, because x has to get all the arguments they use. Then `mai_first_seq` and `mai_named_seq` match the patterns against the arguments and bind x to a `Sequence` of those used.

Inside `..` and `|` the object makes the repeated or chosen part several arguments wide.

**Limits.** With sequence patterns such as `__` inside, the possible divisions of the arguments are tried one after the other, as for `__` itself. Attributes: `Protected`.
