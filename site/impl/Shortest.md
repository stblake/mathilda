---
source: src/match.c
---
**What it is.** `Shortest[p]` is a pattern wrapper without a C handler. It asks the matcher to try the possible lengths of a sequence from the smallest to the largest.

**What reads it.** `match_args_internal` in `match.c` removes the wrappers `Longest`, `Shortest`, `Pattern` and `Optional` from the next pattern and remembers which of them it found. Short sequences are tried first in any case, so for `__`, `___` and `..` in lists the wrapper states the default. For an `Optional` pattern it has an effect: the default value is tried before the argument. With a priority as the second argument `match_args_priority` chooses the lengths for the pattern with the highest priority first; that is done for ordinary heads, and not for heads that are `Flat` or `Orderless`.

The string functions translate the wrapper for their own pattern engine. There long matches are the default, and the wrapper changes the result.

**Limits.** The number of attempts in the worst case is the same as without the wrapper. Attributes: `Protected`.
