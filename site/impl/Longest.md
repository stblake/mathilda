---
source: src/match.c
---
**What it is.** `Longest[p]` is a pattern wrapper without a C handler. It changes the order in which the matcher tries the possible lengths of a sequence.

**What reads it.** `match_args_internal` in `match.c` removes the wrappers `Longest`, `Shortest`, `Pattern` and `Optional` from the next pattern and remembers which of them it found. For a pattern that can take between a smallest and a largest number of arguments it normally tries the smallest number first; with `Longest` it starts from the largest and goes down. Each attempt is followed by the match of the remaining patterns, so the first success is the longest one that allows the rest to match.

With a priority as the second argument `match_args_priority` chooses the lengths for the pattern with the highest priority first. That is done for ordinary heads, and not for heads that are `Flat` or `Orderless`.

The string functions translate the wrapper for their own pattern engine.

**Limits.** The number of attempts in the worst case is the same as without the wrapper. Attributes: `Protected`.
