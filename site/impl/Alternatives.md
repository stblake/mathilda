---
source: src/match.c
---
**What it is.** `Alternatives[p1, p2, ...]`, written `p1 | p2 | ...`, is a pattern object without a C handler. Outside a pattern it is an inert expression. It is not flat or orderless, so the order of the alternatives is kept.

**What reads it.** `match_internal_impl` in `match.c` tries the alternatives from left to right. For each it matches the expression and then the rest of the surrounding pattern. If the rest fails, the bindings made so far are undone and the next alternative is tried, so a later alternative can succeed where an earlier one matched too early. An alternative may also be a sequence pattern; the function that computes the possible lengths of a pattern takes the smallest and largest length over all alternatives.

The string functions translate the head into an alternation of their own pattern engine.

**Limits.** In the worst case every combination of alternatives in a pattern is tried. Attributes: `Protected`.
