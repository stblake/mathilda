---
source: src/match.c
---
**What it is.** `Blank` is a pattern object without a C handler. The parser turns `_` into `Blank[]`, `_h` into `Blank[h]` and `x_h` into `Pattern[x, Blank[h]]`.

**What reads it.** The matcher in `match.c`. `is_blank` recognises the object and extracts the head, and `blank_head_matches` compares that head with the head of the expression. Atoms have no stored head, so their type decides: machine and large integers have the head `Integer`, machine and arbitrary-precision reals the head `Real`, and strings and symbols their own. `Blank[]` accepts everything. A match uses up exactly one argument, and then the matcher continues with the rest of the pattern.

A definition such as `f[x_Integer]` is more specific than `f[x_]` and is placed before it when rules are stored, whatever the order in which they were entered.

**Limits.** The test takes constant time for a symbol as head. Attributes: `Protected`.
