---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as the anchor `\z`. That is the absolute end of the subject.
It differs from `$` and `\Z` of regular expressions, which also hold before a final newline.
`StringEndsQ` (`stringcontainsq.c`) is built on it: the pattern is rewritten to
`p ~~ EndOfString` and then searched for.

**Limits.** A search still starts at the left, so `__ ~~ EndOfString` gives the longest text
that reaches the end, not the shortest.
