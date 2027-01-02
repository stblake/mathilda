---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `[+-]?(?:\d+\.?\d*|\.\d+)`: an optional sign, then either
digits with an optional point and more digits, or a point and digits.

**Limits.** The quantifiers are greedy, also inside `Shortest`. Nothing is checked about the
characters around the match, so the number in `"a12"` is found, and `"1.2.3"` gives `"1.2"` and
`".3"`. Patterns are compiled for Unicode character properties, so `\d` accepts decimal digits
of other scripts.
