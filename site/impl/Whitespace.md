---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `\s+`. Inside `Shortest` the quantifier is written `+?`,
so the match is as short as possible. Patterns are compiled for Unicode character properties,
and `\s` then includes the no-break and other Unicode spaces.

**As a default.** `StringSplit["s"]` (`stringsplit.c`), `StringTrim["s"]` (`stringtrim.c`) and
`StringExtract["s", n]` (`stringextract.c`) build a `Whitespace` pattern themselves when no
pattern is given.
