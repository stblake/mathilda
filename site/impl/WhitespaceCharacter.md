---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `\s`, with no quantifier. Patterns are compiled for
Unicode character properties, so `\s` covers the ASCII blanks (space, tab, line feed, vertical
tab, form feed, carriage return) and the Unicode spaces.

**Limits.** The zero-width characters of Unicode are not white space and do not match. A
Windows line ending is two characters, a carriage return and a line feed, and counts twice.
