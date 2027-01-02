---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as the lookahead `(?=\n|\z)`: the next character is a line
feed, or the subject ends here. It does not use the `$` of regular expressions, whose meaning
depends on an option.

**Limits.** Only the line feed ends a line. In text with Windows line endings the carriage
return is the last character of the line and comes before the match. A string that ends in a
line feed has two such positions at its end, one before and one after it.
