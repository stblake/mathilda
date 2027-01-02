---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `(?:\A|(?<=\n))`: the start of the subject, or a place
just after a line feed. It does not use the `^` of regular expressions, whose meaning depends on
an option.

**Limits.** Only the line feed ends a line; a lone carriage return does not. The position after
a final line feed counts as the start of a line, although `^` in multi-line mode excludes it.
