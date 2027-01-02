---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `[[:alpha:]]`. Patterns are compiled for Unicode
character properties, so this is the property L, a letter of any script. `_?LetterQ` is
translated to the same class, and the two therefore accept the same characters.

**Limits.** A letter written as a base letter and a separate combining accent is two
characters, and the accent is not a letter. `IgnoreCase` makes no difference, since both
cases are accepted already.
