---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `\b`. PCRE2 tests the characters on both sides of the
position: exactly one of them must be in the class `\w`, the ends of the subject counting as
characters that are not. Patterns are compiled for Unicode character properties, so letters
with accents belong to words.

**Limits.** `\w` contains the underscore and `WordCharacter` does not, so a run of
`WordCharacter` can end where there is no boundary. There are no rules for particular
languages.
