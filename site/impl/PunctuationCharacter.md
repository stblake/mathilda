---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `[[:punct:]]`. Patterns are compiled for Unicode
character properties. The class then contains the property P, punctuation of any script, and
the ASCII characters that have a symbol property S: `$`, `+`, `<`, `=`, `>`, `^`, the backquote,
`|` and `~`.

**Limits.** Symbols outside ASCII, such as a currency or an arrow sign, do not match. One
character for each use; repeat it with `..`.
