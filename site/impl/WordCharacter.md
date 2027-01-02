---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `[[:alnum:]]`. Patterns are compiled for Unicode
character properties, so the class covers the properties L (letters) and N (numbers) of every
script.

**Limits.** It is not the class `\w` of regular expressions, which also contains the
underscore. `WordBoundary` is translated to `\b`, which is defined by `\w`, so the two
differ on `_`. To get `\w` itself write `RegularExpression["\\w"]`.
