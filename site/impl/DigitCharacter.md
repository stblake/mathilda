---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that
`StringCases`, `StringMatchQ`, `StringReplace`, `StringSplit` and the other string functions
share. It writes the class `[[:digit:]]`. Patterns are compiled for Unicode character
properties, so the class means the property Nd, every decimal digit of every script.

**Related.** The predicate form `_?DigitQ` is translated to `[0-9]` instead, because `DigitQ`
accepts ASCII digits only. In an ordinary pattern, outside the string functions, the symbol
matches nothing but itself.
