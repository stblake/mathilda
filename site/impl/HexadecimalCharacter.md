---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as the class `[[:xdigit:]]`, which stands for the
hexadecimal digits in both cases. `StringCases`, `StringMatchQ`, `StringReplace` and the others
see it only through this translation.

**Limits.** One character for each use; repeat it with `..` or `Repeated`. Both cases are
always accepted, so `IgnoreCase` makes no difference. For lower case only write
`CharacterRange["0", "9"] | CharacterRange["a", "f"]`.
