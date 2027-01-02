---
source: src/strings/regex/string_pattern.c
---
**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as the anchor `\A`. This anchor holds at position 0 of the
subject only, whatever the line structure. `StringStartsQ` (`stringcontainsq.c`) is built on
it: the pattern is rewritten to `StartOfString ~~ p` and then searched for as in
`StringContainsQ`.

**Limits.** In a scan with many matches only the first can contain it, because the string
functions search one subject and do not cut it into pieces.
