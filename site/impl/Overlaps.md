---
source: src/strings/regex/regex_common.c
---
**What it is.** An option name: an inert, `Protected` symbol registered in
`src/strings/regex/regex_init.c`. `register_scan_options` there sets the defaults, `False` for
`StringCases` and `StringCount` and `True` for `StringPosition`.

**Who reads it.** `builtin_stringcases`, `builtin_stringcount` and `builtin_stringposition` read it
with `regex_match_opt`, which turns the value into one of three modes: `All` into
`REGEX_OV_ALL`, `False` into `REGEX_OV_FALSE`, and anything else into `REGEX_OV_TRUE`. The
shared scanner uses the mode to choose where to look next. For `All` the rules are compiled with
anchors, and each candidate substring is tested as a whole.

**Limits.** `StringReplace`, `StringSplit` and the predicates do not take the option, because
overlapping matches have no meaning for them.
