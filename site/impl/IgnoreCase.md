---
source: src/strings/regex/regex_common.c
---
**What it is.** An option name: an inert, `Protected` symbol registered in
`src/strings/regex/regex_init.c`, where each string function also gets its default
`IgnoreCase -> False`.

**Who reads it.** Each string function reads first its registered options and then the rules at
the end of the call, both with `regex_match_opt`. The value `True` sets a flag; any other value
clears it. The flag is passed to the function that compiles the pattern as `REGEX_CASELESS`, and
PCRE2 then compares letters without regard to case by the Unicode case tables. The flag is part
of the key of the compiled-pattern cache.

`builtin_names` in `src/names.c` and `FileNames` in `src/files.c` read the option for themselves.

**Limits.** Folding is one character to one character: a German sharp s does not match `ss`.
