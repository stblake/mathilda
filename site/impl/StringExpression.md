---
source: src/strings/regex/string_pattern.c
---
**Algorithm.** The evaluator flattens nested calls, as the head is `Flat`. `builtin_stringexpression`
(`src/strings/regex/regex_init.c`) then joins each run of neighbouring literal strings into one, and
returns a plain string when nothing else is left. With no neighbouring strings the expression is
left alone.

As a pattern it is read by `sp_emit`, which translates the whole string pattern to PCRE2
source. Each argument is translated by itself, put in a group, and the groups are written one
after the other. The first use of a pattern name opens a capture group, and a later use of the
same name becomes a reference back to it. `Condition` and `PatternTest` become callouts, at
which the matching engine stops and Mathilda evaluates the test.

`StringReplace` also returns this head when a replacement is not a string (`stringreplace.c`).

**Data structures.** A growing buffer for the source and a table from group numbers to names.

**Complexity / limits.** Translation is linear in the size of the pattern, and compiled patterns are
cached. An argument that is no string pattern makes the calling function report it or stay
unevaluated. Attributes `Flat`, `OneIdentity`, `Protected`.
