---
source: src/print.c
---
**Algorithm.** `FullForm[expr]` stays as it is during evaluation: `builtin_fullform` always declines. Its argument is evaluated
like that of any function. The printer `print_standard` in `src/print.c` recognises the head and calls
`expr_print_fullform`, which writes `head[arg, ...]` recursively for every node, without operators,
precedence or display rules. Rational and complex numbers are written with their heads, and strings with
quotes. `expr_to_string_fullform` produces the same text for `ToString[expr, FullForm]` and for the C code.

**Data structures.** None; the text is written while the tree is walked.

**Complexity / limits.** Linear in the size of the expression. `Format` definitions are not used. The output of `FullForm` can be
read back as input. The wrapper remains part of the value if the result is stored, as in `y = FullForm[x]`. Attribute:
`Protected`.
