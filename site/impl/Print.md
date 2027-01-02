---
source: src/print.c
---
**Algorithm.** `builtin_print` writes each evaluated argument with `print_standard`, adds a newline, flushes the output and returns
`Null`. While it runs, `g_print_output_form` is set, which makes the printer write strings without quotes. It also switches `Format`
definitions off (`g_apply_formats`), so the expression itself is shown.

**Output.** The text goes to standard output. Flushing after every call means that lines appear at once even when the output is a
pipe, and are not lost if the process is stopped. An interactive session routes the text past its status line.

**Related functions.** `Echo` and `EchoTiming` call the same code through `echo_print_line`.

**Complexity / limits.** Proportional to the size of the text. Any number of arguments is accepted, including none. Attribute: `Protected`.
