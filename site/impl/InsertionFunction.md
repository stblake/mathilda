---
source: src/strings/stringtemplate.c
---
**What it is.** An option name: an inert, `Protected` symbol. The default `TextString` is put in by
`st_make` when a template string is parsed, and is then visible in the `TemplateObject`.

**Who reads it.** `st_fill` looks for the option in the template and passes it to `st_insert` with
each value. For `TextString` the text is made directly, without a call through the evaluator. For
any other function `f`, `f[value]` is built and evaluated. Without the option the value is used as it
is.

**Limits.** A slot that has no value gives an empty string, and the function is not called for it.
The value of a `TemplateExpression` is evaluated before the function sees it.
