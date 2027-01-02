---
source: src/strings/stringtemplate.c
---
**What it is.** An option name: an inert, `Protected` symbol. `Options[StringTemplate]` is empty; the
default `StringJoin` is put in by `st_make` when a template string is parsed, and is then visible in
the `TemplateObject`.

**Who reads it.** `st_fill`, the function that fills a template. It builds the list of pieces and
looks for the option in the template. When the value is `StringJoin` and all pieces are strings,
they are joined directly. Otherwise `f[{piece, ...}]` is built and evaluated, and its value is the
result. Without the option the list is the result.

**Limits.** The function gets one argument, the list, and not the pieces as separate arguments.
