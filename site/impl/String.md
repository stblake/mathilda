---
source: src/core.c
---
**What it is.** An inert, `Protected` symbol with two uses. It has no builtin.

**As a head.** A string is a leaf of type `EXPR_STRING` with its text in UTF-8, not a function
expression with the head `String`. `Head` reports the symbol for such a leaf. The pattern matcher
compares the head of a blank directly with the type of the leaf (`src/match.c`), so `_String` does
not need to build anything.

**As a read type.** `type_from_symbol` in `src/io/read.c` maps the symbol to `RT_STRING`, which
reads from the present position to the next newline. `Read` returns one such line and
`ReadList` all of them. Unlike `Record`, the type ignores the option `RecordSeparators`.

**Limits.** The symbol computes nothing. `String[...]` with arguments stays as it is and is not a
string.
