---
source: src/strings/stringtemplate.c
---
**Algorithm.** `builtin_textstring` calls `st_text`. A string is copied as it is. Anything else is
printed into memory by `expr_to_string`, the standard one-line printer that also prints results at
the prompt. Strings inside a larger expression are therefore written with quotes, which is the
difference from `ToString`, whose default is `OutputForm`. Machine reals are shown with the
digits the printer shows, not with all of their digits.

`StringTemplate` uses the same `st_text` for its default `InsertionFunction`, without a call
through the evaluator.

**Data structures.** One string.

**Complexity / limits.** Linear in the size of the printed form. The argument is evaluated first, as
usual. With any other number of arguments the call stays unevaluated. Lists are not threaded
over: the result is one string for the whole list. `Protected`.
