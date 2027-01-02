---
source: src/strings/stringtemplate.c
---
**Algorithm.** `builtin_printableasciiq` walks the bytes of the string and stops at the first one
below 32 or above 126, which gives `False`. If none is found the answer is `True`. Strings are held
as UTF-8, where every byte of a character outside ASCII is 128 or more, so testing bytes is the
same as testing characters.

**Data structures.** None; the string is read in place and nothing is copied.

**Complexity / limits.** Linear in the length of the string, with an early exit. As a predicate
it always answers: an argument that is not a string, or a wrong number of arguments, gives
`False` rather than an unevaluated call. Attributes `Listable` and `Protected`, so the evaluator
threads it over a list before the function is called, and the result is a list of truth values.
