---
source: src/strings/stringlength.c
---
**Algorithm.** `builtin_stringlength` passes the text, held as UTF-8, to `u8_length`
(`src/strings/utf8.c`), which counts code points. The loop loads eight bytes at a time and tests
the top bit of each with one mask. A block without such a bit is ASCII, and eight characters are
counted at once. At any other byte `u8_char_len` works out how many bytes belong to the
character, two to four for a valid sequence. A byte that starts no valid sequence counts as one
character, so the function gives an answer for damaged text as well.

**Data structures.** None; the string is read in place.

**Complexity / limits.** Linear in the number of bytes, since the length is not stored with the
string. The result is a machine integer. An argument that is not a string gives
`StringLength::string`, and the call stays unevaluated. Attributes `Listable` and `Protected`; the
evaluator threads it over lists before the function is called.
