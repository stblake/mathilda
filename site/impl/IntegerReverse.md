---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_integerreverse` takes digits off the low end of `|n|` and appends them to a running result: `r = r b + (m mod b)`, `m = floor(m/b)`. No list of digits is made. Without a length, a 64-bit `n` runs this loop in machine integers in `ndint_integer_reverse_i64` (`src/ndinteger.c`), which gives up if the reversed number overflows. All other cases use the same loop in GMP integers.

With a length `len` the loop stops after `len` digits, so higher digits are ignored. If `n` has fewer digits, the result is multiplied by `b` for each missing one, because the zeros that pad `n` on the left stand at the right after reversal. The sign is put back at the end.

**Data structures.** Two integers, the remaining part of `n` and the result. The 64-bit helper also serves packed arrays and `Compile[]`, for the forms with one and two arguments.

**Complexity / limits.** One division and one multiplication per digit. In the GMP path each costs time in proportion to the length of the number, so the total is quadratic in the number of digits. A base below 2, a negative length or a non-integer argument leaves the call unevaluated; a wrong number of arguments gives `IntegerReverse::argb`. Attributes: `Listable`, `Protected`.
