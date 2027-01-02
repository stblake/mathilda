---
source: src/datestring.c
---
**Algorithm.** `builtin_datestring` first decides which argument is the format. With one argument,
`ds_is_format` tests for the name of an element or a nonempty list of strings; anything else is a
date. `ds_date` evaluates `DateList[date]`, or `DateList[]` for the present time, so every form of
date that `DateList` reads is accepted, and fields out of range carry over in the same way. If the
result is not a list of six numbers the call stays unevaluated.

`ds_element` appends one element after the other to a buffer. Each name is compared with the known
ones and written with its own format; a string that is not a known name is appended as it is.
The day of the week comes from `ds_weekday`, a closed formula for the Gregorian calendar
(Sakamoto's method).

**Data structures.** A small structure `DsDate` with the six fields, tables of English names for months
and days, and a growing buffer.

**Complexity / limits.** Linear in the number of elements. Fractional seconds are cut off and
appear only in `"Millisecond"`. More than two arguments give `DateString::argt`. No time zones and no
other languages. `Protected`.
