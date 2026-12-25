# DateString

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DateString[]`**

gives the current local date and time as a string, "Mon 14 Dec 2026 00:58:50".

**`DateString[date]`**

formats date ({y, m, d, h, mi, s}, an absolute time or a date string).

**`DateString[elems] / DateString[date, elems]`**

use the element name or list of element names and literal strings elems: "DateTime", "Date", "Time", "ISODate", "ISODateTime", "Year", "Month", "MonthName", "Day", "DayName", "Hour", "Minute", "Second", ...

## Examples

_No verified examples yet for this function._

## Algorithm

datestring.c -- DateString: a date formatted as a string.

```text
  DateString[]                   now, as "Mon 14 Dec 2026 00:58:50"
  DateString[date]               date ({y, m, d, h, mi, s}, an absolute
                                 time, or a date string) in that format
  DateString[elems]              now, formatted by elems
  DateString[date, elems]        date formatted by elems
```

elems is one element name ("ISODate", "Time", "DayName", ...) or a list of

```text
element names and literal strings.  The date is first normalised by
```

DateList, so every input form DateList accepts is accepted here and out-of-range fields roll over identically (local time, no time zones).

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [DateList](../../time-and-date/DateList/)

- Source: [`src/datestring.c`](https://github.com/stblake/mathilda/blob/main/src/datestring.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
