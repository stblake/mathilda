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

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

The default form: day, date and time

```mathematica
In[1]:= DateString[{2024, 7, 4, 15, 5, 9}]
Out[1]= "Thu 04 Jul 2024 15:05:09"
```

One named element

```mathematica
In[2]:= DateString[{2024, 7, 4, 15, 5, 9}, "ISODateTime"]
Out[2]= "2024-07-04T15:05:09"
```

Elements and literal text in a list

```mathematica
In[3]:= DateString[{2024, 7, 4}, {"DayName", ", ", "MonthName", " ", "DayShort", ", ", "Year"}]
Out[3]= "Thursday, July 4, 2024"
```

A 12-hour clock

```mathematica
In[4]:= DateString[{2024, 7, 4, 15, 5, 9}, {"Hour12Short", ":", "Minute", " ", "AMPM"}]
Out[4]= "3:05 PM"
```

A date given as text, in another form

```mathematica
In[5]:= DateString["15 March 2024", "ISODate"]
Out[5]= "2024-03-15"
```

An absolute time: thirty days after January 31

```mathematica
In[6]:= DateString[AbsoluteTime[{2024, 1, 31}] + 30*86400, "Date"]
Out[6]= "Friday 1 March 2024"
```

Fields that are too large carry over: day 60 of the year

```mathematica
In[7]:= DateString[{2024, 1, 60}, "ISODate"]
Out[7]= "2024-02-29"
```

Weekdays of the 13th in 2024

```mathematica
In[8]:= DateString[{2024, #, 13}, "DayName"] & /@ Range[12] // Tally
Out[8]= {{"Saturday", 3}, {"Tuesday", 2}, {"Wednesday", 2}, {"Monday", 1}, {"Thursday", 1}, {"Friday", 2}, {"Sunday", 1}}
```

```mathematica
In[9]:= {DateString[{2024, 8, 1}, "Quarter"], DateString[{2024, 8, 1}, "YearShort"]}
Out[9]= {"3", "24"}
```

DateList reads the default form back

```mathematica
In[10]:= DateList[DateString[{2024, 3, 5, 6, 7, 8}]]
Out[10]= {2024, 3, 5, 6, 7, 8.0}
```

Without a date: now

```mathematica
In[11]:= {StringQ[DateString[]], StringLength[DateString["ISODate"]]}
Out[11]= {True, 10}
```

A file name that sorts by date

```mathematica
In[12]:= StringTemplate["report-`1`.txt"][DateString[{2024, 7, 4}, {"Year", "Month", "Day"}]]
Out[12]= "report-20240704.txt"
```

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

**Attributes:** `Protected`.

## References

**See also:** [DateList](../../time-and-date/DateList/), [Protected](../../expression-information/Protected/)

- Source: [`src/datestring.c`](https://github.com/stblake/mathilda/blob/main/src/datestring.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`DateString[date, elements]` formats a date. The date is `{y, m, d, h, mi, s}` with trailing fields
left out if you like, a number of seconds as given by `AbsoluteTime`, or a string that `DateList`
can read. Without a date the present local time is used.

| Elements | Example for July 4, 2024, 15:05:09 |
|---|---|
| `"DateTime"` (default), `"DateTimeShort"` | `Thu 04 Jul 2024 15:05:09`, `Thu 4 Jul 2024 15:05:09` |
| `"Date"`, `"DateShort"` | `Thursday 4 July 2024`, `Thu 4 Jul 2024` |
| `"ISODate"`, `"ISODateTime"`, `"Time"` | `2024-07-04`, `2024-07-04T15:05:09`, `15:05:09` |
| `"Year"`, `"YearShort"`, `"Quarter"` | `2024`, `24`, `3` |
| `"Month"`, `"MonthShort"` | `07`, `7` |
| `"MonthName"`, `"MonthNameShort"`, `"MonthNameInitial"` | `July`, `Jul`, `J` |
| `"Day"`, `"DayShort"` | `04`, `4` |
| `"DayName"`, `"DayNameShort"`, `"DayNameInitial"` | `Thursday`, `Thu`, `T` |
| `"Hour"` or `"Hour24"`, `"HourShort"` | `15`, `15` |
| `"Hour12"`, `"Hour12Short"`, `"AMPM"`, `"AMPMLowerCase"` | `03`, `3`, `PM`, `pm` |
| `"Minute"`, `"MinuteShort"`, `"Second"`, `"SecondShort"`, `"Millisecond"` | `05`, `5`, `09`, `9`, `000` |

A string that is not the name of an element is copied as it stands, so a misspelled name appears
in the output. Names are in English. Seconds are cut, not rounded. Time zones are not handled.
