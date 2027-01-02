# AbsoluteTime

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbsoluteTime[]`**

gives the total number of seconds since the beginning of January 1, 1900, in your time zone.

**`AbsoluteTime[date]`**

gives the absolute time specification corresponding to the given date specification.

**`AbsoluteTime[]`**

uses whatever date and time have been set on your computer system. It

<details>
<summary>Notes</summary>

The supported date specifications are:

```text
{y, m, d, h, m, s}    DateList specification
time            AbsoluteTime specification (a number, returned unchanged)
```

DateList entries may be elided from the right: {y}, {y, m}, {y, m, d}, etc. fill the missing fields with {\_, 1, 1, 0, 0, 0}. Day, hour, minute, and second values may be noninteger; the year and month must be integers. Date lists are converted to standard normalized form, so e.g. AbsoluteTime\[{2022, 2, 31}\] = AbsoluteTime\[{2022, 3, 3}\]. performs no corrections for time zones, daylight saving time, or leap seconds.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Seconds from the start of 1900 to the start of 2026

```mathematica
In[1]:= AbsoluteTime[{2026, 1, 1}]
Out[1]= 3976214400
```

The origin; missing fields mean January, the 1st, midnight

```mathematica
In[2]:= AbsoluteTime[{1900}]
Out[2]= 0
```

Year, month, day, hour, minute, second

```mathematica
In[3]:= AbsoluteTime[{2024, 7, 4, 15, 30, 0}]
Out[3]= 3929095800
```

A date written as text

```mathematica
In[4]:= AbsoluteTime["15 March 2024"]
Out[4]= 3919449600
```

State the order of the parts when the text is ambiguous

```mathematica
In[5]:= AbsoluteTime[{"03/04/2024", {"Month", "Day", "Year"}}] === AbsoluteTime[{2024, 3, 4}]
Out[5]= True
```

The number of days between two dates

```mathematica
In[6]:= (AbsoluteTime[{2024, 12, 25}] - AbsoluteTime[{2024, 7, 4}])/86400
Out[6]= 174
```

Fields that are too large carry over

```mathematica
In[7]:= AbsoluteTime[{2024, 2, 30}] === AbsoluteTime[{2024, 3, 1}]
Out[7]= True
```

The date thirty days later

```mathematica
In[8]:= DateList[AbsoluteTime[{2024, 1, 31}] + 30*86400]
Out[8]= {2024, 3, 1, 0, 0, 0.0}
```

Negative before 1900

```mathematica
In[9]:= AbsoluteTime[{1899, 12, 31}]
Out[9]= -86400
```

The fixed distance to Unix time, 70 years in seconds

```mathematica
In[10]:= AbsoluteTime[{2000, 1, 1}] - UnixTime[{2000, 1, 1}]
Out[10]= 2208988800
```

Without an argument: now, as a real number

```mathematica
In[11]:= {Head[AbsoluteTime[]], AbsoluteTime[] > AbsoluteTime[{2026, 1, 1}]}
Out[11]= {Real, True}
```

Sort dates given as text

```mathematica
In[12]:= Sort[{"5 May 2021", "1 June 2019", "9 Jan 2020"}, AbsoluteTime[#1] < AbsoluteTime[#2] &]
Out[12]= {"1 June 2019", "9 Jan 2020", "5 May 2021"}
```

## Options & behaviour

Accepts date strings and `{"string", {elements}}` specs (the DateList parsers), and
exact rational times and fields.

- **Any year.** An all-integer specification past the machine range (a BigInt
  field, or a total beyond `2^52` seconds) is converted exactly, in GMP, by
  the same proleptic Gregorian formulas: `AbsoluteTime[{10^30}]` is
  `31556951999999999999999999940041769600`, `DateList[{10^20}]` is
  `{100000000000000000000, 1, 1, 0, 0, 0.}`, `DateList[10^30]` a normalised
  date with a BigInt year, and `UnixTime[{10^20}]` the exact
  `3155695199999999937832780800`. (The year field used to be cast to int64,
  which gave garbage.) A fractional field beside such a year has no machine
  reading and leaves the call unevaluated.

## Implementation notes

**Algorithm.** `builtin_absolute_time` has one branch for each kind of argument. Without an argument it
reads the wall clock (`mth_wall_seconds`), splits the whole seconds into local calendar fields with
`localtime`, turns these into seconds and adds the fraction back. A list of one to six numbers is
filled up with `{y, 1, 1, 0, 0, 0}` and converted by `datelist_parts_to_abstime`. A string, or a
string with a list of element names, is read by the parsers of `DateList`, and the date list is
converted. A number is returned as it is.

The number of days comes from `days_since_1900`, which brings a month outside 1 to 12 into range
and uses a Julian day number formula for the Gregorian calendar.

**Data structures.** Six doubles for the fields. A list of whole numbers whose total is too large for
a double is added up with GMP instead (`dt_spec_total_z`), so the integer stays exact.

**Complexity / limits.** Constant time. The Gregorian calendar is used for all dates, also those before
it was introduced. A fractional year or month, or a field that is not a number, leaves the call
unevaluated. `Protected`.

- `Protected`.
- Year and month must be integer-valued; day, hour, minute, and second may be noninteger.
- Out-of-range date components are converted to standard normalized form, e.g. `AbsoluteTime[{2022, 2, 31}] == AbsoluteTime[{2022, 3, 3}] == 3855254400`.
- Performs no corrections for time zones, daylight saving time, or leap seconds.
- Returns an integer when every component is integer-valued and the total is exact; otherwise returns a real.

**Attributes:** `Protected`.

## References

**See also:** [List](../../lists-and-iteration/List/), [DateList](../../time-and-date/DateList/), [Protected](../../expression-information/Protected/)

- Source: [`src/datetime.c`](https://github.com/stblake/mathilda/blob/main/src/datetime.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_time_and_date.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_time_and_date.c)
- Tests: [`tests/test_datetime.c`](https://github.com/stblake/mathilda/blob/main/tests/test_datetime.c)
- Tests: [`tests/test_dsolve_m84_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dsolve_m84_stress.c)

## Notes & additional examples

### Notes

`AbsoluteTime` counts seconds from midnight on January 1, 1900. `AbsoluteTime[]` reads the clock in
local time, with fractions of a second. There are no corrections for time zones, daylight
saving time or leap seconds: every day has 86400 seconds.

- With whole numbers the result is an exact integer; with a fractional part it is a real.
- Day, hour, minute and second may be fractional. Year and month must be whole.
- A number as the argument is already an absolute time and is returned unchanged.

`DateList` and `DateString` turn an absolute time back into a date. To measure how long a
computation takes use `AbsoluteTiming`.
