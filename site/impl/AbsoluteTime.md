---
source: src/datetime.c
---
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
