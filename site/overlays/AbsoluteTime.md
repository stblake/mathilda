### Worked examples

```mathematica
In[1]:= AbsoluteTime[{2026, 1, 1}]  (* seconds from the start of 1900 to the start of 2026 *)
In[2]:= AbsoluteTime[{1900}]  (* the origin; missing fields mean January, the 1st, midnight *)
In[3]:= AbsoluteTime[{2024, 7, 4, 15, 30, 0}]  (* year, month, day, hour, minute, second *)
In[4]:= AbsoluteTime["15 March 2024"]  (* a date written as text *)
In[5]:= AbsoluteTime[{"03/04/2024", {"Month", "Day", "Year"}}] === AbsoluteTime[{2024, 3, 4}]  (* state the order of the parts when the text is ambiguous *)
In[6]:= (AbsoluteTime[{2024, 12, 25}] - AbsoluteTime[{2024, 7, 4}])/86400  (* the number of days between two dates *)
In[7]:= AbsoluteTime[{2024, 2, 30}] === AbsoluteTime[{2024, 3, 1}]  (* fields that are too large carry over *)
In[8]:= DateList[AbsoluteTime[{2024, 1, 31}] + 30*86400]  (* the date thirty days later *)
In[9]:= AbsoluteTime[{1899, 12, 31}]  (* negative before 1900 *)
In[10]:= AbsoluteTime[{2000, 1, 1}] - UnixTime[{2000, 1, 1}]  (* the fixed distance to Unix time, 70 years in seconds *)
In[11]:= {Head[AbsoluteTime[]], AbsoluteTime[] > AbsoluteTime[{2026, 1, 1}]}  (* without an argument: now, as a real number *)
In[12]:= Sort[{"5 May 2021", "1 June 2019", "9 Jan 2020"}, AbsoluteTime[#1] < AbsoluteTime[#2] &]  (* sort dates given as text *)
```

### Notes

`AbsoluteTime` counts seconds from midnight on January 1, 1900. `AbsoluteTime[]` reads the clock in
local time, with fractions of a second. There are no corrections for time zones, daylight
saving time or leap seconds: every day has 86400 seconds.

- With whole numbers the result is an exact integer; with a fractional part it is a real.
- Day, hour, minute and second may be fractional. Year and month must be whole.
- A number as the argument is already an absolute time and is returned unchanged.

`DateList` and `DateString` turn an absolute time back into a date. To measure how long a
computation takes use `AbsoluteTiming`.
