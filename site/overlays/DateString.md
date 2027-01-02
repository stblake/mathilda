### Worked examples

```mathematica
In[1]:= DateString[{2024, 7, 4, 15, 5, 9}]  (* the default form: day, date and time *)
In[2]:= DateString[{2024, 7, 4, 15, 5, 9}, "ISODateTime"]  (* one named element *)
In[3]:= DateString[{2024, 7, 4}, {"DayName", ", ", "MonthName", " ", "DayShort", ", ", "Year"}]  (* elements and literal text in a list *)
In[4]:= DateString[{2024, 7, 4, 15, 5, 9}, {"Hour12Short", ":", "Minute", " ", "AMPM"}]  (* a 12-hour clock *)
In[5]:= DateString["15 March 2024", "ISODate"]  (* a date given as text, in another form *)
In[6]:= DateString[AbsoluteTime[{2024, 1, 31}] + 30*86400, "Date"]  (* an absolute time: thirty days after January 31 *)
In[7]:= DateString[{2024, 1, 60}, "ISODate"]  (* fields that are too large carry over: day 60 of the year *)
In[8]:= DateString[{2024, #, 13}, "DayName"] & /@ Range[12] // Tally  (* weekdays of the 13th in 2024 *)
In[9]:= {DateString[{2024, 8, 1}, "Quarter"], DateString[{2024, 8, 1}, "YearShort"]}
In[10]:= DateList[DateString[{2024, 3, 5, 6, 7, 8}]]  (* DateList reads the default form back *)
In[11]:= {StringQ[DateString[]], StringLength[DateString["ISODate"]]}  (* without a date: now *)
In[12]:= StringTemplate["report-`1`.txt"][DateString[{2024, 7, 4}, {"Year", "Month", "Day"}]]  (* a file name that sorts by date *)
```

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
