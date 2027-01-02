---
source: src/settings.c
---
**Algorithm.** `builtin_initializationvalue` looks the name up in the static `SETTINGS` table
(`target_setting`), reads the settings file and returns the saved value, or
`Missing["Nonexistent", name]`. A name outside the table gives `InitializationValue::nosave`
and `$Failed`. Assignment and `=.` do not go through the builtin: `Set` in `src/eval.c` and
`Unset` in `src/core.c` recognise the left-hand side and call `settings_assign` and
`settings_unset`. `settings_assign` checks the value against the kind of the setting
(Boolean, recursion limit, precision) and reports `InitializationValue::badval` when it does
not fit.

`store` reads the whole file, changes one entry and writes all of them back. `write_settings`
writes a temporary file and renames it over the old one, so a failed write loses nothing.
`read_settings` parses one statement at a time without evaluating any. After a syntax error
it goes on at the next line, so one damaged statement does not hide the others.

At startup `settings_load` turns each saved value into an ordinary assignment. An entry whose
environment variable is set is skipped.

**Data structures.** `Saved`, one expression pointer for each of the five settings.

**Complexity / limits.** Each call reads the file again. `HoldFirst`, `Protected`; the hold
keeps `$RecursionLimit` from being replaced by its number.
