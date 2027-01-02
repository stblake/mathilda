---
source: src/io/urlfetch.c
---
**What it is.** An ordinary, assignable variable. `urlfetch_init` gives it the value `True`.

**Who reads it.** Only `url_internet_allowed` in `src/io/urlfetch.c`. It evaluates the symbol
each time a URL is about to be fetched and compares the result with `True`. There is no copy
in a C variable, so `Block[{$AllowInternet = False}, ...]` and `Clear` take effect at once.
`url_fetch`, called by `import_url` for `Import`, asks it before starting a transfer.

**Saved value.** `$AllowInternet` is one of the five entries of the `SETTINGS` table in
`src/settings.c`, so `InitializationValue` can save it. `settings_load` assigns the saved
value at startup. When the settings file mentions the name but holds no valid value for it,
`settings_load` sets `False` and reports `InitializationValue::nointernet`.

**Limits.** External programs are not restricted.
