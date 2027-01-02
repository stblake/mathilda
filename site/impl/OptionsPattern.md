---
source: src/match.c
---
**What it is.** `OptionsPattern` is a pattern object without a C handler. It matches any number of neighbouring arguments that are options.

**What reads it.** `mai_options_seq` in `match.c` counts how many arguments, starting from the current one, are rules, delayed rules or lists of them. It tries to take them all first and then fewer, down to none, until the rest of the pattern matches. The matched options are stored in the bindings together with the source of the defaults: the head of the call, or the argument of `OptionsPattern`.

When a rule is applied, each `OptionValue[name]` on its right-hand side, or in a condition, is completed with this information (`optionvalue_inject_context`). It then looks for the name among the matched options and after that among the defaults. Names are compared as strings, so the option `Size` and `"Size"` are the same.

**Limits.** `OptionValue` works only where the right-hand side of the rule contains it; a function called from there has to be given the options. Attributes: `Protected`.
