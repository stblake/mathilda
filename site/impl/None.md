---
source: src/attr.c
---
**What it is.** A plain symbol with the attribute `Protected`, from the table `builtin_attrs` in
`src/attr.c`. It has no value; functions compare their arguments and option values with the
interned name `SYM_None`.

**Who reads it.** `src/list/take_drop.c` takes or drops nothing at a level given as `None`. The quiet
frames in `src/message.c` treat it as an empty set of messages. In
`src/graphics/plot_common.c` it switches off legends, fillings and scaling functions. In
`src/numerical_calculus/nint_options.c` it turns off the handler for singular endpoints. The
option table in `src/options_builtin.c` uses it as the default of the monitor options and of most
graphics decorations.
