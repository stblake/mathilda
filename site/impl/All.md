---
source: src/attr.c
---
**What it is.** A plain symbol with the attribute `Protected`, which it gets from the table
`builtin_attrs` in `src/attr.c`. It has no value and no function; each function that accepts it
compares its argument with the interned name `SYM_All`.

**Who reads it.** `src/part.c` treats it as the span of all elements, both when taking parts and when
assigning to them. `src/list/take_drop.c` does the same for `Take` and `Drop`, and
`src/list/subsets.c` for the sizes of subsets. The functions with level specifications
(`src/funcprog.c`) read it as the levels from 0 to infinity. `src/strings/stringsplit.c` checks it
as the third argument, `spec_covers` in `src/message.c` for `Quiet`, and the graphics
code as an option value. Where a function does not expect it, `All` is just an
unknown symbol.
