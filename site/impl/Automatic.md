---
source: src/attr.c
---
**What it is.** A plain symbol with the attribute `Protected`, from the table `builtin_attrs` in
`src/attr.c`. It has no value and no builtin function. There is no common mechanism behind it:
each option parser compares the setting with the interned name `SYM_Automatic` and then makes its
own choice.

**Examples.** `src/linalg/linsolve.c` selects the solver from the kind of matrix when `Method` is
`Automatic`. `src/nc_accuracy.c` turns an `Automatic` accuracy or precision goal into a number of digits
that depends on the working precision. The graphics code computes a plot range from the
sampled points. The defaults themselves are listed in `src/options_builtin.c`, which is what
`Options[f]` shows.
