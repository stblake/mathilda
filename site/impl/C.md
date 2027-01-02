---
source: src/core.c
---
**What it is.** `C` is a symbol without an evaluation rule. `core_init` in `src/core.c` gives it its usage text and the attributes `NHoldAll` and `Protected`. Because of `NHoldAll`, `N` leaves the index alone: `N[C[1]]` is `C[1]` and not `C[1.]`, so a later replacement of `C[1]` still works.

**Who uses it.** `DSolve` and `RSolve` use it for constants and arbitrary functions, `Solve` for the integer parameter of a periodic solution (`src/solve/solveinv.h`), and `Reduce` for integer parameters (`src/solve/reduce_int.c`). It is the default of the option `GeneratedParameters`. `Reduce` works with `C` throughout and renames the head at the end when the option asks for another one; `reduce_opts.c` holds the default.

**Printing.** `TeXForm` writes `C[1]` as the subscripted letter `c_1`; this is done in `src/print.c`.
