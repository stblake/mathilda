---
source:
  - src/core.c
  - src/print.c
  - src/print_fortran.c
---
**Algorithm.** An inert wrapper (`builtin_texform`). `print_standard` renders it through `fortran_form_string(arg, FORM_LANG_FORTRAN, width)` (`src/print_fortran.c`). `build` produces a layout tree with the Fortran conventions: `**` powers, `(re,im)` complex constants, dotted operators (`.eq.`, `.and.`, …), `Sqrt(x)` for square roots, rational coefficients over a real denominator (`a/100.`), and shortest round-trip reals (`1.e6`). `Format[..., FortranForm]` rules are applied through `print_form_format_rewrite`. `layout` prints flat text, or, when a page width is set, fixed-form Fortran: an 8-space first-line prefix and `     -` continuation lines, breaking sums after `+`/`-` and argument lists after `,`.

**Data structures.** The `FNode` token/row layout tree shared with `CForm`, and an `SBuf` output buffer.

**Complexity / limits.** Linear time. Breaking is greedy, and an atom too long for the line is split with `\`. Other heads print as `head(args)` (`List(1,2)`), which is not compilable Fortran unless you define the matching functions.
