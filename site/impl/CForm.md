---
source:
  - src/core.c
  - src/print.c
  - src/print_fortran.c
---
**Algorithm.** `CForm` is registered with the no-op wrapper `builtin_texform`, so `CForm[e]` stays as written. When it is printed, `print_standard` (`src/print.c`) calls `fortran_form_string(arg, FORM_LANG_C, 0)` (`src/print_fortran.c`). That works in two stages. `build` turns the `Expr` into a layout tree of tokens and rows, applying the C conventions: `Power(b,e)`, `Complex(re,im)`, C relational and logical operators, `%` for `Mod`, `a[i]` for `Part`, and rational and real formatting rules. `Format[..., CForm]` display rules are applied through `print_form_format_rewrite`. Then `layout` emits the tree flat, or line-broken when a page width is given (from `ToString[..., PageWidth -> n]` or a stream's `FormatType`).

**Data structures.** An `FNode` layout tree: tokens that are never split, and rows whose nesting depth sets the continuation indent. The text is collected in an `SBuf`.

**Complexity / limits.** Linear in the expression size, and in the output length for layout. Line breaks are chosen greedily, so the break points at narrow widths can differ from an optimal layout. Heads with no C counterpart print as plain `head(args)` calls.
