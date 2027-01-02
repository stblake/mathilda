---
source: src/boxes.c
---
**Algorithm.** `builtin_makeexpression` checks the form, switches on user notation with `notation_set_reading` and calls `lb_read_boxes_checked` in
`src/linear_boxes.c`. The reader `read_box` has a case for each kind of box. Rows are parsed with the operator table of the text parser, so
precedence and grouping are the same as for typed input. Fractions, scripts and roots become `Times`, `Power`, `Sqrt` and so on. An
`InterpretationBox` gives its stored expression, and a `TemplateBox` is read through its tag. Strings go to the text parser.

The result is wrapped in `HoldComplete`. If a part cannot be read, the function returns an `ErrorBox` with the boxes, in which the offending part is
marked with its own `ErrorBox`.

**Limits.** Functions supplied inside boxes are never called; only the substitution of slots in a template is done. Only the two forms named above are
accepted. Attribute: `Listable`.

**Complexity.** About linear in the size of the boxes.
