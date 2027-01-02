---
source: src/linear_boxes.c
---
**What it is.** A box head. The table in `src/attr.c` gives it the attributes `HoldAllComplete` and `Protected`, so the stored expression is never evaluated by accident.

**Reading.** `read_box` in `src/linear_boxes.c` returns a copy of the second argument and ignores the first. If the stored expression is wrapped in a display head such as
`MatrixForm`, `NumberForm`, `PaddedForm` or `DisplayForm`, the wrapper is removed, so that output can be used in calculations.

**Writing.** `src/boxes.c` creates these boxes for `Interpretation`, for formatted numbers (`number_box`), for some matrix layouts, and for the option
`KeepExpression` of `ToBoxes` and `MakeBoxes`. In the last case a surrounding tag holds a fingerprint, and the stored
expression counts only while the visible boxes are unchanged.

**Display.** The LaTeX writer renders the first argument.
