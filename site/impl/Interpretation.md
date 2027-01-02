---
source: src/boxes.c
---
**Algorithm.** `Interpretation` has no function; its attributes `HoldAll` and `Protected` keep both arguments as they are. The box builder gives it its meaning.
`function_box` recognises a call with at least two arguments, where any further ones must be option rules, and calls `interpretation_boxes`. That
function evaluates the display form if the request came from `ToBoxes`, lays it out, and returns `InterpretationBox[boxes, expr]` with the
unevaluated second argument.

**Reading.** `read_box` in `src/linear_boxes.c` answers an `InterpretationBox` with the stored expression and ignores the visible boxes.

**Other readers.** The LaTeX writer for notebooks renders the first argument only. Sums in traditional notation sort the term by its visible form. The text printer has
no special case.

**Complexity / limits.** That of laying out the display form; the value is shared, not copied.
