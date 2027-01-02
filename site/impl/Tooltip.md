---
source: src/boxes.c
---
**What it is.** `Tooltip` is an inert head with the attribute `Protected`, set in the attribute table of
`src/attr.c`. Its description is in `src/info_symbols.c`. It has no evaluation rule.

**Who reads it.** `tooltip_boxes` in `src/boxes.c` formats it: the expression and the label become a
`TooltipBox` inside a `TagBox`, and a string label gets the option `TooltipStyle -> "TextStyling"`. With
one argument the label is the expression again. Arguments after the second must be rules, which are
copied into the box. `src/linear_boxes.c` turns such a box back into a `Tooltip` expression when boxes
are read as input. The graphics renderers do not look at it.
