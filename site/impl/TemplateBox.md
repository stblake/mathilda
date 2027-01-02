---
source: src/linear_boxes.c
---
**What it is.** A box head with the attribute `Protected`; evaluating it does nothing.

**Writing.** `named_template` in `src/boxes.c` has a table that connects tags with functions and numbers of arguments, and produces these boxes for functions such as
`Binomial` or `Conjugate`. `Row`, limits, inactive sums and integrals, quantities and domain names have cases of their own.

**Reading.** `read_box` in `src/linear_boxes.c` recognises the builtin tags. Any other tag goes to `read_user_template`. If there is an `InterpretationFunction`, the
boxes are substituted for its slots by `box_fill_slots` and the result is read. Otherwise the tag, if it is a valid name, becomes the head of a call. If
neither is possible, the box itself is returned.

**Display.** The LaTeX writer in `src/print_latex.c` expands `DisplayFunction` by the same substitution.

**Limits.** Slots are replaced structurally; code in the functions is never run.
