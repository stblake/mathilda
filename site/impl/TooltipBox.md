---
source: src/boxes.c
---
**What it is.** A box head with the attribute `Protected`; evaluating it does nothing.

**Writing.** `tooltip_boxes` in `src/boxes.c` builds the box for `Tooltip[expr, label, opts]`. The expression and the label are laid out, and the box is wrapped in a `TagBox` whose tag is a
function with the head `Annotation` that keeps the original label. `Tooltip[expr]` uses the expression as its own label. A label that is a
string adds the option `TooltipStyle`.

**Reading.** `read_tooltip` in `src/linear_boxes.c` reads the content and the label and returns `Tooltip[expr, label]`, or `Tooltip[expr]` if the two boxes are equal. Options are
kept. Arguments after the second that are not rules make the box unreadable.

**Display.** The LaTeX writer renders the content and ignores the label.
