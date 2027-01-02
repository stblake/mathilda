---
source:
  - src/boxes.c
  - src/print.c
---
**Algorithm.** `builtin_makeboxes` (`print.c`) calls `boxes_make`, which runs `layout` in `boxes.c`. `layout` splits off a trailing `KeepExpression` rule, or else reads the default from `Options[MakeBoxes]`, and checks that the form is `StandardForm` or `TraditionalForm`. The held expression is then laid out by the recursive function `walk`. At every node it tries, in this order:

1. `user_boxes`: a `MakeBoxes` rule in the `FormatValues` of the head (`print_box_rule`), then a `Format` rule, then a DownValue of `MakeBoxes` itself;
2. a rule declared with `Notation`;
3. the built-in layout: `function_box` for a call, `atom` for a leaf.

The parent's operator and precedence are passed down, and decide where parentheses go.

**Data structures.** The boxes are ordinary expressions. With `KeepExpression -> True`, `with_original` puts them in `TagBox[InterpretationBox[boxes, input, AutoDelete -> True], tag]`, where the tag holds a SHA-256 fingerprint of the boxes, the input and the form. `MakeExpression` uses the stored input only if the fingerprint still fits.

**Complexity / limits.** Linear in the size of the expression, plus the matching of user rules. A chain of `Format` rewrites is cut off at a fixed depth with `Format::forml`. An object without a stable representation cannot be kept and gives `MakeBoxes::boxfmt`. Attribute: `HoldAllComplete`.
