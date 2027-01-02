---
source: src/boxes.c
---
**Algorithm.** `DisplayForm` has no function of its own; it is a symbol with the attribute `Protected`, and `DisplayForm[boxes]` stays unevaluated. Its
meaning is in the box builder. `function_box` in `src/boxes.c` handles a call with one argument: if the argument is a box expression
(`lb_is_box`), it is copied unchanged, otherwise it is laid out with `walk`. In both cases the result is wrapped in
`TagBox[..., DisplayForm]`.

**Other readers.** The LaTeX writer for notebooks, `src/print_latex.c`, renders the boxes directly. The box reader in `src/linear_boxes.c` removes the tag and
reads the contents, so the displayed formula can be used as input. The text printer does not treat the head specially.

**Complexity / limits.** Constant time for boxes, since they are shared and not copied. The boxes are not checked for correctness.
