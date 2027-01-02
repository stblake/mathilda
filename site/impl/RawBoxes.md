---
source: src/boxes.c
---
**Algorithm.** `RawBoxes` has no function; it is a symbol with the attribute `Protected`. When `function_box` in `src/boxes.c` meets `RawBoxes[b]`, it returns
`b` itself as the layout of that part. No tag is added.

**Parentheses.** The caller, `walk`, adds parentheses around such a part if its parent needs them: a row inside a product or a power, and a fraction or
superscript as the base of a power. This is the only check that is made; the boxes themselves are not validated.

**Sorting.** In traditional notation, `visible_term` lets a sum sort the part by its visible token when that is a string.

**Other readers.** The LaTeX writer in `src/print_latex.c` renders the contained boxes. The text printer writes the head as it is.

**Complexity / limits.** Constant time, since the boxes are shared.
