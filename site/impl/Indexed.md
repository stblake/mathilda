---
source: src/indexed.c
---
**Algorithm.** `builtin_indexed` turns a single index into a list of one, and then walks along the indices. While the current value is a list and the next index is an integer, `indexed_part` replaces the value by that element; negative integers count from the end. The walk ends in one of three ways:

- all indices are used: the element reached is the result;
- the value is no longer a list, or the next index is a symbol: the result is `Indexed[value, {remaining indices}]`;
- an index does not exist: at the first step a message is given and the call stays as it is; at a later step the remaining indices are kept, and the message comes from evaluating that shorter object.

An empty list of indices gives the expression itself.

**Data structures.** Ordinary expressions. A packed list is read directly from its buffer by `ndarray_part`, without being unpacked.

**Complexity / limits.** One step for each index; the elements that are not selected are not copied. Calculus and equation solving need no special support, since an unevaluated `Indexed[x, {1}]` is treated there like any other atom-like variable. Attributes: `NHoldRest`, which keeps `N` away from the indices, and `Protected`.
