---
source: src/list/listpredicates.c
---
**Algorithm.** `builtin_vectorq` chooses by the storage of its argument.

- A list: without a test, each element is checked not to be a list. With a test, `test[elem]`
  is evaluated for each element and must be `True`. The loop stops at the first failure.
- A packed list or an `NDArray`: without a test, the answer is whether the rank is 1, read from
  the array header. With a test, the elements are converted and tested one at a time.
- A `SparseArray`: the rank must be 1, and a test is applied by `sp_elements_pass`.
- A `LinkedList`: a snapshot is taken first, so a test that changes the list is harmless.

Anything else gives `False`.

**Complexity / limits.** Constant time for packed and numeric arrays without a test, otherwise
linear in the length. One or two arguments are accepted; other counts stay unevaluated.
Attribute: `Protected`.
