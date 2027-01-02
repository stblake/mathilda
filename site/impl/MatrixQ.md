---
source: src/list/listpredicates.c
---
**Algorithm.** `builtin_matrixq` chooses by the storage of its argument.

- A list of lists: every row must be a list with as many elements as the first row. Without a
  test no entry may be a list; with a test, `test[entry]` is evaluated and must be `True`. The
  walk goes row by row and stops at the first failure. An empty outer list gives `False`.
- A packed list or an `NDArray`: the rank must be 2. This is read from the array header; a test
  is applied to each element.
- A `SparseArray`: the rank must be 2, and `sp_elements_pass` applies a test.
- Lists and `LinkedList` objects may be mixed as rows; they are read element by element.

**Complexity / limits.** Constant time for packed and numeric arrays without a test, otherwise
proportional to the number of entries. One or two arguments are accepted. Attribute:
`Protected`.
