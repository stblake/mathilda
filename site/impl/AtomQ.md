---
source: src/core.c
---
**Algorithm.** `builtin_atomq` looks only at the type of its evaluated argument. Anything
that is not stored as a function node (integer, big integer, machine or MPFR real, symbol,
string) gives `True`. Three kinds of node need a rule of their own:

- A packed list is one node in memory but stands for a `List`, so it gives `False`. A
  visible `NDArray[...]` object is an atom.
- A well-formed association gives `True` (`assoc_is_wellformed`).
- `Rational[p, q]` and `Complex[a, b]` give `True` only if `core_is_number_node` accepts
  them: two integers, or two explicit real numbers.

Every other function node gives `False`.

**Complexity / limits.** Constant time; the arguments of the expression are not visited. A
call with zero or several arguments stays unevaluated. Attribute: `Protected`.
