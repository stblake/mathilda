---
source: src/core.c
---
**Algorithm.** `builtin_complexq` takes one argument and tests, with `core_head_is`, whether
it is a two-argument node with the head `Complex`. The comparison is between interned name
pointers. It gives `True` or `False` and never stays symbolic for one argument. The parts are
not examined, so an unevaluated `Complex[x, 1]` also passes.

**Representation.** Mathilda stores `2 + 3 I` as `Complex[2, 3]`, and arithmetic turns a
complex number whose imaginary part is the exact integer 0 back into a real number. That is
why `I^2` is not complex here.

**Complexity / limits.** Constant time. Any other number of arguments leaves the call
unevaluated. Attribute: `Protected`.
