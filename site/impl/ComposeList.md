---
source: src/core.c
---
**Algorithm.** `builtin_compose_list` starts the result with `x`. For each function `fi` it builds the call
`fi[previous]`, evaluates it at once and appends the value. Because each step starts from the
evaluated previous result, every function is called exactly once and the nesting depth does not
grow with the number of functions.

If a step produces an `Abort[]` or an uncaught `Throw`, the partial results are released and the signal
is passed on.

**Data structures.** An array with `n + 1` elements. The functions can also be given as a `LinkedList`; the
result is then a `LinkedList`.

**Complexity / limits.** `n` evaluations. The call stays unevaluated if it does not have two arguments or if the
first is not a list. Attribute: `Protected`.
