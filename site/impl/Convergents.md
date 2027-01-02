---
source: src/contfrac.c
references:
  - "G. H. Hardy and E. M. Wright, *An Introduction to the Theory of Numbers*, chapter X."
---
**Algorithm.** `builtin_convergents` gets the list of terms first: the argument itself if it is a list, otherwise the value of `ContinuedFraction[x]` or `ContinuedFraction[x, n]`. With a list and a count it uses `Take`. Then it runs the recurrences `p_k = a_k p_(k-1) + p_(k-2)` and `q_k = a_k q_(k-1) + q_(k-2)`, starting from `1, 0` and `0, 1`, and returns every `p_k/q_k`.

There are two versions of the loop. `conv_integer` is used when every term is an integer and works in GMP integers. Consecutive convergents satisfy `p_k q_(k-1) - p_(k-1) q_k = ±1`, so `p_k` and `q_k` have no common factor and the fraction is built without a gcd. `conv_generic` handles rational, real and symbolic terms through the evaluator, and expands the numerator and denominator at each step. It also takes over when an integer denominator is zero.

**Data structures.** Two numerators and two denominators are kept; the results go into an array of expressions. `conv_terms` turns a packed list of terms into an ordinary one.

**Complexity / limits.** `n` steps, with integers that grow linearly in length. A list that contains a sublist, which is how a periodic expansion is written, has no finite list of convergents, and the call stays unevaluated. Attribute: `Protected`.
