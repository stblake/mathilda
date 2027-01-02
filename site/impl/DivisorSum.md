---
source: src/numbertheory/combinatorial.c
---
**Algorithm.** `builtin_divisorsum` converts `n` to a GMP integer and gets its positive divisors from `divisors_ordinary`, the routine behind `Divisors`. With a third argument it evaluates `cond[d]` for each divisor and drops those for which the result is not the symbol `True`. It then builds one `Plus` with the terms `form[d]` and hands that to the evaluator, which evaluates the terms and adds them. The sum is exact, approximate or symbolic according to what `form` returns.

**Data structures.** The divisors as a list, in increasing order, and an array of at most as many terms.

**Complexity / limits.** The time is the factorisation of `n`, plus one evaluation of `form` for each divisor, plus one of `cond` if it is given. A highly composite `n` has many divisors, but never more than `2 Sqrt[n]`. Zero, negative, rational and symbolic values of `n` leave the call unevaluated. Another number of arguments gives `DivisorSum::argt`. Attribute: `Protected`. It holds nothing, so `form` and `cond` are evaluated first; give them as functions, not as expressions in a variable.
