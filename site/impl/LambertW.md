---
source: src/special_functions/productlog.c
references:
  - "R. M. Corless, G. H. Gonnet, D. E. G. Hare, D. J. Jeffrey and D. E. Knuth, *On the Lambert W function*, Adv. Comput. Math. 5 (1996) 329-359."
---
**Algorithm.** `builtin_lambertw` rewrites `LambertW[z]` to `ProductLog[z]` and `LambertW[k, z]` to `ProductLog[k, z]`. A call with another number of arguments stays as it is. All the work is done by `ProductLog`:

- Exact rules for values such as 0, `E` and `-1/E`.
- Machine numbers by compiled kernels (`sf_machine_productlog` and its complex form).
- Other numeric values by Halley's iteration on `w Exp[w] - z`. The starting point depends on the branch and the region: a series in `Sqrt[2 (E z + 1)]` near the branch point `-1/E`, and logarithms for large `|z|`. Arbitrary precision is the same iteration with more digits.

Derivatives, series, integration and the inverse relations used by `Solve` are also those of `ProductLog`, because the alias disappears on evaluation.

**Data structures.** None of its own; the rewrite copies the arguments into a new expression.

**Complexity / limits.** The rewrite is constant time. Since the evaluated form is `ProductLog`, a pattern that looks for `LambertW` in a result does not match. `Compile[]` has no machine code for this name, so use `ProductLog` inside a compiled function. Attributes: `Listable`, `Protected`.
