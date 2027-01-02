---
source: src/sum/sum_convergence.c
references:
  - "K. Knopp, *Theory and Application of Infinite Series* (Blackie, 1951)."
---
**Algorithm.** The builtin reads the iterator form and the options, then asks `sum_conv_condition` (`src/sum/sum_conv_cond.c`) for the condition of each tail. The term is first written on an asymptotic scale, a constant times powers of `E^n`, `n^n`, `n`, `Log[n]` and `Log[Log[n]]` with exact coefficients that may contain parameters. A hypergeometric reader takes them from the exact term ratio, and a growth reader takes them from the structure of the term, with Stirling's formula for factorials. The condition is then built level by level: the first level off its threshold decides, and a unimodular ratio other than 1 uses Dirichlet's test. Named tests are in `src/sum/sum_conv_methods.c`. Their inconclusive region is completed by the same engine (`regions_decide`).

**Data structures.** A scale record of `Expr*` coefficients, one for each level. A condition is an ordinary `And`/`Or` expression, simplified by `sum_conv_canonical`.

**Complexity / limits.** The cost is a few `Limit` and `Refine` calls per term. Multiple series must be separable or homogeneous. Undecided phases give the unevaluated input. The attribute is `Protected`.
