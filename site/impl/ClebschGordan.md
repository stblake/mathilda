---
source: src/special_functions/sf_extra.c
references:
  - "NIST DLMF, §34.2 (definition of the 3j symbol and its finite sum)."
---
**Algorithm.** `builtin_clebschgordan` checks that it has three two-element lists and that all six entries are integers or rational numbers; otherwise the call stays unevaluated. It then evaluates a template that does three things:

1. Tests the selection rules: `m = m1 + m2`, `2 j` an integer for each `j`, each `j - m` and `j1 + j2 - j` an integer, `|m| <= j` for each pair, and the triangle condition. If a test fails the result is 0.
2. Forms the two square-root prefactors of Racah's formula from factorials.
3. Sums `(-1)^t/(t! (j1+j2-j-t)! (j1-m1-t)! (j2+m2-t)! (j-j2+m1+t)! (j-j1-m2+t)!)` over the `t` for which every factorial argument is non-negative.

**Data structures.** Ordinary expressions. All factorials are exact integers, so there is no rounding, and the alternating sum cannot lose digits.

**Complexity / limits.** The sum has at most `1 + Min[j1 + j2 - j, j1 - m1, j2 + m2]` terms, and the integers grow with the size of the factorials. The head is exact only, so it has no numeric kernel. It is `Protected` but not `Listable`, because its arguments are lists.
