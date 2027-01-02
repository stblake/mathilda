---
source: src/sum/sum.c
references:
  - "M. Petkovsek, H. S. Wilf, D. Zeilberger, *A = B* (A K Peters, 1996)."
  - "R. W. Gosper, Decision procedure for indefinite hypergeometric summation, Proc. Natl. Acad. Sci. USA 75 (1978)."
  - "R. L. Graham, D. E. Knuth, O. Patashnik, *Concrete Mathematics*, 2nd ed. (Addison-Wesley, 1994)."
---
**Algorithm.** `builtin_sum` reads the options, turns several iterators into nested one-iterator sums, puts `Assumptions` into `$Assumptions` for the evaluation, and calls `sum_one_spec`. A numeric range of up to 10^6 terms (`SUM_ENUMERATE_MAX`) is enumerated. An inexact body runs as one compiled machine loop. Otherwise the series is first tested for poles and convergence, and then `dispatch_def_stages` tries in order: Hurwitz, Polynomial, Geometric, Gosper, Alternating, Trigonometric, Periodic, Dirichlet, ZetaSeries, Rational, LogZeta, LogRational, Euler, EulerNonlinear, Hypergeometric, Zeilberger (finite symbolic upper limit), Lambert and Tail. An indefinite sum tries Polynomial, Geometric and Gosper only. A `Method` runs one of these alone. Each is also callable as a function in the ``Sum` `` context.

**Data structures.** An `IterSpec` holds the evaluated limits and step. The index is unbound with `iter_spec_shadow` while the body is examined. Exact terms are collected in an array and added as a balanced tree.

**Complexity / limits.** Enumeration is linear in the number of terms, with a cap of 10^8 terms, or 10^12 in the compiled loop. A closed form costs the same for any range. The attributes are `HoldAll` and `Protected`. `GeneratedParameters` and `Regularization` are accepted but not read.
