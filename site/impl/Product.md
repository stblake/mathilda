---
source: src/product/product.c
---
**Algorithm.** `builtin_product` reads the options, turns several iterators into nested one-iterator products, puts `Assumptions` into `$Assumptions`, and calls `product_one_spec`. A numeric range of up to 10^4 factors (`PRODUCT_ENUMERATE_MAX`) or a list is enumerated. An inexact body runs as one compiled machine loop. An infinite product is first classified as convergent, zero, divergent or undecided. The closed-form stages then run in order: Telescoping, Rational, Geometric, QProduct, Special, FiniteSpecial, Cantor, Viete, EulerPrime, RationalInfinite, BesselZero, Infinite, RationalInfiniteReal and LogSum. An indefinite product uses the first four, or is read as the product from 1 to `k - 1`. A `Method` runs one of the first four alone.

**Data structures.** An `IterSpec` holds the evaluated limits and step. The index is unbound with `iter_spec_shadow` while the body is examined. Exact factors are multiplied by binary splitting, which keeps the large integers balanced.

**Complexity / limits.** Enumeration is linear in the number of factors, with a cap of 10^8, or 10^12 in the compiled loop. A closed form costs the same for any range. With a symbolic limit and a step other than 1 the product stays unevaluated. The attributes are `HoldAll` and `Protected`. `GenerateConditions`, `GeneratedParameters` and `Regularization` are accepted but not read.
