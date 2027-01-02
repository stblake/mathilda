---
source: src/poly/ratcanon.c
---
**Algorithm.** `builtin_ratcanon_prototype` makes a round trip through plain rational functions. `rcp_forward` walks the expression and replaces the imaginary unit, each logarithm or inverse trigonometric function, and each fractional power of a symbolic base by a fresh symbol. Their arguments are not examined. `flint_rational_together` then reduces the result over the rationals in one step. `rcp_backward` puts the functions back, and one evaluation applies relations such as `I^2 == -1` and `Sqrt[x]^2 == x`. If the reduction declines, the builtin returns `NULL` and the call stays unevaluated.

**Data structures.** An `RcpMap` lists pairs of function and fresh symbol. Equal functions share one symbol. Names already in the input are skipped.

**Complexity / limits.** The cost is one multivariate greatest common divisor in FLINT. Relations between the new symbols are unknown during the reduction, so a factor that depends on them is not cancelled. `RatCanonNormalize` in the same file handles such relations. There are no options. The attribute is `Protected`.
