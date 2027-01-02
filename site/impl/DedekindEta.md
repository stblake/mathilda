---
source: src/special_functions/sf_extra.c
references:
  - "NIST DLMF, §23.15 (modular functions: lambda, J and eta)."
---
**Algorithm.** `builtin_dedekindeta` returns `Gamma[1/4]/(2 Pi^(3/4))` at the exact point `I` and leaves every other exact argument unevaluated. Inexact arguments use the evaluation scheme `sx_unary`:

1. Machine numbers with `Im tau > 0` go to `sfx_dedekind_eta_c`. It multiplies the factors `1 - q^n`, `q = exp(2 Pi i tau)`, until `|q^n|` is below `10^-18`, and multiplies by `exp(i Pi tau/12)`. Taking the prefactor from `tau` and not from `q` fixes the 24th root.
2. Arbitrary-precision numbers are given to the template `Exp[Pi I t/12] QPochhammer[q, q]`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** About `41/(2 Pi Im[tau])` factors are needed, so the product is short unless `tau` is near the real axis. The helper declines when 20000 factors are not enough and for `Im tau <= 0`. No modular transformation is used to speed up small `Im tau`. Attributes: `Listable`, `NumericFunction`, `Protected`.
