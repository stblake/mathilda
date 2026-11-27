---
references:
  - "NIST Digital Library of Mathematical Functions, §11.10 (Anger–Weber functions), eq. 11.10.15."
source: src/special_functions/angerweber.c
---
**Algorithm.** `builtin_webere` calls `anger_weber(res, 1)`, the routine `AngerJ` also uses. The numeric routes come first, through `sf2_numeric`. A machine-real call goes to `sf_machine_anger_weber`, which uses a series for small `|z|` and, further out, `-BesselY` plus a Gauss–Legendre Laplace integral. Every other inexact call goes to arb's regularized 1F2 form (`flint_num_anger_weber`). For an exact integer order, `weber_integer` builds the DLMF 11.10.15 form, a polynomial minus `StruveH[n, z]`. Its coefficients `2/Prod(2j+1)` are generated top down, so each one extends the previous product. A negative odd order is negated, using `WeberE[-n, z] = (-1)^n WeberE[n, z]`. At `z = 0`, an exact numeric order gives `(1 - Cos[nu Pi])/(nu Pi)`, and a symbolic order gives `nu Pi Sinc[nu Pi/2]^2/2`.

**Data structures.** `Expr` trees for the exact forms. The order is held as a GMP `mpz_t` while the integer reduction runs. The raw-`double` kernel is shared with the packed/NDArray map and `Compile[]`.

**Complexity / limits.** The integer-order reduction is `O(n)` terms, and an order that does not fit in a `long` stays unevaluated. The machine and arb costs are as for `AngerJ`.
