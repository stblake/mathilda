---
references:
  - "T. Kailath, *Linear Systems* (Prentice-Hall, 1980) (realisations of transfer functions; the controllable canonical form)."
  - "C. F. Van Loan, *Computing integrals involving the matrix exponential*, IEEE Trans. Automat. Control **23** (1978) 395-404."
source: src/signal/lti.c, src/internal/SignalLTI.m
---
**Algorithm.** `builtin_state_space_model` leaves a four-matrix model `{a, b, c, d}` alone (normal form). A three-matrix model or a `TransferFunctionModel` goes to ``SignalLTI`SSNormal``: `{a, b, c}` gains a zero `d` of shape `Length[c] x Length[First[b]]`; a SISO transfer function is realised by `SSFromTF` in controllable canonical form. The denominator and numerator coefficient lists (`CoefficientList`, ascending) are divided by the leading denominator coefficient; the direct feedthrough is `d = nc[[k+1]]`, the strictly proper remainder `c = Take[nc - d dc, k]`; `a` is the companion matrix (shifted unit vectors with last row `-dc`) and `b = e_k`. The reverse direction, `TFFromSS`, forms `c . Inverse[v I - a] . b + d` with `Together` per entry, in `\[FormalS]` (continuous) or `\[FormalZ]` (with `SamplingPeriod`). Hold discretisations (`ToDiscreteSS`) work on the matrices: zero-order hold reads `ad`, `bd` from `MatrixExp` of the block matrix `{{a, b}, {0, 0}} tau`; first-order hold from a three-block exponential (`bd = g1 + ad.g2 - g2`, `dd = d + c.g2`); impulse invariance uses `ad = MatrixExp[a tau]`, `bd = ad.b tau`, `dd = c.b tau`, as scipy `cont2discrete`.

**Data structures.** Four `Expr` matrices plus the option rules; no C-side state.

**Complexity / limits.** Realisation is `O(k)` list work for degree `k`; `TFFromSS` is a symbolic `n x n` inverse; the hold methods cost one `MatrixExp` of a `2n`- or `3n`-sized block. An improper transfer function (numerator degree above the denominator's) has no state-space realisation and stays unevaluated; a MIMO transfer function is not realised.
