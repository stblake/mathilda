---
references:
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 7 (the bilinear transformation)."
source: src/signal/lti.c, src/internal/SignalLTI.m
---
**Algorithm.** `builtin_to_continuous_time_model` extracts `Method` (default `Automatic`, meaning `"BilinearTransform"`) and the variable (default `\[FormalS]`) and calls ``SignalLTI`ToContinuous``. That reads the sampling period from the model's options (failing for a continuous model), substitutes `z -> (1 + s tau/2)/(1 - s tau/2)` (bilinear), `1 + s tau` (forward rectangular) or `1/(1 - s tau)` (backward rectangular) into ``SignalLTI`RationalForm``, applies `Together` to each entry and re-normalises with `toPair`, dropping `SamplingPeriod`. A `StateSpaceModel` is converted with `TFFromSS`, mapped, and realised again with `SSFromTF` (controllable canonical form).

**Data structures.** `Expr` rational functions and matrices only; there is no C-side numeric path.

**Complexity / limits.** Polynomial in the model degree (one substitution and `Together` per entry). Only the three rational rules are invertible; the hold and impulse-invariant discretisations, and an already continuous model, leave the call unevaluated. Exact and symbolic coefficients give exact results.
