---
source: src/internal/Transforms.m
---
**Algorithm.** `builtin_inversefouriercostransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind `-2`. The integral is the same as in `FourierCosTransform`; only the factor differs, `(2 Pi)^(1 + a)` in place of `(2 Pi)^(1 - a)`. For `a = 0` the two functions agree.

The program `FT` of `src/internal/Transforms.m` continues `F` to negative `w` as an even function (`evenExt`) and takes the full Fourier transform of the continuation with `ftG`, by rules for Gaussians, exponentials, pulse functions and `DiracDelta`, and by residues for rational functions.

If the rules fail, the half-line integral is given to `Integrate`. A condition in its answer is accepted only when it holds at the three points 1/3, 7/5 and 11/4.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.
