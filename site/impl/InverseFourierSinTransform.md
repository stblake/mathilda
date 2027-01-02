---
source: src/internal/Transforms.m
---
**Algorithm.** `builtin_inversefouriersintransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind `-3`. The integral is the same as in `FourierSinTransform`; only the factor differs, `(2 Pi)^(1 + a)` in place of `(2 Pi)^(1 - a)`. For `a = 0` the two functions agree.

The program `FT` of `src/internal/Transforms.m` continues `F` to negative `w` as an odd function (`oddExt`), takes the full Fourier transform of the continuation with `ftG` and divides by `I`. `ftG` uses rules for Gaussians and exponentials, and residues for rational functions; a simple pole at 0 is a principal value.

If the rules fail, the half-line integral is given to `Integrate`. A condition in its answer is accepted only when it holds at the three points 1/3, 7/5 and 11/4.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.
