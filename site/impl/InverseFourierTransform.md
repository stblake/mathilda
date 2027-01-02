---
source: src/internal/Transforms.m
---
**Algorithm.** `builtin_inversefouriertransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind `-1`. This reads `FourierParameters` and calls the program `FT` of `src/internal/Transforms.m`. The inverse uses the same engine `ftG` as the forward transform, evaluated at `-b t` in place of `b w`, with the factor `Sqrt[Abs[b]/(2 Pi)^(1 + a)]`.

`ftG` splits sums, writes `Sin` and `Cos` as exponentials, and reads every term as an exponential times a power times a core. Cores are Gaussians, two-sided and one-sided exponentials, pulse functions, `DiracDelta`, `Sign`, and rational functions, which are done by residues. An exponential factor shifts the result and a power of `w` becomes a derivative.

If the rules fail, the defining integral is given to `Integrate`. A condition in its answer is accepted only when it holds at three sample points.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.
