---
source: src/internal/Transforms.m
---
**Algorithm.** `builtin_fouriercostransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind 2, which calls the program `FT` of `src/internal/Transforms.m`. The function is continued to negative `t` as an even function by `evenExt`: `f` itself if it is even already, otherwise `f` with `t` replaced by `Abs[t]`. The full Fourier transform of this continuation, computed by `ftG`, is the cosine transform up to the factor.

`ftG` works by rules for Gaussians, exponentials of `Abs[t]`, pulse functions and `DiracDelta`, and by residues for rational functions, together with the shift, modulation and multiplication rules.

If the rules fail, `2 f Cos[b w t]` is integrated over `{0, Infinity}` by `Integrate` for real `w`. A condition in the answer is accepted only when it holds at the frequencies 1/3, 7/5 and 11/4, so such a result is meant for `w > 0`.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.
