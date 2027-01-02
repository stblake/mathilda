---
source: src/internal/Transforms.m
---
**Algorithm.** `builtin_fouriersintransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind 3, which calls the program `FT` of `src/internal/Transforms.m`. The function is continued to negative `t` as an odd function by `oddExt`: `f` itself if it is odd already, otherwise `Sign[t] f(Abs[t])`. The full Fourier transform of this continuation, computed by `ftG` and divided by `I`, is the sine transform up to the factor.

`ftG` works by rules for Gaussians, exponentials of `Abs[t]` with `Sign[t]`, pulse functions and `DiracDelta`, and by residues for rational functions, where a pole at 0 is taken as a principal value.

If the rules fail, `2 f Sin[b w t]` is integrated over `{0, Infinity}` by `Integrate` for real `w`. A condition in the answer is accepted only when it holds at the frequencies 1/3, 7/5 and 11/4.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.
