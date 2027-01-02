---
source: src/internal/Transforms.m
---
**Algorithm.** `fourier` in `src/calculus/transforms_extra.c` reads `FourierParameters` and calls the program `FT` of `src/internal/Transforms.m`, which is loaded on first use. Every transform is reduced to the one with parameters `{0, 1}`, computed by `ftG`:

- sums are split, constants taken out, and `Sin` and `Cos` written as exponentials;
- each term is read as an exponential times `t^n` times a core; the exponential shifts the frequency and `t^n` becomes `n` derivatives (`ftTerm`);
- the core is a Gaussian, `E^(-a Abs[t])` with or without `Sign[t]`, a one-sided exponential, or one of `UnitBox`, `UnitTriangle`, `Sinc`, `DiracDelta`, `HeavisideTheta`, `Sign`, `Abs` of a linear argument (`ftCore`);
- a rational core is done by residues, with half of each simple real pole for the principal value; its polynomial part gives derivatives of `DiracDelta` (`ftRational`).

If this fails, the defining integral is given to `Integrate`. A condition in its answer is accepted only if it holds at three sample frequencies.

**Data structures.** Plain expressions and rewrite rules.

**Complexity / limits.** The rules are fast; the fallback costs what `Integrate` costs. The second argument must be a symbol. Multiple variables are not supported. `Protected`.
