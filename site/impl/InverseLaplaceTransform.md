---
source: src/internal/Transforms.m
---
**Algorithm.** `builtin_inverselaplacetransform` (`src/calculus/transforms_extra.c`) checks the arguments and calls the program `ILT` of `src/internal/Transforms.m`, which is loaded on first use. `iltSum` splits `F` into terms and `iltTerm` tries, in this order:

1. a factor `E^(-c s)` as a delay, and `1/(1 - E^(-T s))` as a periodic series (`geomILT`);
2. a rational function by the sum of the residues of `F E^(s t)`, in real form; its polynomial part gives derivatives of `DiracDelta`;
3. a table of standard pairs (powers, `Log[s]/s`, exponentials of `Sqrt[s]`, Bessel and error function forms), after shifting and scaling the argument;
4. differentiation in `s`, for logarithms and arc tangents;
5. a factor `1/s` as an integral from 0 to `t`;
6. a product of two invertible factors as a convolution integral.

The derivative of an undefined function of `s` gives a power of `-t`. Several variables are inverted one after another.

**Data structures.** Plain expressions and rewrite rules.

**Complexity / limits.** The recursion is at most a few levels deep. An integral that `Integrate` cannot close, or a denominator whose roots cannot be found, leaves the call unevaluated. `Protected`.
