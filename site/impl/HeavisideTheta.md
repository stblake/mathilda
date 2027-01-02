---
source: src/internal/distributions.m
---
**Algorithm.** `HeavisideTheta` is defined by rules in `distributions.m`. A positive real argument, exact or approximate, gives 1 and a negative one gives 0. An argument of 0 matches no rule. With several arguments, positive ones are removed and a negative one makes the product 0.

The calculus functions know it from C code:

- `D` gives `DiracDelta` times the derivative of the argument (`calculus/deriv.c`).
- `Integrate` finds the points where the argument changes sign and splits the range there.
- The Laplace and Fourier transforms and `DSolve` accept it and return it for delayed terms.

**Data structures.** Rules on ordinary expressions. Machine numbers in packed lists, `NDArray`s and `Compile[]` use the kernel `heavisidetheta_machine_r`, which declines at 0.

**Complexity / limits.** Constant time per argument. Products of steps in the same variable are not merged by the evaluator. Complex arguments stay unevaluated. Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.
