---
source: src/random.c
---
**Algorithm.** `builtin_random` translates the old calling forms. No arguments, or the type `Real`, becomes `RandomReal`; `Integer` becomes `RandomInteger`; `Complex` becomes `RandomComplex`. A range is passed on unchanged, and a third argument becomes the option `WorkingPrecision`. The distribution, the generator and the meaning of the range are those of the function called.

`Random[Integer, range]` is the exception. `RandomInteger` needs integer bounds, while the old form accepts any numeric ones and in either order. `legacy_integer_draw` rounds the lower end up and the upper end down with `Ceiling` and `Floor`, swaps the ends if necessary, and draws with `random_integer_range`. If no integer lies in the range it gives the message `Random::randn`.

**Data structures.** The shared generator state: `xoshiro256++` for machine-size draws and a GMP generator for larger ones. `SeedRandom` sets both.

**Complexity / limits.** One number per call. Filling an array with `Table` and `Random` is much slower than one call of `RandomReal[range, n]`. An unknown type, more than three arguments, or a precision together with `Integer` leaves the call unevaluated. Attribute: `Protected`.
