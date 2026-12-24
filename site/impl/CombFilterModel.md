---
references:
  - "S. J. Orfanidis, *Introduction to Signal Processing* (Prentice-Hall, 1996)."
source: src/signal/iirdesign.c
---
**Algorithm.** `builtin_comb_filter_model` reads `{w0, Q}`, `{"Notch", w0, Q}` or `{"Peak", w0, Q}`, then requires `N = 2 Pi/w0` to be an integer within `10^-9` relative (`2 <= N <= 100000`), else `::frac`. It ports scipy `iircomb` with `pass_zero=False`: `(G0, G) = (1, 0)` for a notch, `(0, 1)` for a peak, `beta = tan(N (w0/Q)/4)`, `a = (1 - beta)/(1 + beta)`, `b = (G0 + G beta)/(1 + beta)`, `c = (G0 - G beta)/(1 + beta)`; the notch gets `{b, 0.., -c}` over `{1, 0.., -a}`, the peak `{b, 0.., c}` over `{1, 0.., a}`, in powers of `z^-1` up to `z^-N`. Both numerators vanish at the `N`-th roots of unity; the peak comb's poles, at `z^N = -a`, put its peaks at the odd multiples of `w0/2`. The two-term polynomials are built canonical and stamped by `zpoly_canon`, wrapped with `SamplingPeriod -> 1`.

**Data structures.** Two `N + 1` coefficient arrays (only the ends nonzero); the model has two terms per polynomial.

**Complexity / limits.** `O(N)` to scan the coefficient arrays, two terms emitted. Machine precision. Its zeros, when asked for, come from the degree-`N` companion matrix (`O(N^3)`).
