---
source: src/signal/stft.c
---
**What it is.** An inert head around one association. `builtin_short_time_fourier` builds it: the coefficient matrix is the value of `SpectrogramArray` with the same arguments, stored under `"Data"`, and the partition size, offset, window, padding, sample rate and Fourier parameters are stored beside it. When the sizes are not given, the block length is the power of two nearest to twice the square root of the signal length (on a logarithmic scale), and the offset is a third of it.

**Property access.** `sig_stft_init` defines two rules for the head when the system starts. `obj["Properties"]` gives the fixed list of names. `obj[key]` looks the string up in the association; an unknown key leaves the expression unevaluated.

**Who reads it.** `builtin_inverse_short_time_fourier` takes the data, the size and the offset from the object and adds up the inverse transforms of the rows. A result whose imaginary parts are at rounding level is returned as a real list.

**Storage.** The head is registered as able to hold packed arrays, so a large coefficient matrix stays one numeric buffer inside the association. Attribute: `Protected`.
