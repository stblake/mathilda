---
references:
  - "J. B. Allen and L. R. Rabiner, *A unified approach to short-time Fourier analysis and synthesis*, Proc. IEEE **65** (1977) 1558-1564."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010)."
source: src/signal/stft.c, src/signal/spectrum.c
---
**Algorithm.** `builtin_short_time_fourier` builds `SpectrogramArray[args...]` from its own arguments and evaluates it, declining if that stays unevaluated, so the data, defaults and padding are exactly `SpectrogramArray`'s. It then recomputes the partition size and offset that were used (the explicit integers, or `2^Round[Log2[L]/2 + 1]` and `Round[n/3]`) and assembles `ShortTimeFourierData[<|"Data" -> m, "PartitionSize" -> n, "PartitionOffset" -> d, "SmoothingWindow" -> w | Automatic, "PartitionPadding" -> n, "SampleRate" -> 1, "FourierParameters" -> {1, -1}, "DataType" -> List, "Transform" -> ShortTimeFourier|>]`. `sig_stft_init` installs the accessors as SubValues parsed from source: `obj["Properties"]` and `obj[key]` for any key present.

**Data structures.** The spectrogram stays a packed complex matrix (or `NDArray`) inside the Association: `ShortTimeFourier`, `ShortTimeFourierData` and `InverseShortTimeFourier` are registered with `symtab_set_packed_nested`, so the buffer is moved whole rather than materialised as boxed complex numbers.

**Complexity / limits.** The cost is `SpectrogramArray`'s, `O((L/d) n log n)`, plus building the Association. It answers an object, so it is in the `EXEMPT` table of `tools/compile_coverage.py` and has no `Compile[]` lowering.
