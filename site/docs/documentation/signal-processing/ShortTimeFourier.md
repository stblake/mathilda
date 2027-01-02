# ShortTimeFourier

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ShortTimeFourier[list, n, d, w]`**

gives a ShortTimeFourierData object holding the short-time Fourier transform of list: the Fourier transforms of its windowed partitions of length n with offset d (SpectrogramArray\[list, n, d, w\]), with the properties "Data", "PartitionSize", "PartitionOffset", "SmoothingWindow", ... (obj\["Properties"\]).

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A ShortTimeFourierData object; its data are SpectrogramArray[x, 2, 2]

```mathematica
In[1]:= ShortTimeFourier[{1., 2., 3., 4.}, 2, 2]
Out[1]= ShortTimeFourierData[<|"Data" -> {{3.0 + 0.0*I, -1.0 + 0.0*I}, {7.0 + 0.0*I, -1.0 + 0.0*I}}, "PartitionSize" -> 2, "PartitionOffset" -> 2, "SmoothingWindow" -> Automatic, "PartitionPadding" -> 2, "SampleRate" -> 1, "FourierParameters" -> {1, -1}, "DataType" -> List, "Transform" -> ShortTimeFourier|>]
```

A tone that jumps from 1/8 to 1/4 cycles per sample

```mathematica
In[2]:= x = N[Table[If[k < 64, Sin[2 Pi k/8], Sin[2 Pi k/4]], {k, 0, 127}]];
```

Frames of 32 samples every 16

```mathematica
In[3]:= stf = ShortTimeFourier[x, 32, 16];
```

The properties the object answers

```mathematica
In[4]:= stf["Properties"]
Out[4]= {"Data", "PartitionSize", "PartitionOffset", "SmoothingWindow", "PartitionPadding", "FourierParameters", "SampleRate", "DataType"}
```

8 frames of 32 complex bins, and the parameters used

```mathematica
In[5]:= {Dimensions[stf["Data"]], stf["PartitionSize"], stf["PartitionOffset"], stf["FourierParameters"]}
Out[5]= {{8, 32}, 32, 16, {1, -1}}
```

The data agree element for element with SpectrogramArray

```mathematica
In[6]:= stf["Data"] == SpectrogramArray[x, 32, 16]
Out[6]= True
```

The dominant bin per frame: 5 = 4/32, then 9 = 8/32 cycles per sample; the last frame, half padding, is dominated by zero frequency

```mathematica
In[7]:= Ordering[Abs[#], -1][[1]] & /@ stf["Data"][[All, 1 ;; 16]]
Out[7]= {5, 5, 5, 9, 9, 9, 9, 1}
```

The defaults for 128 samples: n = 16 and offset Round[16/3] = 5

```mathematica
In[8]:= {ShortTimeFourier[x]["PartitionSize"], ShortTimeFourier[x]["PartitionOffset"]}
Out[8]= {16, 5}
```

The window is recorded in the object

```mathematica
In[9]:= ShortTimeFourier[x, 32, 16, HannWindow]["SmoothingWindow"]
Out[9]= HannWindow
```

Non-overlapping unwindowed frames invert exactly

```mathematica
In[10]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2., 3., 4., 5., 6.}, 2, 2]]
Out[10]= {1.0, 2.0, 3.0, 4.0, 5.0, 6.0}
```

## Algorithm

stft.c — the short-time Fourier transform.

```text
  ShortTimeFourier[x(, n(, d(, w)))]
      ShortTimeFourierData[<|"Data" -> m, "PartitionSize" -> n,
        "PartitionOffset" -> d, "SmoothingWindow" -> w | Automatic,
        "PartitionPadding" -> n, "SampleRate" -> 1,
        "FourierParameters" -> {1, -1}, "DataType" -> List,
        "Transform" -> ShortTimeFourier|>]
    where m is SpectrogramArray[x, n, d, w] -- the same partitions, padding
    and defaults: the rows agree element for element.
  stfd["Data"], stfd["PartitionSize"], ..., stfd["Properties"].
  InverseShortTimeFourier[stfd]  the overlap-add of the inverse Fourier
    transforms of the rows, (rows - 1) d + n samples, WITHOUT window
    normalisation (a windowed transform comes back windowed).
```

scipy.signal.stft / istft scale by the window and divide the overlap-add by the summed squared window; with a COLA window and that division the pair reconstructs. Here the transform is the one defined above.

## Implementation notes

**Algorithm.** `builtin_short_time_fourier` builds `SpectrogramArray[args...]` from its own arguments and evaluates it, declining if that stays unevaluated, so the data, defaults and padding are exactly `SpectrogramArray`'s. It then recomputes the partition size and offset that were used (the explicit integers, or `2^Round[Log2[L]/2 + 1]` and `Round[n/3]`) and assembles `ShortTimeFourierData[<|"Data" -> m, "PartitionSize" -> n, "PartitionOffset" -> d, "SmoothingWindow" -> w | Automatic, "PartitionPadding" -> n, "SampleRate" -> 1, "FourierParameters" -> {1, -1}, "DataType" -> List, "Transform" -> ShortTimeFourier|>]`. `sig_stft_init` installs the accessors as SubValues parsed from source: `obj["Properties"]` and `obj[key]` for any key present.

**Data structures.** The spectrogram stays a packed complex matrix (or `NDArray`) inside the Association: `ShortTimeFourier`, `ShortTimeFourierData` and `InverseShortTimeFourier` are registered with `symtab_set_packed_nested`, so the buffer is moved whole rather than materialised as boxed complex numbers.

**Complexity / limits.** The cost is `SpectrogramArray`'s, `O((L/d) n log n)`, plus building the Association. It answers an object, so it is in the `EXEMPT` table of `tools/compile_coverage.py` and has no `Compile[]` lowering.

**Attributes:** `Protected`.

## References

**See also:** [InverseShortTimeFourier](../../signal-processing/InverseShortTimeFourier/), [ShortTimeFourierData](../../signal-processing/ShortTimeFourierData/)

- J. B. Allen and L. R. Rabiner, *A unified approach to short-time Fourier analysis and synthesis*, Proc. IEEE **65** (1977) 1558-1564.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
- Source: [`src/signal/stft.c`](https://github.com/stblake/mathilda/blob/main/src/signal/stft.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_psd.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_psd.c)

## Notes & additional examples

### Notes

- `ShortTimeFourier[x, n, d, w]` takes the arguments and defaults of `SpectrogramArray` (`n = 2^Round[Log2[Length[x]]/2 + 1]`, `d = Round[n/3]`, no window, `FourierParameters -> {1, -1}`, trailing frames padded with the final sample) and returns `ShortTimeFourierData[<|...|>]`.
- Properties: `"Data"`, `"PartitionSize"`, `"PartitionOffset"`, `"SmoothingWindow"` (`Automatic` for none), `"PartitionPadding"`, `"FourierParameters"`, `"SampleRate"` (1), `"DataType"`; read them as `obj["Data"]`.
- The spectrogram is kept as a packed complex matrix inside the object (it is not boxed element by element), and an `NDArray` signal keeps an `NDArray` matrix.
- Compared with `scipy.signal.stft`: no scaling by the window sum, no zero-padding at the boundaries and the full two-sided transform per frame. The head returns an object, so it is exempt from `Compile[]`.
- See also: `InverseShortTimeFourier`, `SpectrogramArray`, `WelchSpectrum`.
