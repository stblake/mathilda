# InverseShortTimeFourier

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseShortTimeFourier[stfd]`**

reconstructs a signal from a ShortTimeFourierData object by overlap-adding the inverse Fourier transforms of its partitions.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Frames that tile the signal without overlap reconstruct it exactly

```mathematica
In[1]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2., 3., 4., 5., 6.}, 2, 2]]
Out[1]= {1.0, 2.0, 3.0, 4.0, 5.0, 6.0}
```

Overlapping frames are summed: (rows - 1) d + n samples, no normalisation

```mathematica
In[2]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2., 3., 4.}, 2, 1]]
Out[2]= {1.0, 4.0, 6.0, 8.0, 4.0}
```

A windowed transform comes back multiplied by the window

```mathematica
In[3]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2., 3., 4.}, 4, 4, HannWindow]]
Out[3]= {0.0, 1.5, 2.25, 0.0}
```

A two-tone test signal

```mathematica
In[4]:= x = N[Table[If[k < 64, Sin[2 Pi k/8], Sin[2 Pi k/4]], {k, 0, 127}]];
```

The round trip is exact to rounding

```mathematica
In[5]:= Max[Abs[Take[InverseShortTimeFourier[ShortTimeFourier[x, 32, 32]], 128] - x]] < 10^-14
Out[5]= True
```

8 frames of 32 every 16 give 7 16 + 32 = 144 samples

```mathematica
In[6]:= Length[InverseShortTimeFourier[ShortTimeFourier[x, 32, 16]]]
Out[6]= 144
```

A complex signal comes back complex

```mathematica
In[7]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2. I, 3., 4.}, 2, 2]]
Out[7]= {1.0 + 0.0*I, 0.0 + 2.0*I, 3.0 + 0.0*I, 4.0 + 0.0*I}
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

**Algorithm.** `builtin_inverse_short_time_fourier` reads `"Data"`, `"PartitionSize"` and `"PartitionOffset"` from the object (`stfd_get`, a `Lookup` on the Association), ingests the data as a rank-2 complex buffer, and for each row applies the inverse of the `{1, -1}` transform (`sig_fft_c2c` with sign `+1`, divided by `n`), adding it into an accumulator at offset `q d`. The output has `(rows - 1) d + n` samples. There is no division by the overlapped window (scipy's `istft` divides by the summed squared window). If every imaginary part is within `1000 eps max(1, max|re|)`, the real parts are returned.

**Data structures.** One accumulator of `2((rows - 1) d + n)` doubles and one reused row buffer; the packed data matrix is read in place through the nested-packing path; the result is a packed real or complex vector.

**Complexity / limits.** `O(rows n log n)`. An argument that is not a `ShortTimeFourierData` object with those keys leaves the call unevaluated. It takes an object, so it does not lower in `Compile[]`.

**Attributes:** `Protected`.

## References

**See also:** [ShortTimeFourier](../../signal-processing/ShortTimeFourier/), [ShortTimeFourierData](../../signal-processing/ShortTimeFourierData/)

- J. B. Allen and L. R. Rabiner, *A unified approach to short-time Fourier analysis and synthesis*, Proc. IEEE **65** (1977) 1558-1564.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
- Source: [`src/signal/stft.c`](https://github.com/stblake/mathilda/blob/main/src/signal/stft.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_psd.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_psd.c)

## Notes & additional examples

### Notes

- The overlap-add of the inverse transforms of the rows of `stfd["Data"]` (each the inverse of the `FourierParameters -> {1, -1}` transform), placed every `"PartitionOffset"` samples: `(rows - 1) d + n` samples in all, including any padding of the last frames.
- There is **no** window normalisation. `scipy.signal.istft` divides by the summed squared window, which reconstructs a constant-overlap-add (COLA) windowed transform; here an overlap or a window shows up in the result. To recover the signal, use `d = n` with no window, or divide by the overlap-added window yourself.
- A result whose imaginary parts are all below `1000 $MachineEpsilon` of its largest real part is returned real.
- It takes a `ShortTimeFourierData` object, so it is exempt from `Compile[]`; an argument that is not such an object stays unevaluated.
- See also: `ShortTimeFourier`, `SpectrogramArray`, `InverseFourier`.
