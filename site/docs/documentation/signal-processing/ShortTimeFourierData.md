# ShortTimeFourierData

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ShortTimeFourierData[...]`**

is the object that ShortTimeFourier gives. obj\["prop"\] gives a property: "Data" (the transform), "PartitionSize", "PartitionOffset", "SmoothingWindow", "PartitionPadding", "FourierParameters", "SampleRate" or "DataType"; obj\["Properties"\] lists them.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A sine with period 8, in blocks of 8 samples

```mathematica
In[1]:= s = ShortTimeFourier[N[Sin[2 Pi Range[0, 31]/8]], 8, 8]; Head[s]
Out[1]= ShortTimeFourierData
```

What the object can tell

```mathematica
In[2]:= s["Properties"]
Out[2]= {"Data", "PartitionSize", "PartitionOffset", "SmoothingWindow", "PartitionPadding", "FourierParameters", "SampleRate", "DataType"}
```

One row for each block, one column for each frequency

```mathematica
In[3]:= Dimensions[s["Data"]]
Out[3]= {4, 8}
```

The energy is at frequency 1 and its mirror image

```mathematica
In[4]:= Chop[Abs[First[s["Data"]]]]
Out[4]= {0, 4.0, 0, 0, 0, 0, 0, 4.0}
```

```mathematica
In[5]:= {s["PartitionSize"], s["PartitionOffset"]}
Out[5]= {8, 8}

In[6]:= s["FourierParameters"]
Out[6]= {1, -1}
```

The blocks do not overlap, so the signal comes back

```mathematica
In[7]:= Max[Abs[InverseShortTimeFourier[s] - Sin[2 Pi Range[0, 31]/8]]] < 10^-12
Out[7]= True
```

```mathematica
In[8]:= chirp = ShortTimeFourier[N[Table[Sin[t^2/80], {t, 0, 127}]], 32, 32];
```

The strongest frequency of each block rises with time

```mathematica
In[9]:= Map[First[Ordering[Abs[Take[#, 16]], -1]] - 1 &, chirp["Data"]]
Out[9]= {2, 6, 10, 15}
```

```mathematica
In[10]:= ShortTimeFourier[N[Range[32]], 8, 4, HannWindow]["SmoothingWindow"]
Out[10]= HannWindow
```

## Implementation notes

**What it is.** An inert head around one association. `builtin_short_time_fourier` builds it: the coefficient matrix is the value of `SpectrogramArray` with the same arguments, stored under `"Data"`, and the partition size, offset, window, padding, sample rate and Fourier parameters are stored beside it. When the sizes are not given, the block length is the power of two nearest to twice the square root of the signal length (on a logarithmic scale), and the offset is a third of it.

**Property access.** `sig_stft_init` defines two rules for the head when the system starts. `obj["Properties"]` gives the fixed list of names. `obj[key]` looks the string up in the association; an unknown key leaves the expression unevaluated.

**Who reads it.** `builtin_inverse_short_time_fourier` takes the data, the size and the offset from the object and adds up the inverse transforms of the rows. A result whose imaginary parts are at rounding level is returned as a real list.

**Storage.** The head is registered as able to hold packed arrays, so a large coefficient matrix stays one numeric buffer inside the association. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/signal/stft.c`](https://github.com/stblake/mathilda/blob/main/src/signal/stft.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- `ShortTimeFourierData[...]` is the object that `ShortTimeFourier` returns. It is not meant to be typed in. Ask for a property with `obj["name"]`.
- `"Data"` is the matrix of Fourier coefficients. `"PartitionSize"` is the length of a block, `"PartitionOffset"` the distance between the starts of two blocks, `"SmoothingWindow"` the window as it was given (`Automatic` if none was), `"PartitionPadding"` the transform length and `"SampleRate"` is 1. `"DataType"` is `List`.
- `InverseShortTimeFourier` accepts this object. It adds the blocks up where they overlap and does not divide by the window, so with overlap or a window the result is a weighted copy of the signal.
- See also `ShortTimeFourier`, `InverseShortTimeFourier`, `SpectrogramArray`.
