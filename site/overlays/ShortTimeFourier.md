### Worked examples

```mathematica
In[1]:= ShortTimeFourier[{1., 2., 3., 4.}, 2, 2]  (* a ShortTimeFourierData object; its data are SpectrogramArray[x, 2, 2] *)
```

```mathematica
In[1]:= x = N[Table[If[k < 64, Sin[2 Pi k/8], Sin[2 Pi k/4]], {k, 0, 127}]];  (* a tone that jumps from 1/8 to 1/4 cycles per sample *)
```

```mathematica
In[1]:= stf = ShortTimeFourier[x, 32, 16];  (* frames of 32 samples every 16 *)
```

```mathematica
In[1]:= stf["Properties"]  (* the properties the object answers *)
```

```mathematica
In[1]:= {Dimensions[stf["Data"]], stf["PartitionSize"], stf["PartitionOffset"], stf["FourierParameters"]}  (* 8 frames of 32 complex bins, and the parameters used *)
```

```mathematica
In[1]:= stf["Data"] == SpectrogramArray[x, 32, 16]  (* the data agree element for element with SpectrogramArray *)
```

```mathematica
In[1]:= Ordering[Abs[#], -1][[1]] & /@ stf["Data"][[All, 1 ;; 16]]  (* the dominant bin per frame: 5 = 4/32, then 9 = 8/32 cycles per sample; the last frame, half padding, is dominated by zero frequency *)
```

```mathematica
In[1]:= {ShortTimeFourier[x]["PartitionSize"], ShortTimeFourier[x]["PartitionOffset"]}  (* the defaults for 128 samples: n = 16 and offset Round[16/3] = 5 *)
```

```mathematica
In[1]:= ShortTimeFourier[x, 32, 16, HannWindow]["SmoothingWindow"]  (* the window is recorded in the object *)
```

```mathematica
In[1]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2., 3., 4., 5., 6.}, 2, 2]]  (* non-overlapping unwindowed frames invert exactly *)
```

### Notes

- `ShortTimeFourier[x, n, d, w]` takes the arguments and defaults of `SpectrogramArray` (`n = 2^Round[Log2[Length[x]]/2 + 1]`, `d = Round[n/3]`, no window, `FourierParameters -> {1, -1}`, trailing frames padded with the final sample) and returns `ShortTimeFourierData[<|...|>]`.
- Properties: `"Data"`, `"PartitionSize"`, `"PartitionOffset"`, `"SmoothingWindow"` (`Automatic` for none), `"PartitionPadding"`, `"FourierParameters"`, `"SampleRate"` (1), `"DataType"`; read them as `obj["Data"]`.
- The spectrogram is kept as a packed complex matrix inside the object (it is not boxed element by element), and an `NDArray` signal keeps an `NDArray` matrix.
- Compared with `scipy.signal.stft`: no scaling by the window sum, no zero-padding at the boundaries and the full two-sided transform per frame. The head returns an object, so it is exempt from `Compile[]`.
- See also: `InverseShortTimeFourier`, `SpectrogramArray`, `WelchSpectrum`.
