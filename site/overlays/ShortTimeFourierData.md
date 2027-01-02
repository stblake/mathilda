### Worked examples

```mathematica
In[1]:= s = ShortTimeFourier[N[Sin[2 Pi Range[0, 31]/8]], 8, 8]; Head[s]  (* A sine with period 8, in blocks of 8 samples *)
In[2]:= s["Properties"]  (* What the object can tell *)
In[3]:= Dimensions[s["Data"]]  (* One row for each block, one column for each frequency *)
In[4]:= Chop[Abs[First[s["Data"]]]]  (* The energy is at frequency 1 and its mirror image *)
In[5]:= {s["PartitionSize"], s["PartitionOffset"]}
In[6]:= s["FourierParameters"]
In[7]:= Max[Abs[InverseShortTimeFourier[s] - Sin[2 Pi Range[0, 31]/8]]] < 10^-12  (* The blocks do not overlap, so the signal comes back *)
In[8]:= chirp = ShortTimeFourier[N[Table[Sin[t^2/80], {t, 0, 127}]], 32, 32];
In[9]:= Map[First[Ordering[Abs[Take[#, 16]], -1]] - 1 &, chirp["Data"]]  (* The strongest frequency of each block rises with time *)
In[10]:= ShortTimeFourier[N[Range[32]], 8, 4, HannWindow]["SmoothingWindow"]
```

### Notes

- `ShortTimeFourierData[...]` is the object that `ShortTimeFourier` returns. It is not meant to be typed in. Ask for a property with `obj["name"]`.
- `"Data"` is the matrix of Fourier coefficients. `"PartitionSize"` is the length of a block, `"PartitionOffset"` the distance between the starts of two blocks, `"SmoothingWindow"` the window as it was given (`Automatic` if none was), `"PartitionPadding"` the transform length and `"SampleRate"` is 1. `"DataType"` is `List`.
- `InverseShortTimeFourier` accepts this object. It adds the blocks up where they overlap and does not divide by the window, so with overlap or a window the result is a weighted copy of the signal.
- See also `ShortTimeFourier`, `InverseShortTimeFourier`, `SpectrogramArray`.
