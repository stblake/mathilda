### Worked examples

```mathematica
In[1]:= BartlettHannWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the same five values as the Hann window, though the shapes differ between them *)
```

```mathematica
In[1]:= BartlettHannWindow[1/8]  (* exact at an eighth point, where it differs from Hann *)
```

```mathematica
In[1]:= BartlettHannWindow[1/8] - HannWindow[1/8] // N  (* the triangular term lifts the shoulders slightly *)
```

```mathematica
In[1]:= BartlettHannWindow[N[1/3, 20]]  (* an arbitrary-precision argument is evaluated exactly and rounded once at its precision *)
```

```mathematica
In[1]:= BartlettHannWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[BartlettHannWindow, 33] - WindowSequence["BartlettHann", 33]]]  (* identical to scipy's barthann samples *)
```

```mathematica
In[1]:= With[{w = WindowSequence[BartlettHannWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.46 bins of noise bandwidth *)
```

### Notes

- `BartlettHannWindow[x]` is `0.62 - 0.48 Abs[x] + 0.38 Cos[2 Pi x]` on `|x| <= 1/2`, `0` outside (exactly `31/50 - 12/25 Abs[x] + 19/50 Cos[2 Pi x]` for exact input): the Bartlett–Hann window of Ha and Pearce (1989).
- `WindowSequence[BartlettHannWindow, n]` equals `scipy.signal.windows.barthann(n)`, MATLAB `barthannwin(n)` and `WindowSequence["BartlettHann", n]`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper. An arbitrary-precision argument is taken at its exact dyadic value, evaluated exactly and rounded once. That avoids a cancellation residue at the end, where `0.62 - 0.24 - 0.38` would otherwise leave about `1e-55`.
