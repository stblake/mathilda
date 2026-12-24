### Worked examples

```mathematica
In[1]:= HammingWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the ends sit at 2/23 rather than at zero, the pedestal that defines the Hamming family *)
```

```mathematica
In[1]:= HammingWindow[1/4]  (* an exact argument gives the exact value 25/46 *)
```

```mathematica
In[1]:= HammingWindow[1/8]  (* exact points away from the quarter-period give radicals *)
```

```mathematica
In[1]:= HammingWindow[0.6]  (* outside [-1/2, 1/2] the window is 0 *)
```

```mathematica
In[1]:= HammingWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list of points runs through the machine kernel in one pass *)
```

```mathematica
In[1]:= HammingWindow[NDArray[{-0.5, 0., 0.25}]]  (* a visible NDArray comes back an NDArray *)
```

```mathematica
In[1]:= {WindowSequence[HammingWindow, 5], WindowSequence["Hamming", 5]}  (* the head uses 25/46 and 21/46; the scipy name uses 0.54 and 0.46 *)
```

```mathematica
In[1]:= With[{w = WindowSequence[HammingWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* the equivalent noise bandwidth is about 1.36 bins *)
```

```mathematica
In[1]:= Compile[{{v, _Real, 1}}, HammingWindow[v]][{-0.25, 0., 0.25}]  (* the same kernel lowers inside Compile *)
```

### Notes

- `HammingWindow[x]` is `25/46 + 21/46 Cos[2 Pi x]` on `-1/2 <= x <= 1/2` and `0` outside: the continuous window centred on `0` with unit width. Sample it with `WindowSequence[HammingWindow, n]`.
- The coefficients are the "exact" Hamming values 25/46 and 21/46, which put a zero on the first sidelobe. `scipy.signal.windows.hamming` and MATLAB `hamming` round them to 0.54/0.46: that is `WindowSequence["Hamming", n]`, or `HannWindow[x, 0.54]`. `WindowSequence[{"GeneralHamming", 25/46}, n]` reproduces the head's samples.
- Machine arguments, packed lists, `NDArray` and `Compile[]` share one C helper and agree bit for bit. Exact and arbitrary-precision arguments give the closed form; symbolic and complex arguments stay unevaluated.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `HannWindow`, `BlackmanWindow`, `WindowSequence`.
