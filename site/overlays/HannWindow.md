### Worked examples

```mathematica
In[1]:= HannWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the default a = 1/2 reaches exactly 0 at both ends and 1/2 at the quarter points *)
```

```mathematica
In[1]:= HannWindow[1/8]  (* an exact argument gives an exact radical *)
```

```mathematica
In[1]:= HannWindow[{-0.5, -0.25, 0., 0.25, 0.5}, 0.54]  (* the parameter 0.54 gives the classic 0.54/0.46 Hamming window *)
```

```mathematica
In[1]:= HannWindow[1/4, 27/50]  (* an exact parameter keeps the answer exact *)
```

```mathematica
In[1]:= HannWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list of nine points *)
```

```mathematica
In[1]:= WindowSequence[HannWindow, 8, "Periodic"]  (* the periodic samples for an 8-point DFT segment, identical to the scipy name "Hann" *)
```

```mathematica
In[1]:= Chop[Fourier[WindowSequence[HannWindow, 8, "Periodic"]]]  (* a periodic Hann window has only three nonzero DFT coefficients *)
```

```mathematica
In[1]:= With[{w = WindowSequence[HannWindow, 256]}, {256 Total[w^2]/Total[w]^2, Total[w]/256}]  (* equivalent noise bandwidth 1.5 bins and coherent gain 1/2 *)
```

```mathematica
In[1]:= Compile[{{x, _Real}, {a, _Real}}, HannWindow[x, a]][0.25, 0.54]  (* the parameterised form compiles too *)
```

### Notes

- `HannWindow[x]` is `(1 + Cos[2 Pi x])/2` on `|x| <= 1/2`, `0` outside. `HannWindow[x, a]` is the generalised Hamming family `a + (1 - a) Cos[2 Pi x]`; any real `a` is accepted.
- `WindowSequence[HannWindow, n]` equals `scipy.signal.windows.hann(n)` (MATLAB `hann`), and with `"Periodic"` equals `hann(n, sym=False)` (MATLAB `hann(n, 'periodic')`). `HannWindow[x, a]` sampled is scipy's `general_hamming(n, a)`.
- The cosine reduces its argument exactly, so `HannWindow[0.5]` is exactly `0.`, with no `1e-17` residue.
- Machine arguments (scalar, packed list, `NDArray`, `Compile[]`) share one helper. Exact and arbitrary-precision arguments give the closed form. A symbolic parameter, a symbolic or complex `x` stay unevaluated.
