### Worked examples

```mathematica
In[1]:= Round[SlepianSequences[8, 2, 2], 0.0001]  (* the first two length-8 Slepian tapers for NW = 2: one even, one odd *)
```

```mathematica
In[1]:= Dimensions[SlepianSequences[64, 4, 7]]  (* one row of length n per taper, k of them *)
```

```mathematica
In[1]:= Round[Last[SlepianSequences[64, 4, 7, "Ratios"]], 0.000001]  (* the concentration ratios: the fraction of each taper's energy inside the band |f| < NW/n *)
```

```mathematica
In[1]:= v = SlepianSequences[64, 4, 3];  (* three tapers *)
```

```mathematica
In[1]:= Round[v . Transpose[v], 10.^-12]  (* the tapers are orthonormal *)
```

```mathematica
In[1]:= Round[SlepianSequences[16, 2, 3][[All, 2]], 0.001]  (* the sign convention: even tapers sum positive, odd tapers start with a positive lobe *)
```

```mathematica
In[1]:= MultitaperSpectrum[N[Range[8]], 2][[2, 1]] > 0  (* the tapers drive MultitaperSpectrum *)
```

### Notes

- `SlepianSequences[n, nw, k]` is `scipy.signal.windows.dpss(n, nw, k)` with its default `norm=2` (unit energy) and MATLAB `dpss`: the `k` length-`n` sequences most concentrated in the band `|f| <= nw/n`. Requires `0 < nw < n/2` and `1 <= k <= n` (otherwise `SlepianSequences::args`).
- The useful tapers are the first `2 nw - 1` or so; beyond `2 nw` the concentration ratios fall quickly towards 0, as the `"Ratios"` form shows.
- Signs follow scipy: a symmetric taper has a positive sum and an antisymmetric taper a positive first significant lobe, so results compare directly with scipy's.
- `WindowSequence[{"DPSS", nw}, n]` gives the first taper with scipy's `norm='approximate'` (maximum near 1) instead of unit energy.
- The arguments are scalars, so there is no packed or `NDArray` input surface and no `Compile[]` lowering; the result is a packed real matrix.
