### Worked examples

```mathematica
In[1]:= Chop[ChirpZTransform[{1., 2., 3., 4.}]]  (* the defaults give the DFT with the -2 Pi I sign *)
```

```mathematica
In[1]:= Fourier[{1., 2., 3., 4.}, FourierParameters -> {1, -1}]  (* the same as Fourier in the signal-processing convention *)
```

```mathematica
In[1]:= Chop[ChirpZTransform[{1., 2., 3., 4.}, 2]]  (* two output points with the default ratio w = Exp[-2 Pi I/m] *)
```

```mathematica
In[1]:= Chop[ChirpZTransform[{1, 1, 1}, 3, 2., 1]]  (* a real ratio samples the z-transform on a ray: 1 + 2^k + 4^k *)
```

```mathematica
In[1]:= x = N[Cos[2 Pi 5.3 Range[0, 31]/32]];  (* a tone at 5.3 cycles per record, between two DFT bins *)
```

```mathematica
In[1]:= zm = Abs[ChirpZTransform[x, 64, Exp[-I 2 Pi (2./32)/64], Exp[I 2 Pi 4./32]]]; 4. + 2. (First[Ordering[zm, -1]] - 1)/64  (* zooming 64 points into 4 to 6 cycles locates the peak near 5.3 *)
```

```mathematica
In[1]:= Chop[ChirpZTransform[{{1., 0.}, {0., 1.}}]]  (* a matrix is time x channels: each column is transformed *)
```

```mathematica
In[1]:= Head[ChirpZTransform[NDArray[{1., 2., 3., 4.}]]]  (* an NDArray in gives a complex NDArray out *)
```

```mathematica
In[1]:= cz = Compile[{{v, _Real, 1}}, ChirpZTransform[v, 4]]; Chop[cz[{1., 2., 3., 4.}]]  (* the head lowers inside Compile *)
```

### Notes

- `ChirpZTransform[x, m, w, a]` gives `X[k] = Sum[x[[n+1]] a^-n w^(n k), {n, 0, Length[x] - 1}]`
  for `k = 0 … m-1`: the z-transform on the spiral `z_k = a w^-k`. This is `scipy.signal.czt`
  and MATLAB's `czt`.
- Defaults: `m = Length[x]`, `w = Exp[-2 Pi I/m]`, `a = 1`, which give the DFT with the
  `-2 Pi I` sign, `Fourier[x, FourierParameters -> {1, -1}]`. Zooming into the band from `f0`
  in steps of `df` (radians per sample) is `ChirpZTransform[x, m, Exp[-I df], Exp[I f0]]`.
- The result is complex by type. `w` and `a` must be nonzero (`::zero`); they may be any
  real or complex numbers. A matrix is time x channels. Machine precision.
- Surfaces: plain, packed and `NDArray` input; every arity compiles, to a complex array.
