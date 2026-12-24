### Worked examples

```mathematica
In[1]:= ParzenWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the two cubic pieces meet at |x| = 1/4 with value 1/4 *)
```

```mathematica
In[1]:= ParzenWindow[1/8]  (* the inner cubic piece: 1 - 24 x^2 + 48 |x|^3 *)
```

```mathematica
In[1]:= ParzenWindow[3/8]  (* the outer piece: 2 (1 - 2 |x|)^3 *)
```

```mathematica
In[1]:= ParzenWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list of nine points *)
```

```mathematica
In[1]:= {WindowSequence[ParzenWindow, 5], WindowSequence["Parzen", 5]}  (* the head is sampled with zero ends; scipy's parzen uses half-width n/2, so its ends are nonzero *)
```

```mathematica
In[1]:= With[{w = WindowSequence[ParzenWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.92 bins of noise bandwidth *)
```

```mathematica
In[1]:= NIntegrate[ParzenWindow[x], {x, -1/2, 1/2}]  (* the area is 3/8 *)
```

```mathematica
In[1]:= ParzenWindow[NDArray[{0.2, 0.3}]]  (* an NDArray stays an NDArray *)
```

### Notes

- `ParzenWindow[x]` is the piecewise cubic `1 - 24 x^2 + 48 Abs[x]^3` for `|x| <= 1/4` and `2 (1 - 2 Abs[x])^3` for `1/4 < |x| <= 1/2`, `0` outside: a cubic B-spline scaled to unit width (Parzen 1961), four boxes convolved together.
- `scipy.signal.windows.parzen(n)` (and `WindowSequence["Parzen", n]`) places the window's half-width at `n/2` samples, so its end samples are nonzero; `WindowSequence[ParzenWindow, n]` puts the zeros on the first and last samples.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact rationals.
