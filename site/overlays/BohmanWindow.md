### Worked examples

```mathematica
In[1]:= BohmanWindow[{-0.5, -0.25, 0., 0.25, 0.5}]  (* the quarter points are 1/Pi, and the ends are exactly 0 *)
```

```mathematica
In[1]:= BohmanWindow[1/4]  (* exact: 1/Pi *)
```

```mathematica
In[1]:= BohmanWindow[1/8]  (* a mix of radicals and 1/Pi *)
```

```mathematica
In[1]:= BohmanWindow[0.5]  (* the sine term at the end reduces its argument exactly, so the machine result is a clean 0 *)
```

```mathematica
In[1]:= BohmanWindow[Range[-0.5, 0.5, 0.125]]  (* a packed list of nine points *)
```

```mathematica
In[1]:= Max[Abs[WindowSequence[BohmanWindow, 9] - WindowSequence["Bohman", 9]]]  (* the same samples as scipy's bohman *)
```

```mathematica
In[1]:= With[{w = WindowSequence[BohmanWindow, 256]}, 256 Total[w^2]/Total[w]^2]  (* about 1.79 bins of noise bandwidth *)
```

```mathematica
In[1]:= BohmanWindow[NDArray[{0.1, 0.2, 0.3}]]  (* an NDArray stays an NDArray *)
```

### Notes

- `BohmanWindow[x]` is `(1 - 2 Abs[x]) Cos[2 Pi Abs[x]] + Sin[2 Pi Abs[x]]/Pi` on `|x| <= 1/2`, `0` outside: the autoconvolution of a half-cosine lobe (Bohman 1960), so it is smooth with a continuous first derivative at the ends.
- Sampled, it is `scipy.signal.windows.bohman` and `WindowSequence["Bohman", n]`.
- Cosines and sines of multiples of `Pi` reduce their argument exactly, so the machine value at `x = ±1/2` is `0.` rather than `3.9*^-17`.
- Machine scalar, packed, `NDArray` and `Compile[]` share one helper; exact arguments give exact results in `Pi` and radicals.
